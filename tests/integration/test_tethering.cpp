#include "gtest/gtest.h"
#include "tether_setup.h"
#include "pipeflow_setup.h"
#include "cellInfo.h"
#include "error.h"
#include "genericFunctions.h"
#include "particleGrid.h"
#include "tetherLaw.h"
#include "shearRate.h"

#include <hdf5.h>
#include <dirent.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <functional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

// Transient binding (plan, sections 3.6 and 6, T2 and T5 to T8): platelets
// of the binding mode `tethered` are attracted to the anchor nodes next to
// binding nodes, and bind once they have been tethered and slow for the
// arrest time. Run on 1 and 2 ranks (unit, unit_mpi). T1 is
// tests/unit/test_tether_law.cpp, T3 and T4 are TetheringValidation.*.

using namespace binding_test;
using namespace tether_test;

namespace {

/// 24 x 16 x 12 nodes, walls at z = 0 and 11, binding sites on the bottom wall: anchors at z = 1.
const Channel narrow = {24, 16, 12, true};
/// A platelet lying flat on the bottom wall (short axis along z), its lowest
/// vertices 1.10 lattice spacings above the wall nodes, i.e. 0.10 above the
/// anchor plane.
const Placement resting = {3.065, 4.185, 1.093, 90, 0, 0};

/// A porous component "platelet" of resistance 10 at solid fraction 1 (tau = 1) that binds platelets.
std::string plateletComponent() {
  std::ostringstream xml;
  xml.precision(17);
  xml << "<bindingSolidFraction>0.5</bindingSolidFraction><component><name>platelet</name><permeabilityLaw>linear"
      << "</permeabilityLaw><referencePermeability>" << 5e-7 * 5e-7 / 6 / 10
      << "</referencePermeability><referenceSolidFraction>1</referenceSolidFraction><bindsPlatelets>1"
      << "</bindsPlatelets></component>";
  return xml.str();
}

/// k_t = 20 pN, r_t = dx / 2: the attraction acts inside the reach of the wall repulsion.
Tether defaultTether() {
  Tether tether;
  tether.force = 20;
  tether.range = 0.25;
  return tether;
}

Options restingOptions() {
  Options options;
  options.porous = plateletComponent();
  options.platelets = {resting};
  options.wallShearRate = 0;
  return options;
}

void setBlocks(Options & options, int x, int y, int z) {
  options.blocks[0] = x;
  options.blocks[1] = y;
  options.blocks[2] = z;
}

plb::plint boundPlatelets(hemo::HemoCell & hemocell, const BindingChannel & setup) {
  const std::vector<plb::plint> & bound = hemocell.porous().boundCells();
  const size_t ctype = (*hemocell.cellfields)[setup.plt]->ctype;
  return ctype < bound.size() ? bound[ctype] : 0;
}

plb::plint cells(hemo::HemoCell & hemocell, const std::string & type) {
  return plb::plint(hemo::CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, type));
}

/// The vertices of the cells of a type by vertex ID (periodic images merged: one cell only).
std::map<int, Vertex> verticesById(hemo::HemoCell & hemocell, const std::string & type) {
  std::map<int, Vertex> merged;
  for (const auto & cell : ownedVertices(hemocell, type)) {
    for (const auto & v : cell.second) { merged[v.first] = v.second; }
  }
  return merged;
}

/**
 * The force_repulsion that the wall repulsion of the channel (walls at z = 0
 * and nz - 1) and, for a tethering type, the adhesion to the anchors at
 * z = 1 give a vertex at @p x with velocity @p v, capped at FORCE_LIMIT;
 * computed here from the pair laws, in the order in which the library adds
 * them.
 */
hemo::Array<T, 3> expectedRepulsion(hemo::HemoCell & hemocell, const Channel & channel, const hemo::Array<T, 3> & x,
                                    const hemo::Array<T, 3> & v, const hemo::HemoCellField * tethering) {
  const T kRep = hemocell.cellfields->boundaryRepulsionConstant, rc = hemocell.cellfields->boundaryRepulsionCutoff;
  const plb::plint n[3] = {hemo::nearestNode(x[0]), hemo::nearestNode(x[1]), hemo::nearestNode(x[2])};
  hemo::Array<T, 3> f = {0., 0., 0.};
  for (plb::plint i = n[0] - 1; i <= n[0] + 1; i++) {
    for (plb::plint j = n[1] - 1; j <= n[1] + 1; j++) {
      for (plb::plint k = n[2] - 1; k <= n[2] + 1; k++) {
        if (k != 0 && k != channel.nz - 1) { continue; }
        const hemo::Array<T, 3> dv = {x[0] - T(i), x[1] - T(j), x[2] - T(k)};
        const T d = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
        if (d < rc && d > 0) { f = f + kRep * (1 / (d / rc)) * (dv / d); }
      }
    }
  }
  if (tethering && std::abs(n[2] - 1) <= 1) {
    const hemo::HemoCellField::Binding & b = tethering->binding;
    T weight = 0;
    for (plb::plint i = n[0] - 1; i <= n[0] + 1; i++) {
      for (plb::plint j = n[1] - 1; j <= n[1] + 1; j++) {
        const hemo::Array<T, 3> offset = {T(i) - x[0], T(j) - x[1], T(1) - x[2]};
        weight = std::max(weight, hemo::addTetherAttraction(offset, b.tetherForce, b.tetherRange, f));
      }
    }
    if (weight > 0 && b.tetherFriction > 0) { f -= (b.tetherFriction * weight) * v; }
  }
  const T magnitude = std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);
  if (magnitude > hemo::param::f_limit) { f *= hemo::param::f_limit / magnitude; }
  return f;
}

/// Largest difference between force_repulsion of the vertices of @p after
/// and expectedRepulsion() from the positions and velocities of @p before,
/// relative to the largest expected force (@p largest).
T repulsionError(hemo::HemoCell & hemocell, const Channel & channel, const std::map<int, Vertex> & before,
                 const std::map<int, Vertex> & after, const hemo::HemoCellField * tethering, T * largest = nullptr) {
  T error = 0, scale = 0;
  for (const auto & entry : after) {
    const Vertex & old = before.at(entry.first);
    const hemo::Array<T, 3> expected = expectedRepulsion(hemocell, channel, old.position, old.v, tethering);
    for (int a = 0; a < 3; a++) {
      error = std::max(error, T(std::fabs(entry.second.repulsion[a] - expected[a])));
      scale = std::max(scale, T(std::fabs(expected[a])));
    }
  }
  if (largest) { *largest = scale; }
  return scale > 0 ? error / scale : error;
}

/// The anchors of every local block equal the nodes of the block (bulk and
/// envelope, inside the domain in z) that are neither walls nor binding
/// nodes and have a binding node among their six face neighbours in the block.
void expectAnchorsFromScratch(hemo::HemoCell & hemocell, const Channel & channel) {
  hemo::PorousMedium & porous = hemocell.porous();
  for (plb::plint bid : hemocell.cellfields->domain_immersedParticles->getLocalInfo().getBlocks()) {
    const hemo::HemoCellParticleField & particles = hemocell.cellfields->domain_immersedParticles->getComponent(bid);
    const plb::BlockLattice3D<T, DESCRIPTOR> & block = hemocell.lattice->getComponent(bid);
    const plb::ScalarField3D<int> & flags = porous.bindingNodes().getComponent(bid);
    const plb::Dot3D at = block.getLocation();
    std::vector<plb::Dot3D> expected;
    for (plb::plint x = 0; x < block.getNx(); x++) {
      for (plb::plint y = 0; y < block.getNy(); y++) {
        for (plb::plint z = 0; z < block.getNz(); z++) {
          if (z + at.z < 0 || z + at.z > channel.nz - 1) { continue; }
          if (block.get(x, y, z).getDynamics().isBoundary() || flags.get(x, y, z)) { continue; }
          bool next = false;
          const plb::plint face[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
          for (const auto & f : face) {
            const plb::plint xx = x + f[0], yy = y + f[1], zz = z + f[2];
            if (xx < 0 || yy < 0 || zz < 0 || xx >= block.getNx() || yy >= block.getNy() || zz >= block.getNz()) {
              continue;
            }
            next = next || flags.get(xx, yy, zz);
          }
          if (next) { expected.push_back(plb::Dot3D(x, y, z)); }
        }
      }
    }
    EXPECT_TRUE(particles.anchorNodes == expected)
        << "block " << bid << ": " << particles.anchorNodes.size() << " anchors, expected " << expected.size();
  }
}

/// The fatal error of setting up the resting platelet with @p tether (wall
/// repulsion if @p repulsion) and stepping once, "" if none.
std::string setupError(const Tether & tether, bool repulsion = true) {
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  try {
    Options options = restingOptions();
    options.binding = bindingXml(tether);
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, narrow, options);
    if (repulsion) { hemocell.enableBoundaryParticles(tether.wallRepulsion, tether.wallCutoff, tether.updateEvery); }
    hemocell.loadParticles();
    step(hemocell, setup);
  } catch (const hemo::FatalError & e) { return e.what(); }
  return "";
}

/// The arrest counters and outputs written at the current step: every row of
/// "Arrest Count" in the platelet files of hdf5/<iteration>/ (rank 0 reads).
std::vector<float> writtenArrestCounts(hemo::HemoCell & hemocell) {
  std::vector<float> all;
  if (!plb::global::mpi().isMainProcessor()) { return all; }
  const std::string directory =
      plb::global::directories().getOutputDir() + "/hdf5/" + hemo::zeroPadNumber(hemocell.iter) + "/";
  DIR * dir = opendir(directory.c_str());
  if (!dir) { return all; }
  while (struct dirent * entry = readdir(dir)) {
    const std::string name = entry->d_name;
    if (name.compare(0, 4, "PLT.") != 0) { continue; }
    hid_t file = H5Fopen((directory + name).c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t dataset = H5Dopen2(file, "Arrest Count", H5P_DEFAULT);
    if (dataset >= 0) {
      hid_t space = H5Dget_space(dataset);
      std::vector<float> values(H5Sget_simple_extent_npoints(space));
      if (!values.empty()) { H5Dread(dataset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data()); }
      all.insert(all.end(), values.begin(), values.end());
      H5Sclose(space);
      H5Dclose(dataset);
    }
    H5Fclose(file);
  }
  closedir(dir);
  return all;
}

/// Smallest and largest shear rate [1/s] (hemo::shearRate()) of the nodes at z = 1, all ranks.
std::pair<T, T> anchorPlaneShear(hemo::HemoCell & hemocell) {
  double low = 1e300, high = 0;
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *hemocell.lattice;
  for (plb::plint bid : lattice.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(lattice.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          if (z + block.getLocation().z != 1) { continue; }
          const double shear = hemo::shearRate(block.get(x, y, z));
          low = std::min(low, shear);
          high = std::max(high, shear);
        }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(low, MPI_MIN);
  plb::global::mpi().reduceAndBcast(high, MPI_MAX);
  return std::make_pair(T(low), T(high));
}

} // namespace

// T2: the anchors are the fluid nodes next to binding nodes, on every block,
// envelopes included: the plane z = 1 above the binding sites of the bottom
// wall, and around a deposit that binds platelets once it appears.
TEST(Tethering, AnchorNodesAreTheFluidNodesNextToBindingNodes) {
  for (int blocks : {1, 2}) {
    SCOPED_TRACE(blocks == 1 ? "default blocks" : "2 x 2 x 1 blocks");
    Options options = restingOptions();
    if (blocks == 2) { setBlocks(options, 2, 2, 1); }
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupTethering(hemocell, narrow, options, defaultTether());
    hemocell.loadParticles();
    for (plb::plint bid : hemocell.cellfields->domain_immersedParticles->getLocalInfo().getBlocks()) {
      const hemo::HemoCellParticleField & particles = hemocell.cellfields->domain_immersedParticles->getComponent(bid);
      const plb::BlockLattice3D<T, DESCRIPTOR> & block = hemocell.lattice->getComponent(bid);
      std::vector<plb::Dot3D> plane;
      for (plb::plint x = 0; x < block.getNx(); x++) {
        for (plb::plint y = 0; y < block.getNy(); y++) {
          for (plb::plint z = 0; z < block.getNz(); z++) {
            if (z + block.getLocation().z == 1) { plane.push_back(plb::Dot3D(x, y, z)); }
          }
        }
      }
      EXPECT_TRUE(particles.anchorNodes == plane) << "block " << bid;
    }
    expectAnchorsFromScratch(hemocell, narrow);
    // A deposit that binds platelets: its nodes become binding nodes, the fluid around it anchors.
    hemocell.porous().setSolidFraction(hemocell.porous().component("platelet"), plb::Box3D(10, 13, 4, 7, 1, 2), 1.);
    expectAnchorsFromScratch(hemocell, narrow);
    step(hemocell, setup);
    expectAnchorsFromScratch(hemocell, narrow);
  }
}

// T2: a platelet at rest above the binding wall is pulled to the anchor
// plane and rests on it where attraction and wall repulsion balance; the
// force of every vertex is the sum of the pair laws; no vertex is lost.
TEST(Tethering, PlateletRestsWhereAttractionAndRepulsionBalance) {
  Options options = restingOptions();
  setBlocks(options, 2, 1, 1);
  const Tether tether = defaultTether();
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  hemocell.loadParticles();
  const hemo::HemoCellField & plt = *(*hemocell.cellfields)[setup.plt];
  ASSERT_EQ(cells(hemocell, setup.plt), 1);

  // The height 1 + delta above the wall nodes at which a vertex right above
  // an anchor is in balance: k_t 4 s (1 - s) = k_rep r_c / (1 + delta),
  // s = delta / r_t, the lower (stable) root (bisection).
  const T k = plt.binding.tetherForce, r = plt.binding.tetherRange;
  const T kRep = hemocell.cellfields->boundaryRepulsionConstant, rc = hemocell.cellfields->boundaryRepulsionCutoff;
  T low = 0, high = 0.5 * r;
  for (int i = 0; i < 60; i++) {
    const T delta = 0.5 * (low + high);
    (hemo::tetherAttraction(delta, k, r) < kRep * rc / (1 + delta) ? low : high) = delta;
  }
  const T balance = 1 + low;
  ASSERT_GT(low, 0.01);
  ASSERT_LT(low, 0.1);

  T lowest = 1e30, highest = 0, largestForce = 0;
  for (int s = 1; s <= 3000; s++) {
    const bool check = s % 100 == 0;
    const std::map<int, Vertex> before = check ? verticesById(hemocell, setup.plt) : std::map<int, Vertex>();
    step(hemocell, setup);
    if (!check) { continue; }
    const std::map<int, Vertex> after = verticesById(hemocell, setup.plt);
    ASSERT_EQ(after.size(), size_t(plt.numVertex)) << "a vertex was lost at step " << s;
    T scale = 0;
    EXPECT_LT(repulsionError(hemocell, narrow, before, after, &plt, &scale), 1e-12) << "step " << s;
    largestForce = std::max(largestForce, scale);
    if (s >= 1000) {
      const CellState state = summarise(after);
      lowest = std::min(lowest, state.lowest);
      highest = std::max(highest, state.lowest);
      EXPECT_GE(state.tethered, tether.minVertices) << "step " << s;
    }
  }
  EXPECT_GT(largestForce, 0.5 * k); // the attraction acts
  // The near side rests on the anchor plane, at about the balance height.
  EXPECT_GT(lowest, 1 + 0.5 * (balance - 1));
  EXPECT_LT(highest, balance + 0.1);
  EXPECT_EQ(cells(hemocell, setup.plt), 1);
}

// T4: the friction of a tethered vertex is -gamma_t w v with the velocity of
// the last update, added with the attraction; it opposes the motion.
TEST(Tethering, FrictionOpposesTheVertexVelocity) {
  Options options = restingOptions();
  options.wallShearRate = 1000;
  Tether tether = defaultTether();
  tether.friction = 7e-4; // half the stability bound
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  hemocell.loadParticles();
  hemo::HemoCellField & plt = *(*hemocell.cellfields)[setup.plt];
  int opposing = 0;
  for (int s = 1; s <= 1000; s++) {
    const bool check = s % 100 == 0;
    const std::map<int, Vertex> before = check ? verticesById(hemocell, setup.plt) : std::map<int, Vertex>();
    step(hemocell, setup);
    if (!check) { continue; }
    const std::map<int, Vertex> after = verticesById(hemocell, setup.plt);
    EXPECT_LT(repulsionError(hemocell, narrow, before, after, &plt), 1e-12) << "step " << s;
    // The friction part: the force with friction minus the force without.
    const T gamma = plt.binding.tetherFriction;
    for (const auto & entry : before) {
      const Vertex & v = entry.second;
      plt.binding.tetherFriction = 0;
      const hemo::Array<T, 3> without = expectedRepulsion(hemocell, narrow, v.position, v.v, &plt);
      plt.binding.tetherFriction = gamma;
      const hemo::Array<T, 3> with = expectedRepulsion(hemocell, narrow, v.position, v.v, &plt);
      const T work =
          (with[0] - without[0]) * v.v[0] + (with[1] - without[1]) * v.v[1] + (with[2] - without[2]) * v.v[2];
      EXPECT_LE(work, 0);
      if (work < 0) { opposing++; }
    }
  }
  EXPECT_GT(opposing, 10);
}

// T5: a platelet tethered and slower than arrestSpeed binds after arrestTime,
// at the binding step at which its counter reaches arrestSteps, and deposits
// its inner nodes as with direct binding (B1). Until then every vertex
// carries the number of consecutive binding steps it was tethered.
TEST(Tethering, ArrestedPlateletBindsWhenItsCounterIsFull) {
  Options options = restingOptions();
  setBlocks(options, 2, 1, 1);
  Tether tether = defaultTether();
  tether.arrestSpeed = 1;   // m/s: always slow
  tether.arrestTime = 4e-6; // 52.8 binding steps of 2 x 3.79e-8 s
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  hemocell.setSolidifyTimeScaleSeperation(2);
  hemocell.loadParticles();
  const hemo::HemoCellField & plt = *(*hemocell.cellfields)[setup.plt];

  int counter = 0, boundAt = -1, firstCounted = -1;
  std::set<Node> inner;
  for (int s = 1; s <= 400; s++) {
    inner = innerNodes(hemocell, setup, setup.plt);
    step(hemocell, setup);
    if (boundPlatelets(hemocell, setup) > 0) {
      boundAt = s;
      break;
    }
    // Binding steps run at even iterations, i.e. in steps s = 1, 3, 5, ...
    if (s % 2 != 1) { continue; }
    const std::map<int, Vertex> vertices = verticesById(hemocell, setup.plt);
    ASSERT_EQ(vertices.size(), size_t(plt.numVertex));
    const CellState state = summarise(vertices);
    counter = state.tethered >= tether.minVertices ? counter + 1 : 0;
    if (counter == 1 && firstCounted < 0) { firstCounted = s; }
    for (const auto & v : vertices) {
      ASSERT_EQ(v.second.arrestCount, counter) << "vertex " << v.first << " step " << s;
    }
  }
  ASSERT_EQ(plt.binding.arrestSteps, 53);
  ASSERT_GT(firstCounted, 0) << "never tethered";
  ASSERT_GT(boundAt, 0) << "not bound";
  // Bound at the binding step that made the counter arrestSteps.
  EXPECT_EQ(counter, plt.binding.arrestSteps - 1);
  EXPECT_EQ(boundAt, firstCounted + 2 * (plt.binding.arrestSteps - 1));

  // As with direct binding: no particle left, the inner nodes hold the deposit.
  EXPECT_EQ(particleCount(hemocell, setup.plt), 0);
  EXPECT_EQ(boundPlatelets(hemocell, setup), 1);
  const std::vector<double> phi = solidFraction(hemocell, narrow, hemocell.porous().component("platelet"));
  EXPECT_EQ(nonzeroNodes(narrow, phi), inner);
  for (const Node & node : inner) { EXPECT_EQ(phi[at(narrow, node)], 0.6); }
}

// T5: a platelet that stays faster than arrestSpeed is not arrested: its
// counter stays 0 although it is tethered.
TEST(Tethering, FastPlateletIsNotArrested) {
  Options options = restingOptions();
  Tether tether = defaultTether();
  tether.arrestSpeed = 1e-12;
  tether.arrestTime = 0; // would bind at the first binding step tethered and slow
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  hemocell.loadParticles();
  for (int i = 0; i < 6; i++) {
    step(hemocell, setup, 100);
    const CellState state = onlyCell(hemocell, setup.plt);
    ASSERT_GE(state.tethered, tether.minVertices);
    EXPECT_EQ(state.arrestCount, 0);
  }
  EXPECT_EQ(boundPlatelets(hemocell, setup), 0);
  EXPECT_EQ(cells(hemocell, setup.plt), 1);
}

// T5: a platelet that loses its tether is not arrested and its counter
// returns to 0. In fast flow (4000 1/s) the platelet moves over the anchors
// and holds between 5 and 11 of its vertices; it counts as tethered with 9.
TEST(Tethering, PlateletThatLosesItsTetherStartsAgain) {
  Options options = restingOptions();
  options.wallShearRate = 4000;
  Tether tether = defaultTether();
  tether.arrestSpeed = 1;
  tether.arrestTime = 1e-3; // 26400 binding steps
  tether.minVertices = 9;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  hemocell.loadParticles();
  int counter = 0, largest = 0, resets = 0;
  for (int s = 1; s <= 8000; s++) {
    step(hemocell, setup);
    if (s % 20 != 0 && s < 8000) { continue; }
    const CellState state = onlyCell(hemocell, setup.plt);
    // The counter of 20 binding steps ago is not known here: check the rule where it applies.
    if (state.tethered < tether.minVertices) {
      ASSERT_EQ(state.arrestCount, 0) << "step " << s;
      if (counter > 0) { resets++; }
    } else {
      ASSERT_GT(state.arrestCount, 0) << "step " << s;
    }
    counter = state.arrestCount;
    largest = std::max(largest, counter);
  }
  EXPECT_GT(largest, 100);
  EXPECT_GT(resets, 0) << "never lost its tether";
  EXPECT_EQ(boundPlatelets(hemocell, setup), 0);
  EXPECT_EQ(cells(hemocell, setup.plt), 1);
}

// Anchors outside the tether window hold nothing: with the window above any
// shear rate of the run the platelet is neither attracted nor counted.
TEST(Tethering, InactiveAnchorsHoldNothing) {
  Options options = restingOptions();
  Tether tether = defaultTether();
  tether.shearMin = 1e8;
  tether.arrestSpeed = 1;
  tether.arrestTime = 0;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  hemocell.loadParticles();
  for (int i = 0; i < 4; i++) {
    const std::map<int, Vertex> before = verticesById(hemocell, setup.plt);
    step(hemocell, setup);
    // Wall repulsion only.
    EXPECT_LT(repulsionError(hemocell, narrow, before, verticesById(hemocell, setup.plt), nullptr), 1e-12);
    step(hemocell, setup, 99);
    const CellState state = onlyCell(hemocell, setup.plt);
    EXPECT_EQ(state.tethered, 0);
    EXPECT_EQ(state.arrestCount, 0);
    EXPECT_LT(anchorPlaneShear(hemocell).second, tether.shearMin);
  }
  EXPECT_EQ(boundPlatelets(hemocell, setup), 0);
}

// T6: a platelet that moves along the wall across a periodic boundary and
// block boundaries takes the same path on every decomposition, is arrested
// at the same step and leaves the same deposit. The paths agree as well as
// those of the same platelet without adhesion do: to round-off where the
// blocks are split in x (the periodic boundary x = 0 is a block boundary,
// so is x = 12), to the difference that the wall repulsion alone causes
// where they are split in y across the platelet (about 5e-5 of the domain
// after 1000 steps; see known_limitations.rst, Repulsion).
TEST(Tethering, SameRunOnEveryDecomposition) {
  struct Run {
    std::vector<T> positions;
    int boundAt = -1;
    std::vector<double> phi;
  };
  auto run = [](int bx, int by, bool adhesion, int steps) {
    Options options = restingOptions();
    setBlocks(options, bx, by, 1);
    // Across the periodic boundary x = 0 and the block boundary y = 8 (of 1 x 2 blocks).
    options.platelets = {{0.3, 4.0, 1.093, 90, 0, 0}};
    options.wallShearRate = 4000;
    Tether tether = defaultTether();
    tether.arrestSpeed = 1;
    tether.arrestTime = 4e-5; // 1056 binding steps
    if (!adhesion) { tether.force = 0; }
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
    hemocell.loadParticles();
    Run result;
    for (int s = 1; s <= steps && result.boundAt < 0; s++) {
      step(hemocell, setup);
      if (boundPlatelets(hemocell, setup) > 0) {
        result.boundAt = s;
      } else if (s % 100 == 0) {
        for (const auto & v : verticesById(hemocell, setup.plt)) {
          result.positions.insert(result.positions.end(), v.second.position.begin(), v.second.position.end());
        }
      }
    }
    result.phi = solidFraction(hemocell, narrow, hemocell.porous().component("platelet"));
    return result;
  };
  const Run reference = run(1, 1, true, 2000);
  ASSERT_EQ(reference.boundAt, 1056) << "arrested at the first possible step: tethered from the start";
  // It moved along the wall before it was arrested.
  const size_t vertices = 3 * 66;
  ASSERT_GE(reference.positions.size(), 2 * vertices);
  const size_t last = reference.positions.size() - vertices;
  T moved = 0;
  for (size_t i = 0; i < vertices; i += 3) { moved += reference.positions[last + i] - reference.positions[i]; }
  EXPECT_GT(moved / 66, 0.05);
  const Run free = run(1, 1, false, reference.boundAt - 1);
  for (const auto & blocks : {std::make_pair(2, 1), std::make_pair(1, 2), std::make_pair(2, 2)}) {
    SCOPED_TRACE(std::to_string(blocks.first) + " x " + std::to_string(blocks.second) + " blocks");
    const Run other = run(blocks.first, blocks.second, true, 2000);
    EXPECT_EQ(other.boundAt, reference.boundAt);
    EXPECT_TRUE(other.phi == reference.phi);
    ASSERT_EQ(other.positions.size(), reference.positions.size());
    const double difference = pipeflow_test::largestScaledDifference(reference.positions, other.positions, 3, 0, 3);
    const Run otherFree = run(blocks.first, blocks.second, false, reference.boundAt - 1);
    ASSERT_EQ(otherFree.positions.size(), free.positions.size());
    const double withoutAdhesion = pipeflow_test::largestScaledDifference(free.positions, otherFree.positions, 3, 0, 3);
    std::printf("%d x %d blocks: path difference %g with adhesion, %g without\n", blocks.first, blocks.second,
                difference, withoutAdhesion);
    if (blocks.second == 1) {
      EXPECT_LE(withoutAdhesion, 1e-12);
      EXPECT_LE(difference, 1e-12);
    } else {
      EXPECT_LE(difference, std::max(2 * withoutAdhesion, 1e-12));
    }
  }
}

// T7: adhesion acts on tethering types only. Red blood cells with a
// tethering platelet type that has no cells run as without binding; a red
// blood cell rolling along the binding wall towards a tethered platelet
// feels the wall repulsion only.
TEST(Tethering, AdhesionActsOnlyOnTetheringTypes) {
  const Channel channel = {48, 24, 16, true};
  auto rbcRun = [&channel](bool tethering, bool withPlatelet) {
    Options options;
    options.porous = plateletComponent();
    options.particleEnvelope = 18;
    setBlocks(options, 2, 1, 1);
    options.rbcs = {{9.5, 6.085, 1.75, 90, 0, 0}}; // flat on the bottom wall, its lowest vertices at z = 1.2
    options.plateletType = true;
    if (withPlatelet) { options.platelets = {{15.0, 6.0, 1.093, 90, 0, 0}}; }
    options.binding_enabled = tethering;
    options.wallShearRate = 1000;
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupTethering(hemocell, channel, options, defaultTether());
    hemocell.loadParticles();
    const hemo::HemoCellField * plt = (*hemocell.cellfields)[setup.plt];
    std::vector<T> positions;
    T pltForce = 0;
    for (int s = 1; s <= 400; s++) {
      const bool check = s % 50 == 0;
      const std::map<int, Vertex> before = check ? verticesById(hemocell, setup.rbc) : std::map<int, Vertex>();
      const std::map<int, Vertex> pltBefore =
          check && withPlatelet ? verticesById(hemocell, setup.plt) : std::map<int, Vertex>();
      step(hemocell, setup);
      if (!check) { continue; }
      const std::map<int, Vertex> after = verticesById(hemocell, setup.rbc);
      EXPECT_LT(repulsionError(hemocell, channel, before, after, nullptr), 1e-12) << "RBC, step " << s;
      if (withPlatelet) {
        T scale = 0;
        EXPECT_LT(repulsionError(hemocell, channel, pltBefore, verticesById(hemocell, setup.plt), plt, &scale), 1e-12)
            << "PLT, step " << s;
        pltForce = std::max(pltForce, scale);
      }
      for (const auto & v : after) {
        positions.insert(positions.end(), v.second.position.begin(), v.second.position.end());
      }
    }
    EXPECT_EQ(cells(hemocell, setup.rbc), 1);
    if (withPlatelet) { EXPECT_GT(pltForce, 0.5 * plt->binding.tetherForce); }
    return positions;
  };
  const std::vector<T> without = rbcRun(false, false), with = rbcRun(true, false);
  ASSERT_FALSE(without.empty());
  EXPECT_EQ(pipeflow_test::firstDifference(without, with), -1);
  rbcRun(true, true);
}

// T8: a checkpoint of a tethered platelet whose counter is > 0; the restart
// continues to round-off with the same counters and binds it at the same
// step. The counters are written out (OUTPUT_ARREST_COUNT).
TEST(Tethering, RestartKeepsTheArrestCounters) {
  const int checkpointAt = 300, compareAt = 400, last = 700;
  Tether tether = defaultTether();
  tether.arrestSpeed = 1;
  tether.arrestTime = 2e-5; // 528 binding steps
  struct Run {
    std::vector<T> positions;
    std::vector<int> counters;
    int boundAt = -1;
    std::vector<double> phi;
  };
  auto finish = [&](hemo::HemoCell & hemocell, const BindingChannel & setup, Run & run) {
    for (int s = checkpointAt + 1; s <= last; s++) {
      step(hemocell, setup);
      if (s == compareAt) {
        for (const auto & v : verticesById(hemocell, setup.plt)) {
          run.positions.insert(run.positions.end(), v.second.position.begin(), v.second.position.end());
          run.counters.push_back(v.second.arrestCount);
        }
      }
      if (run.boundAt < 0 && boundPlatelets(hemocell, setup) > 0) { run.boundAt = s; }
    }
    run.phi = solidFraction(hemocell, narrow, hemocell.porous().component("platelet"));
  };

  Options options = restingOptions();
  setBlocks(options, 2, 1, 1);
  std::string checkpoint;
  int counterAtCheckpoint = 0;
  Run original;
  {
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
    options.directory = setup.plt.substr(0, setup.plt.size() - 3);
    hemocell.setOutputs(setup.plt, {hemo::OUTPUT_POSITION, hemo::OUTPUT_ARREST_COUNT});
    hemocell.loadParticles();
    step(hemocell, setup, checkpointAt);
    counterAtCheckpoint = onlyCell(hemocell, setup.plt).arrestCount;
    hemocell.saveCheckPoint();
    checkpoint = hemo::global.checkpointDirectory + "checkpoint.xml";
    hemocell.writeOutput();
    const std::vector<float> written = writtenArrestCounts(hemocell);
    if (plb::global::mpi().isMainProcessor()) {
      EXPECT_EQ(written.size(), size_t((*hemocell.cellfields)[setup.plt]->numVertex));
      for (float v : written) { EXPECT_EQ(v, float(counterAtCheckpoint)); }
    }
    finish(hemocell, setup, original);
  }
  ASSERT_GT(counterAtCheckpoint, 100);
  ASSERT_GT(original.boundAt, compareAt) << "bound before the comparison";
  ASSERT_LT(original.boundAt, last) << "not bound";

  char * args[] = {(char *)"test", NULL};
  std::vector<char> path(checkpoint.begin(), checkpoint.end());
  path.push_back('\0');
  hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  hemocell.loadCheckPoint();
  ASSERT_EQ(hemocell.iter, plb::plint(checkpointAt));
  for (const auto & v : verticesById(hemocell, setup.plt)) { ASSERT_EQ(v.second.arrestCount, counterAtCheckpoint); }
  Run restarted;
  finish(hemocell, setup, restarted);
  EXPECT_TRUE(restarted.counters == original.counters);
  EXPECT_LE(pipeflow_test::largestScaledDifference(original.positions, restarted.positions, 3, 0, 3), 1e-12);
  EXPECT_EQ(restarted.boundAt, original.boundAt);
  EXPECT_TRUE(restarted.phi == original.phi);
}

// Output and statistics do not change a run with transient binding (as
// Thrombus.OutputDoesNotChangeTheRun without it): positions, counters and
// the step of the arrest are bit for bit the same.
TEST(Tethering, OutputDoesNotChangeTheRun) {
  auto run = [](int outputEvery) {
    Options options = restingOptions();
    setBlocks(options, 2, 1, 1);
    options.wallShearRate = 1000;
    Tether tether = defaultTether();
    tether.friction = 7e-4;
    tether.arrestSpeed = 1;
    tether.arrestTime = 8e-6; // 212 binding steps
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
    hemocell.setOutputs(setup.plt, {hemo::OUTPUT_POSITION, hemo::OUTPUT_TRIANGLES, hemo::OUTPUT_FORCE_REPULSION,
                                    hemo::OUTPUT_ARREST_COUNT});
    hemocell.setFluidOutputs({hemo::OUTPUT_VELOCITY, hemo::OUTPUT_BINDING_SITES, hemo::OUTPUT_SOLID_FRACTION});
    hemocell.loadParticles();
    std::vector<T> state;
    int boundAt = -1;
    for (int s = 1; s <= 300; s++) {
      step(hemocell, setup);
      if (outputEvery > 0 && s % outputEvery == 0) {
        hemocell.writeOutput();
        hemo::CellInformationFunctionals::calculateCellVolume(&hemocell);
        hemo::CellInformationFunctionals::clear_list();
      }
      if (boundAt < 0 && boundPlatelets(hemocell, setup) > 0) { boundAt = s; }
      if (s % 50 == 0 && boundAt < 0) {
        for (const auto & v : verticesById(hemocell, setup.plt)) {
          state.insert(state.end(), v.second.position.begin(), v.second.position.end());
          state.insert(state.end(), v.second.repulsion.begin(), v.second.repulsion.end());
          state.push_back(T(v.second.arrestCount));
        }
      }
    }
    state.push_back(T(boundAt));
    return state;
  };
  const std::vector<T> quiet = run(0), busy = run(7);
  ASSERT_GT(quiet.back(), 0) << "not bound";
  EXPECT_EQ(pipeflow_test::firstDifference(quiet, busy), -1);
}

// Set-up checks (plan, 4.7): wall repulsion, the tether range and other
// settings, the friction bound (T4) and the range of the counter.
TEST(Tethering, SetupErrors) {
  EXPECT_EQ(setupError(defaultTether()), "");
  EXPECT_NE(setupError(defaultTether(), false).find("needs wall repulsion"), std::string::npos);
  Tether far = defaultTether();
  far.range = 0.6;
  EXPECT_NE(setupError(far).find("<tetherRange>"), std::string::npos);
  Tether negative = defaultTether();
  negative.force = -1;
  EXPECT_NE(setupError(negative).find("<tetherForce>"), std::string::npos);
  Tether vertices = defaultTether();
  vertices.minVertices = 0;
  EXPECT_NE(setupError(vertices).find("<minTetheredVertices>"), std::string::npos);
  Tether window = defaultTether();
  window.shearMin = 100;
  window.shearMax = 50;
  EXPECT_NE(setupError(window).find("<tetherShearMin>"), std::string::npos);
  Tether longArrest = defaultTether();
  longArrest.arrestTime = 1; // 2.6e7 binding steps
  EXPECT_NE(setupError(longArrest).find("<arrestTime>"), std::string::npos);
  // T4, the friction bound gamma dt / dm * interval * vertices per node <=
  // 0.5: here 1.44e-3 pN s/um with the adhesion update interval 1, half of it with 2.
  Tether friction = defaultTether();
  friction.friction = 1.4e-3;
  EXPECT_EQ(setupError(friction), "");
  friction.updateEvery = 2;
  const std::string error = setupError(friction);
  EXPECT_NE(error.find("<tetherFriction>"), std::string::npos) << error;
  EXPECT_NE(error.find("unstable"), std::string::npos) << error;
}

// The XML of the binding modes: unknown elements and modes are fatal, and
// the mode direct needs <bindingDistance>.
TEST(Tethering, BindingXml) {
  auto error = [](const std::string & binding) {
    char * args[] = {(char *)"test", NULL};
    hemo::FatalErrorsThrow guard;
    try {
      Options options = restingOptions();
      options.binding = binding;
      hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
      setupBinding(hemocell, narrow, options);
    } catch (const hemo::FatalError & e) { return std::string(e.what()); }
    return std::string();
  };
  EXPECT_NE(error("<Binding><mode>sticky</mode></Binding>").find("direct or tethered"), std::string::npos);
  EXPECT_NE(error("<Binding><mode>tethered</mode><tetherForse>1</tetherForse></Binding>").find("tetherForse"),
            std::string::npos);
  EXPECT_NE(error("<Binding><mode>tethered</mode><tetherRange>0.25</tetherRange><arrestSpeed>1</arrestSpeed>"
                  "<arrestTime>1e-6</arrestTime></Binding>")
                .find("tetherForce"),
            std::string::npos);
  EXPECT_NE(error("<Binding><mode>direct</mode></Binding>").find("bindingDistance"), std::string::npos);
  EXPECT_EQ(error("<Binding><mode>direct</mode></Binding><bindingDistance>0.5</bindingDistance>"), "");
}
