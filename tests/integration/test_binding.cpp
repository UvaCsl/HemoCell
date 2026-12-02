#include "gtest/gtest.h"
#include "binding_setup.h"
#include "pipeflow_setup.h"
#include "cellInfo.h"
#include "error.h"

#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <vector>

// Binding (plan, sections 3.4 and 6, B1 to B6): platelets near binding nodes
// are removed and deposit solid fraction in the nodes they cover. Run on 1
// and 2 ranks (unit, unit_mpi).

using namespace binding_test;

namespace {

/// 24 x 16 x 12 nodes, walls at z = 0 and 11.
const Channel narrow = {24, 16, 12, true};

/// A platelet lying flat on the bottom wall (short axis along z): its
/// vertices span z = 1.51 to 3.69 lattice spacings, so the lowest are 1.51
/// from the wall nodes; x from 3.6 to 8.6, inside block 0 of 2 x 1 x 1 blocks.
const Placement onTheWall = {3.065, 4.185, 1.3, 90, 0, 0};

/// A porous component "platelet" that binds platelets.
std::string impermeablePlatelet(T fraction) {
  std::ostringstream xml;
  xml << "<component><name>platelet</name><permeabilityLaw>impermeable</permeabilityLaw>" << "<referenceSolidFraction>"
      << fraction << "</referenceSolidFraction><bindsPlatelets>1</bindsPlatelets>" << "</component>";
  return xml.str();
}

/// A component of resistance @p alpha at solid fraction 1, at tau = 1 (nu dt = dx^2 / 6).
std::string linearComponent(const std::string & name, T alpha, bool binds) {
  std::ostringstream xml;
  xml.precision(17);
  xml << "<component><name>" << name << "</name><permeabilityLaw>linear</permeabilityLaw>" << "<referencePermeability>"
      << 5e-7 * 5e-7 / 6 / alpha << "</referencePermeability>"
      << "<referenceSolidFraction>1</referenceSolidFraction><bindsPlatelets>" << (binds ? 1 : 0)
      << "</bindsPlatelets></component>";
  return xml.str();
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

/// The geometry walls of a channel (z = 0 and nz - 1).
std::set<Node> geometryWalls(const Channel & channel) {
  std::set<Node> nodes;
  for (plb::plint x = 0; x < channel.nx; x++) {
    for (plb::plint y = 0; y < channel.ny; y++) {
      nodes.insert(Node{x, y, 0});
      nodes.insert(Node{x, y, channel.nz - 1});
    }
  }
  return nodes;
}

std::vector<double> bindingFlags(hemo::HemoCell & hemocell, const Channel & channel) {
  hemo::PorousMedium & porous = hemocell.porous();
  return gatherNodes(hemocell, channel, [&porous](plb::plint bid, plb::plint x, plb::plint y, plb::plint z) {
    return double(porous.bindingNodes().getComponent(bid).get(x, y, z));
  });
}

/// The fatal error of setting up a narrow channel with one platelet, "" if none.
std::string setupError(const Options & options) {
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  try {
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    setupBinding(hemocell, narrow, options);
    hemocell.iterate();
  } catch (const hemo::FatalError & e) { return e.what(); }
  return "";
}

} // namespace

// B1: a platelet next to wall binding sites binds; its particles are gone on
// all blocks and its inner nodes hold its solid fraction. Below the wall
// resistance they stay drag nodes, with an impermeable law they are clot
// walls after the same step.
TEST(Binding, PlateletDepositsItsInnerNodes) {
  for (bool impermeable : {false, true}) {
    SCOPED_TRACE(impermeable ? "impermeable" : "linear law");
    Options options;
    setBlocks(options, 2, 1, 1);
    options.porous = "<bindingSolidFraction>0.5</bindingSolidFraction>" +
                     (impermeable ? impermeablePlatelet(1) : linearComponent("platelet", 100, true));
    options.platelets = {onTheWall};
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, narrow, options);
    hemocell.loadParticles();
    const std::set<Node> inner = innerNodes(hemocell, setup, setup.plt);
    // 4/3 pi 2.5^2 * 1.09 = 28.5 nodes in the ellipsoid.
    ASSERT_GE(inner.size(), 20u);
    ASSERT_LE(inner.size(), 40u);
    ASSERT_EQ(cells(hemocell, setup.plt), 1);

    step(hemocell, setup);
    hemo::PorousMedium & porous = hemocell.porous();
    EXPECT_EQ(particleCount(hemocell, setup.plt), 0); // envelope copies included
    EXPECT_EQ(boundPlatelets(hemocell, setup), 1);
    const T volume = T(inner.size()) * hemo::param::dx * hemo::param::dx * hemo::param::dx;
    EXPECT_NEAR(porous.depositedSolidVolume(), volume, 1e-12 * volume);
    const std::vector<double> phi = solidFraction(hemocell, narrow, porous.component("platelet"));
    EXPECT_EQ(nonzeroNodes(narrow, phi), inner);
    for (const Node & node : inner) { EXPECT_EQ(phi[at(narrow, node)], 1.); }

    // Binding nodes: the wall sites and the deposit (solid fraction 1 >= 0.5).
    std::set<Node> binding = inner;
    for (plb::plint x = 0; x < narrow.nx; x++) {
      for (plb::plint y = 0; y < narrow.ny; y++) { binding.insert(Node{x, y, 0}); }
    }
    EXPECT_EQ(nonzeroNodes(narrow, bindingFlags(hemocell, narrow)), binding);

    std::set<Node> wallNodes = geometryWalls(narrow);
    if (impermeable) { wallNodes.insert(inner.begin(), inner.end()); }
    EXPECT_EQ(nonzeroNodes(narrow, walls(hemocell, narrow)), wallNodes);
    EXPECT_EQ(porous.convertedNodes(), impermeable ? plb::plint(inner.size()) : 0);
    if (!impermeable) {
      plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *hemocell.lattice;
      const std::vector<double> alpha =
          gatherNodes(hemocell, narrow, [&lattice](plb::plint bid, plb::plint x, plb::plint y, plb::plint z) {
            return *lattice.getComponent(bid).get(x, y, z).getExternal(
                DESCRIPTOR<T>::ExternalField::resistanceBeginsAt);
          });
      EXPECT_EQ(nonzeroNodes(narrow, alpha), inner);
      for (const Node & node : inner) { EXPECT_NEAR(alpha[at(narrow, node)], 100., 1e-9); }
    }
  }
}

// B1: no binding beyond the binding distance or outside the shear window.
// The lowest vertices are 1.51 lattice spacings from the wall nodes, at the
// node z = 2, where the wall shear rate of 1000/s has dropped to 700/s.
TEST(Binding, OnlyWithinTheDistanceAndTheShearWindow) {
  struct Case {
    const char * binding;
    bool binds;
  };
  const Case cases[] = {
      {"<bindingDistance>1</bindingDistance><shearThreshold>300</shearThreshold><shearMax>1500</shearMax>", true},
      {"<bindingDistance>1</bindingDistance><shearThreshold>1500</shearThreshold>", false},
      {"<bindingDistance>1</bindingDistance><shearMax>300</shearMax>", false},
      {"<bindingDistance>0.8</bindingDistance>", true},  // 1.6 lattice spacings
      {"<bindingDistance>0.7</bindingDistance>", false}, // 1.4 lattice spacings
  };
  for (const Case & c : cases) {
    SCOPED_TRACE(c.binding);
    Options options;
    options.porous = impermeablePlatelet(1);
    options.binding = c.binding;
    options.platelets = {onTheWall};
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, narrow, options);
    hemocell.loadParticles();
    step(hemocell, setup);
    EXPECT_EQ(boundPlatelets(hemocell, setup), c.binds ? 1 : 0);
    EXPECT_EQ(cells(hemocell, setup.plt), c.binds ? 0 : 1);
  }
}

// B2: platelets across a block boundary and across the periodic boundaries in
// x and y give the same deposit on one block and on two blocks (and ranks);
// no node is written twice (each holds the deposited 0.4, not more).
TEST(Binding, SameDepositOnEveryDecomposition) {
  const Channel channel = {32, 16, 12, true};
  std::vector<std::vector<double>> phis, wallFields;
  std::vector<plb::plint> bound;
  std::vector<double> volumes;
  for (int blocksX : {1, 2}) {
    SCOPED_TRACE(blocksX);
    Options options;
    setBlocks(options, blocksX, 1, 1);
    options.porous = "<bindingSolidFraction>0.3</bindingSolidFraction>" + impermeablePlatelet(0.4);
    options.binding += "<boundSolidFraction>0.4</boundSolidFraction>";
    // Centres at x = 16.13 (the block boundary), x = 0.21 and y = 0.29 (periodic boundaries).
    options.platelets = {{8.065, 2.185, 1.3, 90, 0, 0}, {0.105, 6.185, 1.3, 90, 0, 0}, {4.065, 0.145, 1.3, 90, 0, 0}};
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, channel, options);
    hemocell.loadParticles();
    ASSERT_EQ(cells(hemocell, setup.plt), 3);
    const std::set<Node> inner = innerNodes(hemocell, setup, setup.plt);
    ASSERT_GE(inner.size(), 60u);

    step(hemocell, setup);
    hemo::PorousMedium & porous = hemocell.porous();
    EXPECT_EQ(particleCount(hemocell, setup.plt), 0);
    phis.push_back(solidFraction(hemocell, channel, porous.component("platelet")));
    EXPECT_EQ(nonzeroNodes(channel, phis.back()), inner);
    for (const Node & node : inner) { EXPECT_EQ(phis.back()[at(channel, node)], 0.4); }
    wallFields.push_back(walls(hemocell, channel));
    std::set<Node> wallNodes = geometryWalls(channel);
    wallNodes.insert(inner.begin(), inner.end());
    EXPECT_EQ(nonzeroNodes(channel, wallFields.back()), wallNodes);
    bound.push_back(boundPlatelets(hemocell, setup));
    volumes.push_back(porous.depositedSolidVolume());
  }
  EXPECT_EQ(bound[0], 3);
  EXPECT_EQ(bound[1], 3);
  EXPECT_TRUE(phis[0] == phis[1]);
  EXPECT_TRUE(wallFields[0] == wallFields[1]);
  EXPECT_DOUBLE_EQ(volumes[0], volumes[1]);
}

// B3: a second platelet binds to the deposit of the first.
TEST(Binding, PlateletsBindToTheDeposit) {
  Options options;
  setBlocks(options, 2, 1, 1);
  options.porous = "<bindingSolidFraction>0.5</bindingSolidFraction>" + impermeablePlatelet(1);
  // The second platelet lies 0.5 lattice spacings above the first: 1.2 from
  // the first one's inner nodes at z = 3, 4.2 from the wall.
  options.platelets = {onTheWall, {3.065, 4.185, 2.638, 90, 0, 0}};
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupBinding(hemocell, narrow, options);
  hemocell.loadParticles();
  ASSERT_EQ(cells(hemocell, setup.plt), 2);
  const std::map<plb::plint, std::vector<hemo::Array<T, 3>>> loaded = gatherCells(hemocell, setup.plt);

  step(hemocell, setup); // the first binds to the wall
  EXPECT_EQ(boundPlatelets(hemocell, setup), 1);
  EXPECT_EQ(cells(hemocell, setup.plt), 1);
  const std::set<Node> first =
      nonzeroNodes(narrow, solidFraction(hemocell, narrow, hemocell.porous().component("platelet")));
  const std::set<Node> second = innerNodes(hemocell, setup, setup.plt);
  ASSERT_FALSE(first.empty());
  ASSERT_FALSE(second.empty());

  step(hemocell, setup); // the second binds to the deposit
  EXPECT_EQ(boundPlatelets(hemocell, setup), 2);
  EXPECT_EQ(cells(hemocell, setup.plt), 0);
  std::set<Node> both = first;
  both.insert(second.begin(), second.end());
  EXPECT_EQ(both.size(), first.size() + second.size());
  EXPECT_EQ(nonzeroNodes(narrow, solidFraction(hemocell, narrow, hemocell.porous().component("platelet"))), both);
}

// Nodes bind platelets if the solid fraction of the components that bind
// platelets reaches <bindingSolidFraction> (here no wall binding sites).
TEST(Binding, NodesOfBindingComponentsBind) {
  struct Case {
    const char * component;
    T phi;
    bool binds;
  };
  const Case cases[] = {{"binder", 0.6, true}, {"binder", 0.4, false}, {"inert", 0.6, false}};
  for (const Case & c : cases) {
    SCOPED_TRACE(std::string(c.component) + " " + std::to_string(c.phi));
    Options options;
    options.wallSites = false;
    options.porous = "<bindingSolidFraction>0.5</bindingSolidFraction>" + impermeablePlatelet(1) +
                     linearComponent("binder", 10, true) + linearComponent("inert", 10, false);
    options.platelets = {onTheWall};
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, narrow, options);
    // The first fluid layer under the platelet, 0.51 below its lowest vertices.
    hemocell.porous().setSolidFraction(hemocell.porous().component(c.component), plb::Box3D(2, 10, 4, 12, 1, 1), c.phi);
    hemocell.loadParticles();
    step(hemocell, setup);
    EXPECT_EQ(boundPlatelets(hemocell, setup), c.binds ? 1 : 0);
  }
}

TEST(Binding, SettingsFromTheCellFile) {
  struct Case {
    const char * binding;
    T distance, shearMin, shearMax, fraction;
  };
  const T infinity = std::numeric_limits<T>::infinity();
  const Case cases[] = {
      {"<bindingDistance>0.75</bindingDistance><shearThreshold>200</shearThreshold><shearMax>3000</shearMax>"
       "<boundSolidFraction>0.5</boundSolidFraction>",
       1.5, 200, 3000, 0.5},
      {"<bindingDistance>1</bindingDistance>", 2, 0, infinity, 1},
      // Deprecated, in lattice units.
      {"<distanceThreshold>1.5</distanceThreshold><solidifyThreshold>0.004</solidifyThreshold>", 1.5, 0, infinity, 1},
  };
  for (const Case & c : cases) {
    SCOPED_TRACE(c.binding);
    Options options;
    options.porous = linearComponent("fibrin", 10, false) + impermeablePlatelet(1);
    options.binding = c.binding;
    options.platelets = {onTheWall};
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, narrow, options);
    const hemo::HemoCellField::Binding & binding = (*hemocell.cellfields)[setup.plt]->binding;
    EXPECT_DOUBLE_EQ(binding.distance, c.distance);
    EXPECT_EQ(binding.shearMin, c.shearMin);
    EXPECT_EQ(binding.shearMax, c.shearMax);
    EXPECT_EQ(binding.solidFraction, c.fraction);
    EXPECT_EQ(binding.component, hemocell.porous().component("platelet"));
    EXPECT_TRUE((*hemocell.cellfields)[setup.plt]->doSolidifyMechanics);
  }
}

TEST(Binding, InvalidSettingsAreFatal) {
  struct Case {
    const char * binding;
    const char * message;
  };
  const Case cases[] = {
      {"", "needs <bindingDistance>"},
      {"<bindingDistance>0</bindingDistance>", "must be positive"},
      {"<bindingDistance>1.5</bindingDistance>", "at most the fluid envelope"}, // 3 lattice spacings
      {"<bindingDistance>1</bindingDistance><shearThreshold>100</shearThreshold><shearMax>50</shearMax>", "<shearMax>"},
      {"<bindingDistance>1</bindingDistance><boundSolidFraction>1.5</boundSolidFraction>", "<boundSolidFraction>"},
      {"<bindingDistance>1</bindingDistance><boundComponent>fibrin</boundComponent>", "no component named fibrin"},
  };
  for (const Case & c : cases) {
    SCOPED_TRACE(c.binding);
    Options options;
    options.porous = impermeablePlatelet(1);
    options.binding = c.binding;
    options.platelets = {onTheWall};
    const std::string error = setupError(options);
    EXPECT_NE(error.find(c.message), std::string::npos) << error;
  }
}

TEST(Binding, NeedsAPorousMedium) {
  Options options;
  options.noPorousMedium = true;
  options.wallSites = false;
  options.platelets = {onTheWall};
  std::string error = setupError(options); // enableSolidifyMechanics()
  EXPECT_NE(error.find("needs a porous medium"), std::string::npos) << error;
  options.platelets.clear(); // <enableSolidifyMechanics> alone: sanityCheck()
  error = setupError(options);
  EXPECT_NE(error.find("needs a <porousMedium> section"), std::string::npos) << error;
}

// The binding step runs at steps with synchronised particles: by default at
// every particle velocity update, and only at multiples of it.
TEST(Binding, BindingIntervalFollowsTheParticleUpdates) {
  for (unsigned int interval : {0u, 4u, 3u}) {
    SCOPED_TRACE(interval);
    Options options;
    options.porous = impermeablePlatelet(1);
    options.platelets = {onTheWall};
    char * args[] = {(char *)"test", NULL};
    hemo::FatalErrorsThrow guard;
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, narrow, options);
    hemocell.setParticleVelocityUpdateTimeScaleSeparation(2);
    hemocell.setMaterialTimeScaleSeparation(setup.plt, 2);
    if (interval > 0) { hemocell.setSolidifyTimeScaleSeperation(interval); }
    hemocell.loadParticles();
    try {
      hemocell.iterate();
      EXPECT_NE(interval, 3u) << "accepted";
      EXPECT_EQ(hemocell.cellfields->solidifyTimescale, interval > 0 ? interval : 2u);
    } catch (const hemo::FatalError & e) {
      EXPECT_EQ(interval, 3u) << e.what();
      EXPECT_NE(std::string(e.what()).find("binding interval"), std::string::npos) << e.what();
    }
  }
}

namespace {

/// Positions (or another vector) of the particles of a cell type on this rank, in storage order.
template <class F>
std::vector<T> particleValues(hemo::HemoCell & hemocell, const std::string & type, F value) {
  const unsigned char ctype = (*hemocell.cellfields)[type]->ctype;
  std::vector<T> values;
  for (plb::plint bid : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
    for (const hemo::HemoCellParticle & p : hemocell.cellfields->immersedParticles->getComponent(bid).particles) {
      if (p.sv.celltype != ctype) { continue; }
      const hemo::Array<T, 3> & v = value(p);
      values.insert(values.end(), v.begin(), v.end());
    }
  }
  return values;
}

/// Vertex positions of the complete cells of a type, by cell ID and vertex ID (all ranks).
std::vector<T> cellPositions(hemo::HemoCell & hemocell, const std::string & type) {
  std::vector<T> positions;
  for (const auto & cell : gatherCells(hemocell, type)) {
    for (const hemo::Array<T, 3> & v : cell.second) { positions.insert(positions.end(), v.begin(), v.end()); }
  }
  return positions;
}

/// Remove every particle of every block (as if the cells had left).
void removeAllParticles(hemo::HemoCell & hemocell) {
  for (plb::plint bid : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
    hemo::HemoCellParticleField & field = hemocell.cellfields->immersedParticles->getComponent(bid);
    for (hemo::HemoCellParticle & p : field.particles) { p.setTag(1); }
    field.removeParticles(1);
  }
}

/// Nodes of @p box (absolute) that hold a cell vertex (nearest node), on all ranks.
plb::plint occupiedNodes(hemo::HemoCell & hemocell, const plb::Box3D & box) {
  plb::plint occupied = 0;
  for (plb::plint bid : hemocell.lattice->getLocalInfo().getBlocks()) {
    hemo::HemoCellParticleField & particles = hemocell.cellfields->immersedParticles->getComponent(bid);
    plb::SmartBulk3D bulk(hemocell.lattice->getMultiBlockManagement(), bid);
    plb::Box3D inside;
    if (!plb::intersect(bulk.getBulk(), box, inside)) { continue; }
    const plb::Box3D local = bulk.toLocal(inside);
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          if (particles.particlesAtNode(x, y, z) > 0) { occupied++; }
        }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(occupied, MPI_SUM);
  return occupied;
}

/// The wall-repulsion nodes of all blocks and ranks, absolute.
std::set<Node> repulsionNodes(hemo::HemoCell & hemocell) {
  std::vector<double> local;
  for (plb::plint bid : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
    hemo::HemoCellParticleField & field = hemocell.cellfields->immersedParticles->getComponent(bid);
    const plb::Dot3D location = hemocell.lattice->getComponent(bid).getLocation();
    for (const plb::Dot3D & b : field.boundaryParticles) {
      local.insert(local.end(), {double(b.x + location.x), double(b.y + location.y), double(b.z + location.z)});
    }
  }
  const int size = plb::global::mpi().getSize();
  int count = int(local.size());
  std::vector<int> counts(size), offsets(size, 0);
  MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  for (int r = 1; r < size; r++) { offsets[r] = offsets[r - 1] + counts[r - 1]; }
  std::vector<double> all(offsets[size - 1] + counts[size - 1]);
  MPI_Allgatherv(local.data(), count, MPI_DOUBLE, all.data(), counts.data(), offsets.data(), MPI_DOUBLE,
                 MPI_COMM_WORLD);
  std::set<Node> nodes;
  for (size_t i = 0; i < all.size(); i += 3) {
    nodes.insert(Node{plb::plint(all[i]), plb::plint(all[i + 1]), plb::plint(all[i + 2])});
  }
  return nodes;
}

} // namespace

// B4: a checkpoint between the binding of the first and of the second
// platelet; the restart continues to round-off with the same bound cells.
TEST(Binding, RestartDuringAggregation) {
  Options options;
  setBlocks(options, 2, 1, 1);
  options.porous = "<bindingSolidFraction>0.5</bindingSolidFraction>" + impermeablePlatelet(1);
  // Two stacked platelets (as in PlateletsBindToTheDeposit) and one that does not bind.
  options.platelets = {onTheWall, {3.065, 4.185, 2.638, 90, 0, 0}, {9.065, 4.185, 3.0, 90, 0, 0}};
  char * args[] = {(char *)"test", NULL};
  std::string checkpointFile;
  std::vector<double> phi, wallField, lattice;
  std::vector<T> positions;
  plb::plint bound = 0;
  double volume = 0;
  {
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, narrow, options);
    options.directory = setup.plt.substr(0, setup.plt.size() - 3);
    hemocell.loadParticles();
    step(hemocell, setup);
    ASSERT_EQ(boundPlatelets(hemocell, setup), 1);
    hemocell.saveCheckPoint();
    checkpointFile = hemo::global.checkpointDirectory + "checkpoint.xml";
    step(hemocell, setup, 4);
    ASSERT_EQ(boundPlatelets(hemocell, setup), 2);
    ASSERT_EQ(cells(hemocell, setup.plt), 1);
    phi = solidFraction(hemocell, narrow, hemocell.porous().component("platelet"));
    wallField = walls(hemocell, narrow);
    lattice = porous_test::gatherLattice(hemocell, narrow);
    positions = cellPositions(hemocell, setup.plt);
    bound = boundPlatelets(hemocell, setup);
    volume = hemocell.porous().depositedSolidVolume();
  }
  std::vector<char> path(checkpointFile.begin(), checkpointFile.end());
  path.push_back('\0');
  hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupBinding(hemocell, narrow, options);
  hemocell.loadCheckPoint();
  EXPECT_EQ(boundPlatelets(hemocell, setup), 1);
  step(hemocell, setup, 4);
  EXPECT_EQ(boundPlatelets(hemocell, setup), bound);
  EXPECT_DOUBLE_EQ(hemocell.porous().depositedSolidVolume(), volume);
  EXPECT_TRUE(solidFraction(hemocell, narrow, hemocell.porous().component("platelet")) == phi);
  EXPECT_TRUE(walls(hemocell, narrow) == wallField);
  // A restart reorders the particles (D12): round-off.
  const std::vector<T> restartedPositions = cellPositions(hemocell, setup.plt);
  ASSERT_EQ(restartedPositions.size(), positions.size());
  EXPECT_LE(pipeflow_test::largestScaledDifference(positions, restartedPositions, 3, 0, 3), 1e-12);
  const std::vector<double> restartedLattice = porous_test::gatherLattice(hemocell, narrow);
  ASSERT_EQ(restartedLattice.size(), lattice.size());
  EXPECT_LE(pipeflow_test::largestScaledDifference(lattice, restartedLattice, 1, 0, 1), 1e-8);
}

// Dense drag nodes (solid fraction at or above <repulsionSolidFraction>) join
// the wall-repulsion list where they touch other nodes, and leave it again.
TEST(Binding, DenseNodesJoinTheWallRepulsionList) {
  Options options;
  setBlocks(options, 2, 1, 1);
  options.porous = "<repulsionSolidFraction>0.5</repulsionSolidFraction>" + linearComponent("dense", 50, false);
  options.binding_enabled = false;
  options.wallSites = false;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupBinding(hemocell, narrow, options);
  hemocell.enableBoundaryParticles(5., 0.5, 1);
  const std::set<Node> wallsOnly = repulsionNodes(hemocell);
  ASSERT_FALSE(wallsOnly.empty());

  const plb::Box3D box(9, 15, 3, 12, 4, 6); // across the block boundary at x = 12
  hemo::PorousMedium & porous = hemocell.porous();
  porous.setSolidFraction(porous.component("dense"), box, 0.6);
  std::set<Node> expected = wallsOnly;
  for (plb::plint x = box.x0; x <= box.x1; x++) {
    for (plb::plint y = box.y0; y <= box.y1; y++) {
      for (plb::plint z = box.z0; z <= box.z1; z++) {
        if (x == box.x0 || x == box.x1 || y == box.y0 || y == box.y1 || z == box.z0 || z == box.z1) {
          expected.insert(Node{x, y, z});
        }
      }
    }
  }
  EXPECT_EQ(repulsionNodes(hemocell), expected);
  porous.setSolidFraction(porous.component("dense"), box, 0.4);
  EXPECT_EQ(repulsionNodes(hemocell), wallsOnly);
}

// B5: dense drag nodes repel cell vertices exactly as walls at the same nodes do.
TEST(Binding, DenseNodesRepelLikeWalls) {
  const Channel channel = {40, 24, 16, true};
  const plb::Box3D box(24, 30, 0, 23, 1, 4); // in front of the red blood cell, on the bottom wall
  std::vector<std::vector<T>> forces;
  for (int variant = 0; variant < 3; variant++) { // dense nodes, walls, dense nodes without repulsion
    SCOPED_TRACE(variant);
    Options options;
    setBlocks(options, 2, 1, 1);
    options.particleEnvelope = 18;
    options.porous = std::string(variant == 2 ? "" : "<repulsionSolidFraction>0.5</repulsionSolidFraction>") +
                     linearComponent("dense", 50, false);
    options.binding_enabled = false;
    options.wallSites = false;
    options.wallShearRate = 0;
    // Lying flat on the bottom wall, its edge at x = 23.3: 0.7 from the box.
    options.rbcs = {{7.75, 6.085, 2.0, 90, 0, 0}};
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const BindingChannel setup = setupBinding(hemocell, channel, options);
    if (variant == 1) {
      plb::defineDynamics(*hemocell.lattice, box, new plb::BounceBack<T, DESCRIPTOR>(1.));
    } else {
      hemocell.porous().setSolidFraction(hemocell.porous().component("dense"), box, 1.);
    }
    hemocell.loadParticles();
    ASSERT_EQ(cells(hemocell, setup.rbc), 1);
    hemocell.enableBoundaryParticles(5., 0.5, 1);
    hemocell.cellfields->applyBoundaryRepulsionForce(true);
    forces.push_back(
        particleValues(hemocell, setup.rbc, [](const hemo::HemoCellParticle & p) -> const hemo::Array<T, 3> & {
          return p.sv.force_repulsion;
        }));
  }
  ASSERT_EQ(forces[0].size(), forces[1].size());
  EXPECT_TRUE(forces[0] == forces[1]); // the same nodes in the same order
  T largestDifference = 0;
  for (size_t i = 0; i < forces[0].size(); i++) {
    largestDifference = std::max(largestDifference, std::fabs(forces[0][i] - forces[2][i]));
  }
  plb::global::mpi().reduceAndBcast(largestDifference, MPI_MAX);
  EXPECT_GT(largestDifference, 0); // the box adds repulsion
}

// B5: a red blood cell carried against a dense deposit (drag nodes, solid
// fraction above <repulsionSolidFraction>) with wall repulsion is not deleted
// and no vertex gets deeper into the deposit than the repulsion cutoff. The
// drag deflects the flow, and with it the cell, as no-slip walls do; the
// repulsion adds the force walls would (DenseNodesRepelLikeWalls). In very
// permeable material (resistance 0.01) the cell enters 1.8 lattice
// spacings deep with or without the repulsion.
TEST(Binding, RedBloodCellAtADenseDeposit) {
  const Channel channel = {48, 24, 16, true};
  const plb::Box3D box(28, 34, 0, 23, 1, 5);
  Options options;
  setBlocks(options, 2, 1, 1);
  options.particleEnvelope = 18;
  // Resistance 50: permeability 8e-16 m^2, Brinkman length 0.06 lattice spacings.
  options.porous = "<repulsionSolidFraction>0.5</repulsionSolidFraction>" + linearComponent("dense", 50, false);
  options.binding_enabled = false;
  options.wallSites = false;
  options.wallShearRate = 0;
  // Lying flat on the bottom wall, x from 11.2 to 26.8 and z from 1.2 to 5.8: its edge 1.2 before the deposit.
  options.rbcs = {{9.5, 6.085, 1.75, 90, 0, 0}};
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  BindingChannel setup = setupBinding(hemocell, channel, options);
  // u_max = 0.02 lattice units between the walls (H = 14) without the deposit.
  setup.force = 0.02 * 8 * hemo::param::nu_lbm / (14. * 14.);
  hemocell.porous().setSolidFraction(hemocell.porous().component("dense"), box, 1.);
  hemocell.loadParticles();
  const T cutoff = 1.; // 0.5 um
  hemocell.enableBoundaryParticles(5., 0.5, 1);
  ASSERT_EQ(cells(hemocell, setup.rbc), 1);
  T deepest = -std::numeric_limits<T>::infinity(), front = -std::numeric_limits<T>::infinity();
  for (int i = 0; i < 8; i++) {
    step(hemocell, setup, 50);
    const std::vector<T> positions = cellPositions(hemocell, setup.rbc);
    ASSERT_FALSE(positions.empty()) << "deleted after " << hemocell.iter << " steps";
    for (size_t v = 0; v < positions.size(); v += 3) {
      const T x = positions[v], z = positions[v + 2];
      if (z > box.z1) { continue; }
      front = std::max(front, x);
      // Depth below the faces of the deposit (x = 28, x = 34, z = 5).
      if (x >= box.x0 && x <= box.x1) { deepest = std::max(deepest, std::min({x - box.x0, box.x1 - x, box.z1 - z})); }
    }
  }
  EXPECT_GE(front, box.x0 - cutoff) << "the cell did not reach the deposit";
  EXPECT_LE(deepest, cutoff);
  EXPECT_EQ(cells(hemocell, setup.rbc), 1);
}

// B6: an RBC resting on nodes whose solid fraction is raised past the wall
// resistance, across the block boundary. With protectCells the nodes that
// hold a vertex stay pending and the cell survives; they convert once it is
// gone. Without, the cell is deleted (and reported). The same with one and with two blocks.
TEST(Binding, ProtectCellsWithRedBloodCells) {
  const Channel channel = {40, 24, 16, true};
  const plb::Box3D box(10, 30, 4, 20, 1, 2);
  const plb::plint boxNodes = 21 * 17 * 2;
  for (bool protect : {true, false}) {
    std::vector<plb::plint> results;
    for (int blocksX : {1, 2}) {
      SCOPED_TRACE(std::string(protect ? "protected, " : "unprotected, ") + std::to_string(blocksX) + " blocks");
      Options options;
      setBlocks(options, blocksX, 1, 1);
      options.particleEnvelope = 18;
      options.porous = std::string("<protectCells>") + (protect ? "1" : "0") + "</protectCells>" +
                       "<component><name>plug</name><permeabilityLaw>impermeable</permeabilityLaw>"
                       "<referenceSolidFraction>1</referenceSolidFraction></component>";
      options.binding_enabled = false;
      options.wallSites = false;
      options.wallShearRate = 0;
      options.reportDeletedCells = true;
      options.rbcs = {{10.065, 6.085, 2.0, 90, 0, 0}}; // centred on the block boundary x = 20
      char * args[] = {(char *)"test", NULL};
      hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
      const BindingChannel setup = setupBinding(hemocell, channel, options);
      hemocell.loadParticles();
      step(hemocell, setup); // synchronised envelopes
      ASSERT_EQ(cells(hemocell, setup.rbc), 1);
      hemo::PorousMedium & porous = hemocell.porous();
      porous.setSolidFraction(porous.component("plug"), box, 1.);
      const plb::plint occupied = occupiedNodes(hemocell, box);
      ASSERT_GT(occupied, 0);

      testing::internal::CaptureStdout();
      step(hemocell, setup); // a wall update
      const std::string out = testing::internal::GetCapturedStdout();
      int reported = out.find("Particle deleted") != std::string::npos;
      MPI_Allreduce(MPI_IN_PLACE, &reported, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      const plb::plint survived = cells(hemocell, setup.rbc);
      results.insert(results.end(), {porous.pendingNodes(), porous.convertedNodes(), survived});
      if (protect) {
        EXPECT_EQ(porous.pendingNodes(), occupied);
        EXPECT_EQ(porous.convertedNodes(), boxNodes - occupied);
        EXPECT_EQ(survived, 1);
        EXPECT_FALSE(reported);
        removeAllParticles(hemocell); // the cell has left
        step(hemocell, setup);
        EXPECT_EQ(porous.pendingNodes(), 0);
        EXPECT_EQ(porous.convertedNodes(), boxNodes);
      } else {
        EXPECT_EQ(porous.pendingNodes(), 0);
        EXPECT_EQ(porous.convertedNodes(), boxNodes);
        EXPECT_EQ(survived, 0);
        EXPECT_TRUE(reported);
      }
    }
    for (size_t i = 0; i < 3; i++) { EXPECT_EQ(results[i], results[i + 3]) << i; }
  }
}
