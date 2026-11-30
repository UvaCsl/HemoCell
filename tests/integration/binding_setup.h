// Channels with binding platelets (and red blood cells) for the binding tests
// (tests/integration/test_binding.cpp): a body-force driven flow between
// walls at z = 0 and z = nz - 1, periodic in x and y, with cell files written
// by the test.
#ifndef HEMOCELL_TESTS_BINDING_SETUP_H
#define HEMOCELL_TESTS_BINDING_SETUP_H

#include "porous_setup.h"
#include "pltSimpleModel.h"
#include "rbcHighOrderModel.h"
#include "shearRate.h"

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace binding_test {

using porous_test::Channel;

constexpr const char * plt_template = "tests/validation/pipeflow/PLT.xml";
constexpr const char * rbc_template = "tests/validation/pipeflow/RBC.xml";

/// A cell of a .pos file: centre [micrometre], rotations about x, y and z [degrees].
struct Placement {
  T x, y, z, rx, ry, rz;
};

/// A node in absolute lattice coordinates.
typedef std::array<plb::plint, 3> Node;

struct Options {
  /// `<domain><dt>`: -1 for tau = 1.
  T dt = -1;
  /// Children of `<porousMedium>`.
  std::string porous;
  /// Without a `<porousMedium>` section.
  bool noPorousMedium = false;
  /// Children added to the platelets' `<MaterialModel>` (the binding settings).
  std::string binding = "<bindingDistance>1</bindingDistance>";
  /// Atomic blocks per axis; 0: Palabos' default distribution.
  int blocks[3] = {0, 0, 0};
  /// `<particleEnvelope>` [lattice spacings]: at least the cell diameter, so that every block sees complete cells.
  int particleEnvelope = 8;
  /// `<parameters><enableSolidifyMechanics>`, and enableSolidifyMechanics() for the platelets.
  bool binding_enabled = true;
  /// Wall nodes of the bottom wall (z = 0) are binding sites.
  bool wallSites = true;
  /// `<verbose><cellsDeletedInfo>`: deleted cells are reported.
  bool reportDeletedCells = false;
  /// Wall shear rate of the flow [1/s] (0: fluid at rest).
  T wallShearRate = 1000;
  std::vector<Placement> platelets, rbcs;
  /// Register the platelet type even without platelets (its .pos file holds 0 cells).
  bool plateletType = false;
  /// Directory for the cell files (with a trailing /; empty: a new one): the
  /// cell type names, which a restart must repeat.
  std::string directory;
  /// Sections added to the configuration, e.g. `<scalars>` and `<reactions>`.
  std::string sections;
};

/// The channel configuration (tests/validation/porous/config_channel.xml) with the options applied.
inline std::string bindingConfig(const Options & options) {
  return hemo_test::testConfig(porous_test::channel_config, [&options](std::string & xml) {
    std::ostringstream dt, envelope;
    dt << "<dt> " << options.dt << " </dt>";
    hemo_test::replaceOnce(xml, "<dt> -1 </dt>", dt.str());
    hemo_test::replaceOnce(xml, "<porousMedium>\n</porousMedium>",
                           options.noPorousMedium ? "" : "<porousMedium>" + options.porous + "</porousMedium>");
    envelope << "<particleEnvelope> " << options.particleEnvelope << " </particleEnvelope>";
    hemo_test::replaceOnce(xml, "<particleEnvelope> 3 </particleEnvelope>", envelope.str());
    hemo_test::replaceOnce(xml, "<parameters>",
                           std::string("<parameters><enableSolidifyMechanics>") +
                               (options.binding_enabled ? "1" : "0") + "</enableSolidifyMechanics>");
    if (options.reportDeletedCells) {
      hemo_test::replaceOnce(xml, "<parameters>",
                             "<verbose><cellsDeletedInfo>1</cellsDeletedInfo></verbose><parameters>");
    }
    if (!options.sections.empty()) { hemo_test::replaceOnce(xml, "</hemocell>", options.sections + "</hemocell>"); }
    if (options.blocks[0] > 0) {
      std::ostringstream blocks;
      blocks << "<domain><mABx>" << options.blocks[0] << "</mABx><mABy>" << options.blocks[1] << "</mABy><mABz>"
             << options.blocks[2] << "</mABz>";
      hemo_test::replaceOnce(xml, "<domain>", blocks.str());
    }
  });
}

/// A new directory for the cell files of one simulation (the same on all ranks).
inline std::string cellDirectory() {
  static int count = 0;
  return hemo_test::outputRoot() + "binding_cells_" + std::to_string(count++) + "/";
}

/// Write `<name>.xml` (the template with @p material added to `<MaterialModel>`) and `<name>.pos` (rank 0; all wait).
inline void writeCellFiles(const std::string & name, const std::string & templateFile, const std::string & material,
                           const std::vector<Placement> & cells) {
  if (plb::global::mpi().isMainProcessor()) {
    std::filesystem::create_directories(std::filesystem::path(name).parent_path());
    std::ifstream in(templateFile);
    std::stringstream content;
    content << in.rdbuf();
    std::string xml = content.str();
    hemo_test::replaceOnce(xml, "<MaterialModel>", "<MaterialModel>" + material);
    std::ofstream(name + ".xml") << xml;
    std::ofstream pos(name + ".pos");
    pos.precision(17);
    pos << cells.size() << "\n";
    for (const Placement & c : cells) {
      pos << c.x << " " << c.y << " " << c.z << " " << c.rx << " " << c.ry << " " << c.rz << "\n";
    }
  }
  plb::global::mpi().barrier();
}

struct BindingChannel {
  Channel channel;
  /// Names of the cell types (paths of their files without extension).
  std::string plt, rbc;
  /// Body force along x [lattice units], set again after every step.
  T force = 0;
};

/// Body force G along x [lattice units] that gives the wall shear rate @p shearRate [1/s] in the channel.
inline T forceForWallShearRate(const Channel & channel, T shearRate) {
  // u(z) = G / (2 nu) (z - 1/2) (H + 1/2 - z) between bounce-back walls half-way
  // to the first fluid nodes, H = nz - 2: wall shear rate G H / (2 nu).
  const T height = T(channel.nz - 2);
  return 2 * hemo::param::nu_lbm * shearRate * hemo::param::dt / height;
}

/// The channel with the steady flow, the cell types (platelets "PLT", red
/// blood cells "RBC", from the templates) and binding; cells not loaded yet.
/// @param components called after the porous medium is created and before binding is enabled
inline BindingChannel setupBinding(hemo::HemoCell & hemocell, const Channel & channel, const Options & options,
                                   const std::function<void(hemo::HemoCell &)> & components = nullptr) {
  BindingChannel setup;
  setup.channel = channel;
  porous_test::setupChannel(hemocell, channel);
  if (components) { components(hemocell); }

  // The steady Poiseuille flow, relaxed for a few steps (also the
  // non-equilibrium populations from which shear rates are computed).
  setup.force = forceForWallShearRate(channel, options.wallShearRate);
  const T nu = hemo::param::nu_lbm, g = setup.force, top = T(channel.nz) - 1.5;
  plb::initializeAtEquilibrium(*hemocell.lattice, plb::Box3D(0, channel.nx - 1, 0, channel.ny - 1, 1, channel.nz - 2),
                               [nu, g, top](plb::plint, plb::plint, plb::plint z, T & rho, plb::Array<T, 3> & u) {
                                 rho = 1;
                                 u = plb::Array<T, 3>(g / (2 * nu) * (z - 0.5) * (top - z), 0., 0.);
                               });
  porous_test::setBodyForce(hemocell, setup.force);
  porous_test::stepFluid(hemocell, 20);

  const std::string directory = options.directory.empty() ? cellDirectory() : options.directory;
  if (!options.platelets.empty() || options.plateletType) {
    setup.plt = directory + "PLT";
    writeCellFiles(setup.plt, plt_template, options.binding, options.platelets);
    hemocell.addCellType<hemo::PltSimpleModel>(setup.plt, hemo::ELLIPSOID_FROM_SPHERE);
    hemocell.setMaterialTimeScaleSeparation(setup.plt, 1);
    hemocell.setInitialMinimumDistanceFromSolid(setup.plt, 0);
  }
  if (!options.rbcs.empty()) {
    setup.rbc = directory + "RBC";
    writeCellFiles(setup.rbc, rbc_template, "", options.rbcs);
    hemocell.addCellType<hemo::RbcHighOrderModel>(setup.rbc, hemo::RBC_FROM_SPHERE);
    hemocell.setMaterialTimeScaleSeparation(setup.rbc, 1);
    hemocell.setInitialMinimumDistanceFromSolid(setup.rbc, 0);
  }
  hemocell.setParticleVelocityUpdateTimeScaleSeparation(1);
  hemocell.setPlaceCellsAcrossPeriodicBoundaries(true);
  if (options.binding_enabled && !setup.plt.empty()) { hemocell.enableSolidifyMechanics(setup.plt); }
  if (options.wallSites) {
    plb::Box3D bottom(0, channel.nx - 1, 0, channel.ny - 1, 0, 0);
    hemocell.cellfields->populateBindingSites(&bottom);
  }
  return setup;
}

/// Steps of iterate(), with the body force set again after each.
inline void step(hemo::HemoCell & hemocell, const BindingChannel & setup, int steps = 1) {
  for (int i = 0; i < steps; i++) {
    hemocell.iterate();
    porous_test::setBodyForce(hemocell, setup.force);
  }
}

/// Particles of a cell type on all blocks (envelope copies included), summed over the ranks.
inline plb::plint particleCount(hemo::HemoCell & hemocell, const std::string & type) {
  const plb::pluint ctype = (*hemocell.cellfields)[type]->ctype;
  plb::plint count = 0;
  for (plb::plint bid : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
    for (const hemo::HemoCellParticle & p : hemocell.cellfields->immersedParticles->getComponent(bid).particles) {
      if (p.sv.celltype == ctype) { count++; }
    }
  }
  plb::global::mpi().reduceAndBcast(count, MPI_SUM);
  return count;
}

/// Vertex positions (by vertex ID) of the complete cells of a type, from all
/// blocks (envelope copies included) and ranks, by cell ID; periodic images
/// have cell IDs of their own. The same on all ranks.
inline std::map<plb::plint, std::vector<hemo::Array<T, 3>>> gatherCells(hemo::HemoCell & hemocell,
                                                                        const std::string & type) {
  static_assert(sizeof(T) == sizeof(double), "MPI_DOUBLE below assumes T == double");
  const hemo::HemoCellField & field = *(*hemocell.cellfields)[type];
  std::vector<double> local;
  for (plb::plint bid : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
    for (const hemo::HemoCellParticle & p : hemocell.cellfields->immersedParticles->getComponent(bid).particles) {
      if (p.sv.celltype != field.ctype) { continue; }
      local.insert(local.end(),
                   {double(p.sv.cellId), double(p.sv.vertexId), p.sv.position[0], p.sv.position[1], p.sv.position[2]});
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
  std::map<plb::plint, std::vector<hemo::Array<T, 3>>> cells;
  std::map<plb::plint, std::vector<bool>> present;
  for (size_t i = 0; i < all.size(); i += 5) {
    const plb::plint id = plb::plint(all[i]);
    const size_t vertex = size_t(all[i + 1]);
    if (!cells.count(id)) {
      cells[id].resize(field.numVertex);
      present[id].assign(field.numVertex, false);
    }
    cells[id][vertex] = {all[i + 2], all[i + 3], all[i + 4]};
    present[id][vertex] = true;
  }
  for (auto it = cells.begin(); it != cells.end();) {
    const std::vector<bool> & p = present[it->first];
    if (std::find(p.begin(), p.end(), false) != p.end()) {
      it = cells.erase(it);
    } else {
      ++it;
    }
  }
  return cells;
}

/// Lattice nodes inside a convex closed mesh: on the inner side of every
/// triangle's plane (independent of the ray casting of bindingMechanics()).
inline std::set<Node> convexInnerNodes(const std::vector<hemo::Array<T, 3>> & vertices,
                                       const std::vector<hemo::Array<plb::plint, 3>> & triangles) {
  hemo::Array<T, 3> low = vertices[0], high = vertices[0], centre = {0., 0., 0.};
  for (const hemo::Array<T, 3> & v : vertices) {
    for (int a = 0; a < 3; a++) {
      low[a] = std::min(low[a], v[a]);
      high[a] = std::max(high[a], v[a]);
    }
    centre += v;
  }
  centre /= T(vertices.size());
  std::vector<hemo::Array<T, 3>> normals; // pointing inwards
  for (const hemo::Array<plb::plint, 3> & t : triangles) {
    const hemo::Array<T, 3> a = vertices[t[1]] - vertices[t[0]], b = vertices[t[2]] - vertices[t[0]];
    hemo::Array<T, 3> n = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    const hemo::Array<T, 3> c = centre - vertices[t[0]];
    if (n[0] * c[0] + n[1] * c[1] + n[2] * c[2] < 0) { n = {-n[0], -n[1], -n[2]}; }
    normals.push_back(n);
  }
  std::set<Node> inside;
  for (plb::plint x = plb::plint(std::ceil(low[0])); x <= plb::plint(std::floor(high[0])); x++) {
    for (plb::plint y = plb::plint(std::ceil(low[1])); y <= plb::plint(std::floor(high[1])); y++) {
      for (plb::plint z = plb::plint(std::ceil(low[2])); z <= plb::plint(std::floor(high[2])); z++) {
        bool in = true;
        for (size_t i = 0; i < triangles.size() && in; i++) {
          const hemo::Array<T, 3> & v = vertices[triangles[i][0]];
          const hemo::Array<T, 3> & n = normals[i];
          in = n[0] * (x - v[0]) + n[1] * (y - v[1]) + n[2] * (z - v[2]) > 0;
        }
        if (in) { inside.insert(Node{x, y, z}); }
      }
    }
  }
  return inside;
}

/// The node folded into the periodic domain (x and y).
inline Node fold(const Channel & channel, Node node) {
  node[0] = ((node[0] % channel.nx) + channel.nx) % channel.nx;
  node[1] = ((node[1] % channel.ny) + channel.ny) % channel.ny;
  return node;
}

/// f(block, local x, y, z) of every bulk node, in global order (x, y, z), on all ranks: exact, every node has one owner.
inline std::vector<double>
gatherNodes(hemo::HemoCell & hemocell, const Channel & channel,
            const std::function<double(plb::plint, plb::plint, plb::plint, plb::plint)> & f) {
  std::vector<double> all(channel.nx * channel.ny * channel.nz, 0.);
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *hemocell.lattice;
  for (plb::plint bid : lattice.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(lattice.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    const plb::Dot3D at = lattice.getComponent(bid).getLocation();
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          all[((x + at.x) * channel.ny + y + at.y) * channel.nz + z + at.z] = f(bid, x, y, z);
        }
      }
    }
  }
  porous_test::allSum(all);
  return all;
}

/// Solid fraction of component @p c of every node (gatherNodes()).
inline std::vector<double> solidFraction(hemo::HemoCell & hemocell, const Channel & channel, int c) {
  hemo::PorousMedium & porous = hemocell.porous();
  return gatherNodes(hemocell, channel, [&porous, c](plb::plint bid, plb::plint x, plb::plint y, plb::plint z) {
    return porous.solidFraction(c).getComponent(bid).get(x, y, z);
  });
}

/// 1 at wall nodes (geometry and clot walls), else 0 (gatherNodes()).
inline std::vector<double> walls(hemo::HemoCell & hemocell, const Channel & channel) {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *hemocell.lattice;
  return gatherNodes(hemocell, channel, [&lattice](plb::plint bid, plb::plint x, plb::plint y, plb::plint z) {
    return lattice.getComponent(bid).get(x, y, z).getDynamics().isBoundary() ? 1. : 0.;
  });
}

/// Index of a node in a field of gatherNodes().
inline size_t at(const Channel & channel, const Node & node) {
  return size_t((node[0] * channel.ny + node[1]) * channel.nz + node[2]);
}

/// The nodes where @p field (gatherNodes()) is not 0.
inline std::set<Node> nonzeroNodes(const Channel & channel, const std::vector<double> & field) {
  std::set<Node> nodes;
  for (plb::plint x = 0; x < channel.nx; x++) {
    for (plb::plint y = 0; y < channel.ny; y++) {
      for (plb::plint z = 0; z < channel.nz; z++) {
        if (field[(x * channel.ny + y) * channel.nz + z] != 0) { nodes.insert(Node{x, y, z}); }
      }
    }
  }
  return nodes;
}

/// The nodes inside the complete cells of a type, folded into the domain (convexInnerNodes(); convex cells only).
inline std::set<Node> innerNodes(hemo::HemoCell & hemocell, const BindingChannel & setup, const std::string & type) {
  const std::vector<hemo::Array<plb::plint, 3>> & triangles = (*hemocell.cellfields)[type]->triangle_list;
  std::set<Node> nodes;
  for (const auto & cell : gatherCells(hemocell, type)) {
    for (const Node & node : convexInnerNodes(cell.second, triangles)) { nodes.insert(fold(setup.channel, node)); }
  }
  return nodes;
}

} // namespace binding_test

#endif
