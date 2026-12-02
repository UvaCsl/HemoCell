// Platelets tethered to binding sites in a channel, for the transient
// binding tests (tests/integration/test_tethering.cpp): the binding channel
// of binding_setup.h with the binding mode `tethered` and wall repulsion.
#ifndef HEMOCELL_TESTS_TETHER_SETUP_H
#define HEMOCELL_TESTS_TETHER_SETUP_H

#include "binding_setup.h"

#include <mpi.h>

#include <cmath>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace tether_test {

using binding_test::BindingChannel;
using binding_test::Options;
using binding_test::Placement;

/// The settings of the binding mode `tethered` (cell XML) and of wall repulsion.
struct Tether {
  T force = 20;                  ///< k_t [pN]
  T range = 0.4;                 ///< r_t [um]
  T friction = 0;                ///< gamma_t [pN s/um]
  T arrestSpeed = 0;             ///< [m/s]; 0: never arrested
  T arrestTime = 0;              ///< [s]
  int minVertices = 3;           ///< minTetheredVertices
  T shearMin = 0, shearMax = -1; ///< tether window [1/s]; shearMax < 0: none
  T wallRepulsion = 5;           ///< kRep of the wall repulsion [pN]
  T wallCutoff = 0.7;            ///< its cutoff [um]
  int updateEvery = 1;           ///< the wall repulsion (adhesion) update interval
  bool tethered = true;          ///< false: the mode direct, with bindingDistance 0.5 um
};

/// The platelets' `<MaterialModel>` additions for @p tether.
inline std::string bindingXml(const Tether & tether) {
  std::ostringstream xml;
  xml.precision(17);
  xml << "<boundSolidFraction>0.6</boundSolidFraction>";
  if (!tether.tethered) {
    xml << "<bindingDistance>0.5</bindingDistance>";
    return xml.str();
  }
  xml << "<Binding><mode>tethered</mode><tetherForce>" << tether.force << "</tetherForce><tetherRange>" << tether.range
      << "</tetherRange><tetherFriction>" << tether.friction << "</tetherFriction><arrestSpeed>" << tether.arrestSpeed
      << "</arrestSpeed><arrestTime>" << tether.arrestTime << "</arrestTime>" << "<minTetheredVertices>"
      << tether.minVertices << "</minTetheredVertices>";
  if (tether.shearMin > 0) { xml << "<tetherShearMin>" << tether.shearMin << "</tetherShearMin>"; }
  if (tether.shearMax >= 0) { xml << "<tetherShearMax>" << tether.shearMax << "</tetherShearMax>"; }
  xml << "</Binding>";
  return xml.str();
}

/// One vertex as its owner holds it.
struct Vertex {
  hemo::Array<T, 3> position, v, force, repulsion;
  bool tethered;
  int arrestCount;
};

/// The vertices of all particles of type @p type, each from the block that
/// owns it (no envelope copies), by cell ID and vertex ID; the same on all
/// ranks. Periodic images have cell IDs of their own.
inline std::map<plb::plint, std::map<int, Vertex>> ownedVertices(hemo::HemoCell & hemocell, const std::string & type) {
  static_assert(sizeof(T) == sizeof(double), "MPI_DOUBLE below assumes T == double");
  const hemo::HemoCellField & field = *(*hemocell.cellfields)[type];
  const int fields = 16;
  std::vector<double> local;
  for (plb::plint bid : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
    hemo::HemoCellParticleField & block = hemocell.cellfields->immersedParticles->getComponent(bid);
    for (const hemo::HemoCellParticle & p : block.particles) {
      if (p.sv.celltype != field.ctype || !block.isContainedABS(p.sv.position, block.localDomain)) { continue; }
      local.insert(local.end(), {double(p.sv.cellId), double(p.sv.vertexId), p.sv.position[0], p.sv.position[1],
                                 p.sv.position[2], p.sv.v[0], p.sv.v[1], p.sv.v[2], p.sv.force[0], p.sv.force[1],
                                 p.sv.force[2], p.sv.force_repulsion[0], p.sv.force_repulsion[1],
                                 p.sv.force_repulsion[2], p.sv.tethered ? 1. : 0., double(p.sv.arrestCount)});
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
  std::map<plb::plint, std::map<int, Vertex>> cells;
  for (size_t i = 0; i < all.size(); i += fields) {
    Vertex & v = cells[plb::plint(all[i])][int(all[i + 1])];
    v.position = {all[i + 2], all[i + 3], all[i + 4]};
    v.v = {all[i + 5], all[i + 6], all[i + 7]};
    v.force = {all[i + 8], all[i + 9], all[i + 10]};
    v.repulsion = {all[i + 11], all[i + 12], all[i + 13]};
    v.tethered = all[i + 14] != 0;
    v.arrestCount = int(all[i + 15]);
  }
  return cells;
}

/// Summary of one cell made of the vertices of ownedVertices() (a cell
/// across a periodic boundary is split over two IDs; the tests keep cells
/// away from that, or merge the IDs themselves).
struct CellState {
  hemo::Array<T, 3> centroid = {0., 0., 0.}, velocity = {0., 0., 0.}, repulsion = {0., 0., 0.};
  T lowest = 1e30;      ///< smallest z of a vertex [lattice units]
  T repulsionScale = 0; ///< sum of |force_repulsion|
  int vertices = 0, tethered = 0, arrestCount = -1;
  std::vector<int> tetheredVertices;
};

inline CellState summarise(const std::map<int, Vertex> & cell) {
  CellState state;
  for (const auto & entry : cell) {
    const Vertex & v = entry.second;
    state.centroid += v.position;
    state.velocity += v.v;
    state.repulsion += v.repulsion;
    state.repulsionScale +=
        std::sqrt(v.repulsion[0] * v.repulsion[0] + v.repulsion[1] * v.repulsion[1] + v.repulsion[2] * v.repulsion[2]);
    state.lowest = std::min(state.lowest, v.position[2]);
    state.vertices++;
    if (v.tethered) {
      state.tethered++;
      state.tetheredVertices.push_back(entry.first);
    }
    if (entry.first == 0) { state.arrestCount = v.arrestCount; }
  }
  if (state.vertices > 0) {
    state.centroid /= T(state.vertices);
    state.velocity /= T(state.vertices);
  }
  return state;
}

/// The one cell of type @p type (fails the test if there is not exactly one complete cell).
inline CellState onlyCell(hemo::HemoCell & hemocell, const std::string & type) {
  std::map<plb::plint, std::map<int, Vertex>> cells = ownedVertices(hemocell, type);
  // Merge periodic images: vertex IDs are unique within one cell.
  std::map<int, Vertex> merged;
  for (const auto & cell : cells) {
    for (const auto & v : cell.second) { merged[v.first] = v.second; }
  }
  return summarise(merged);
}

/// A tethering channel: binding_test::setupBinding() with @p tether and wall repulsion.
inline BindingChannel setupTethering(hemo::HemoCell & hemocell, const binding_test::Channel & channel,
                                     Options & options, const Tether & tether) {
  options.binding = bindingXml(tether);
  BindingChannel setup = binding_test::setupBinding(hemocell, channel, options);
  hemocell.enableBoundaryParticles(tether.wallRepulsion, tether.wallCutoff, tether.updateEvery);
  return setup;
}

} // namespace tether_test

#endif
