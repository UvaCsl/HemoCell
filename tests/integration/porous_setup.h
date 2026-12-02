// Fluid-only boxes and channels with a porous medium, for the porous-medium
// tests (tests/integration/test_porous_medium.cpp, tests/validation/porous).
#ifndef HEMOCELL_TESTS_POROUS_SETUP_H
#define HEMOCELL_TESTS_POROUS_SETUP_H

#include <hemocell.h>
#include "test_support.h"
#include "palabos3D.h"
#include "palabos3D.hh"

#include <mpi.h>

#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace porous_test {

constexpr const char * channel_config = "tests/validation/porous/config_channel.xml";

struct ChannelOptions {
  /// `<domain><dt>`: -1 for tau = 1, 1e-7 for the tau of the production parameters (1.82).
  T dt = -1;
  /// Children of `<porousMedium>` (settings and `<component>` elements).
  std::string porous;
  /// Atomic blocks per axis (`<mABx>` ...); 0: Palabos' default distribution.
  int blocks[3] = {0, 0, 0};
};

/// A copy of channel_config with the options applied (output in the tests' directory).
inline std::string channelConfig(const ChannelOptions & options) {
  return hemo_test::testConfig(channel_config, [&options](std::string & xml) {
    std::ostringstream dt;
    dt << "<dt> " << options.dt << " </dt>";
    hemo_test::replaceOnce(xml, "<dt> -1 </dt>", dt.str());
    hemo_test::replaceOnce(xml, "<porousMedium>\n</porousMedium>",
                           "<porousMedium>" + options.porous + "</porousMedium>");
    if (options.blocks[0] > 0) {
      std::ostringstream blocks;
      blocks << "<domain><mABx>" << options.blocks[0] << "</mABx><mABy>" << options.blocks[1] << "</mABy><mABz>"
             << options.blocks[2] << "</mABz>";
      hemo_test::replaceOnce(xml, "<domain>", blocks.str());
    }
  });
}

struct Channel {
  plb::plint nx, ny, nz;
  /// Bounce-back planes at z = 0 and z = nz - 1 (walls half-way to the next
  /// nodes); else periodic in z as in x and y.
  bool walls;
};

/// Lattice (Guo-Darcy dynamics, from the configuration), walls, fluid at
/// rest, cell field and porous medium; no cell types.
inline void setupChannel(hemo::HemoCell & hemocell, const Channel & channel) {
  hemo::param::lbm_base_parameters(*hemocell.cfg);
  hemocell.initializeLattice(plb::defaultMultiBlockPolicy3D().getMultiBlockManagement(
      channel.nx, channel.ny, channel.nz, (*hemocell.cfg)["domain"]["fluidEnvelope"].read<int>()));
  hemocell.lattice->toggleInternalStatistics(false);
  if (channel.walls) {
    plb::defineDynamics(*hemocell.lattice, plb::Box3D(0, channel.nx - 1, 0, channel.ny - 1, 0, 0),
                        new plb::BounceBack<T, DESCRIPTOR>(1.));
    plb::defineDynamics(*hemocell.lattice,
                        plb::Box3D(0, channel.nx - 1, 0, channel.ny - 1, channel.nz - 1, channel.nz - 1),
                        new plb::BounceBack<T, DESCRIPTOR>(1.));
  }
  hemocell.latticeEquilibrium(1., {0., 0., 0.});
  hemocell.lattice->initialize();
  hemocell.initializeCellfield();
  hemocell.setSystemPeriodicity(0, true);
  hemocell.setSystemPeriodicity(1, true);
  hemocell.setSystemPeriodicity(2, !channel.walls);
}

/// nu dt [m^2] of the current parameters: alpha = nuDt() / K.
inline T nuDt() {
  return hemo::param::nu_p * hemo::param::dt;
}

/// A component whose solid fraction 1 gives the resistance @p alpha (linear law).
inline int addResistanceComponent(hemo::HemoCell & hemocell, const std::string & name, T alpha) {
  return hemocell.porous().addComponent(name, new hemo::LinearPermeability(nuDt() / alpha, 1.));
}

inline void setBodyForce(hemo::HemoCell & hemocell, T g) {
  plb::setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(),
                         DESCRIPTOR<T>::ExternalField::forceBeginsAt, plb::Array<T, 3>(g, 0., 0.));
}

/// Fluid steps without the particle part of iterate() (the force is kept).
inline void stepFluid(hemo::HemoCell & hemocell, int steps) {
  for (int i = 0; i < steps; i++) { hemocell.lattice->collideAndStream(); }
}

/// Visit the bulk nodes of every local block: f(cell, x, y, z) with absolute coordinates.
template <class F>
void forEachBulkNode(hemo::HemoCell & hemocell, F f) {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *hemocell.lattice;
  for (plb::plint bid : lattice.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(lattice.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    const plb::Dot3D at = block.getLocation();
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) { f(block.get(x, y, z), x + at.x, y + at.y, z + at.z); }
      }
    }
  }
}

/// Sum over all ranks, element by element.
inline void allSum(std::vector<double> & values) {
  if (!values.empty()) {
    MPI_Allreduce(MPI_IN_PLACE, values.data(), int(values.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  }
}

/// Mean velocity u_x per z plane (all ranks).
inline std::vector<double> velocityProfile(hemo::HemoCell & hemocell, const Channel & channel) {
  std::vector<double> sum(channel.nz, 0.);
  forEachBulkNode(hemocell, [&sum](plb::Cell<T, DESCRIPTOR> & cell, plb::plint, plb::plint, plb::plint z) {
    plb::Array<T, 3> u;
    cell.computeVelocity(u);
    sum[z] += u[0];
  });
  allSum(sum);
  for (double & s : sum) { s /= double(channel.nx * channel.ny); }
  return sum;
}

/// Populations and external scalars of every node in global order (x, y, z), on all ranks: exact, every node has one owner.
inline std::vector<double> gatherLattice(hemo::HemoCell & hemocell, const Channel & channel) {
  const size_t values = DESCRIPTOR<T>::q + DESCRIPTOR<T>::ExternalField::numScalars;
  std::vector<double> all(channel.nx * channel.ny * channel.nz * values, 0.);
  forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint x, plb::plint y, plb::plint z) {
    const size_t at = ((x * channel.ny + y) * channel.nz + z) * values;
    for (plb::plint i = 0; i < DESCRIPTOR<T>::q; i++) { all[at + i] = cell[i]; }
    const T * external = cell.getExternal(0);
    for (int s = 0; s < DESCRIPTOR<T>::ExternalField::numScalars; s++) { all[at + DESCRIPTOR<T>::q + s] = external[s]; }
  });
  allSum(all);
  return all;
}

/// Largest |rho - 1| of the non-wall nodes (all ranks).
inline double largestDensityDeviation(hemo::HemoCell & hemocell) {
  double largest = 0;
  forEachBulkNode(hemocell, [&largest](plb::Cell<T, DESCRIPTOR> & cell, plb::plint, plb::plint, plb::plint) {
    if (!cell.getDynamics().isBoundary()) {
      largest = std::max(largest, std::fabs(double(cell.computeDensity()) - 1.));
    }
  });
  MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return largest;
}

} // namespace porous_test

#endif
