// Boxes and channels with passive scalars for the scalar tests
// (tests/integration/test_scalars.cpp, tests/validation/scalars).
#ifndef HEMOCELL_TESTS_SCALAR_SETUP_H
#define HEMOCELL_TESTS_SCALAR_SETUP_H

#include "porous_setup.h"

#include <cmath>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

namespace scalar_test {

using porous_test::Channel;

struct Options {
  /// `<domain><dt>`: -1 for tau = 1.
  T dt = -1;
  /// Children of `<scalars>`.
  std::string scalars;
  /// Children of `<porousMedium>` (the section is always there).
  std::string porous;
  /// Atomic blocks per axis; 0: Palabos' default distribution.
  int blocks[3] = {0, 0, 0};
};

/// The channel configuration (tests/validation/porous/config_channel.xml) with `<scalars>`.
inline std::string scalarConfig(const Options & options) {
  porous_test::ChannelOptions channel;
  channel.dt = options.dt;
  channel.porous = options.porous;
  for (int a = 0; a < 3; a++) { channel.blocks[a] = options.blocks[a]; }
  const std::string base = porous_test::channelConfig(channel);
  return hemo_test::testConfig(base, [&options](std::string & xml) {
    hemo_test::replaceOnce(xml, "</hemocell>", "<scalars>" + options.scalars + "</scalars></hemocell>");
  });
}

/// A `<species>` element: name, D [m^2/s], and the children @p extra (e.g. `<boundary>`).
inline std::string species(const std::string & name, T diffusivity, const std::string & extra = "") {
  std::ostringstream xml;
  xml.precision(17);
  xml << "<species><name>" << name << "</name><diffusivity>" << diffusivity << "</diffusivity>" << extra
      << "</species>";
  return xml.str();
}

/// D [m^2/s] whose diffusion number D dt / dx^2 per fluid step is @p d (needs the lattice parameters).
inline T diffusivityFor(T d) {
  return d * hemo::param::dx * hemo::param::dx / hemo::param::dt;
}

/// The same at tau = 1 before the lattice parameters exist: nu dt = dx^2 / 6.
inline T diffusivityAtTauOne(T d, T nu = 1.1e-6) {
  return d * 6 * nu;
}

/**
 * @brief The lattice in equilibrium with the velocity @p u(x, y, z) [lattice
 * units] and density 1 on the non-wall nodes of @p domain (absolute). The
 * scalars then see exactly this velocity as long as the fluid is not stepped
 * (call ScalarTransport::step() directly).
 */
inline void prescribeVelocity(hemo::HemoCell & hemocell, const plb::Box3D & domain,
                              const std::function<plb::Array<T, 3>(plb::plint, plb::plint, plb::plint)> & u) {
  porous_test::forEachBulkNode(hemocell,
                               [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint x, plb::plint y, plb::plint z) {
                                 if (cell.getDynamics().isBoundary() || x < domain.x0 || x > domain.x1 ||
                                     y < domain.y0 || y > domain.y1 || z < domain.z0 || z > domain.z1) {
                                   return;
                                 }
                                 const plb::Array<T, 3> v = u(x, y, z);
                                 const T uSqr = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
                                 const T rhoBar = DESCRIPTOR<T>::rhoBar(T(1));
                                 const plb::Array<T, 3> j(v[0], v[1], v[2]);
                                 for (plb::plint i = 0; i < DESCRIPTOR<T>::q; i++) {
                                   cell[i] = cell.getDynamics().computeEquilibrium(i, rhoBar, j, uSqr);
                                 }
                               });
  // The envelopes of the lattice (the solver reads the bulk only, but keep them consistent).
  hemocell.lattice->duplicateOverlaps(plb::modif::staticVariables);
}

/// Steps of the scalars only (the fluid is frozen).
inline void stepScalars(hemo::HemoCell & hemocell, int steps) {
  for (int i = 0; i < steps; i++) { hemocell.scalars().step(); }
}

/// The concentration of species @p s at every node in global order (x, y, z), on all ranks: exact.
inline std::vector<double> gatherConcentration(hemo::HemoCell & hemocell, const Channel & channel, int s) {
  std::vector<double> all(channel.nx * channel.ny * channel.nz, 0.);
  plb::MultiScalarField3D<T> & c = hemocell.scalars().concentration(s);
  for (plb::plint bid : c.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(c.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    const plb::ScalarField3D<T> & block = c.getComponent(bid);
    const plb::Dot3D at = block.getLocation();
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          all[((x + at.x) * channel.ny + y + at.y) * channel.nz + z + at.z] = block.get(x, y, z);
        }
      }
    }
  }
  porous_test::allSum(all);
  return all;
}

inline size_t index(const Channel & channel, plb::plint x, plb::plint y, plb::plint z) {
  return size_t((x * channel.ny + y) * channel.nz + z);
}

} // namespace scalar_test

#endif
