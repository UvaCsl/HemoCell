// Boxes and channels with reaction rules for the reaction tests
// (tests/integration/test_reactions.cpp, tests/validation/reactions).
#ifndef HEMOCELL_TESTS_REACTION_SETUP_H
#define HEMOCELL_TESTS_REACTION_SETUP_H

#include "scalar_setup.h"

#include <string>
#include <vector>

namespace reaction_test {

using porous_test::Channel;

struct Options {
  /// `<domain><dt>`: -1 for tau = 1.
  T dt = -1;
  /// Children of `<porousMedium>`; without the section if porousSection is false.
  std::string porous;
  bool porousSection = true;
  /// Children of `<scalars>`; without the section if scalarsSection is false.
  std::string scalars;
  bool scalarsSection = true;
  /// Children of `<reactions>` (the section is always there).
  std::string reactions;
  /// Atomic blocks per axis; 0: Palabos' default distribution.
  int blocks[3] = {0, 0, 0};
};

/// The channel configuration (tests/validation/porous/config_channel.xml) with these sections.
inline std::string reactionConfig(const Options & options) {
  porous_test::ChannelOptions channel;
  channel.dt = options.dt;
  channel.porous = options.porous;
  for (int a = 0; a < 3; a++) { channel.blocks[a] = options.blocks[a]; }
  const std::string base = porous_test::channelConfig(channel);
  return hemo_test::testConfig(base, [&options](std::string & xml) {
    if (!options.porousSection) {
      hemo_test::replaceOnce(xml, "<porousMedium>" + options.porous + "</porousMedium>", "");
    }
    std::string sections;
    if (options.scalarsSection) { sections += "<scalars>" + options.scalars + "</scalars>"; }
    sections += "<reactions>" + options.reactions + "</reactions>";
    hemo_test::replaceOnce(xml, "</hemocell>", sections + "</hemocell>");
  });
}

/// A `<rule>` element with the children @p body.
inline std::string rule(const std::string & body) {
  return "<rule>" + body + "</rule>";
}

/// A `<component>` with the linear law whose resistance is @p alpha at solid fraction 1 (tau = 1, dx = 0.5 um).
inline std::string linearComponent(const std::string & name, T alpha, const std::string & extra = "") {
  std::ostringstream xml;
  xml.precision(17);
  // nu dt = dx^2 / 6 at tau = 1, so K = nu dt / alpha.
  xml << "<component><name>" << name << "</name><permeabilityLaw>linear</permeabilityLaw><referencePermeability>"
      << 5e-7 * 5e-7 / 6 / alpha << "</referencePermeability><referenceSolidFraction>1</referenceSolidFraction>"
      << extra << "</component>";
  return xml.str();
}

/// Reaction steps only (fluid and scalars frozen).
inline void stepReactions(hemo::HemoCell & hemocell, int steps) {
  for (int i = 0; i < steps; i++) { hemocell.reactions().step(); }
}

/// A field of the domain lattice's blocks at every node in global order (x, y, z), on all ranks: exact.
template <typename V>
std::vector<double> gather(plb::MultiScalarField3D<V> & field, const Channel & channel) {
  std::vector<double> all(channel.nx * channel.ny * channel.nz, 0.);
  for (plb::plint bid : field.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(field.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    const plb::ScalarField3D<V> & block = field.getComponent(bid);
    const plb::Dot3D at = block.getLocation();
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          all[((x + at.x) * channel.ny + y + at.y) * channel.nz + z + at.z] = double(block.get(x, y, z));
        }
      }
    }
  }
  porous_test::allSum(all);
  return all;
}

using scalar_test::index;

} // namespace reaction_test

#endif
