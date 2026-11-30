#include "gtest/gtest.h"
#include "reaction_setup.h"
#include "error.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

// The reaction step (helper/reactionRules.h): configuration, the explicit
// Euler steps, gates, clamps, held concentrations, deposition that makes clot
// walls in a channel flow, decompositions and restarts (plan, section 6: R1,
// R2, R4, R5, R6). Run on 1 and 2 ranks (unit, unit_mpi). R3 and the flow
// part of R4 are in tests/validation/reactions.

using namespace reaction_test;
using scalar_test::species;

namespace {

char * args[] = {(char *)"test", NULL};

/// dt [s] of the channel configuration at tau = 1: dx^2 / (6 nu).
const T dtTauOne = 5e-7 * 5e-7 / (6 * 1.1e-6);

std::string number(double value) {
  std::ostringstream text;
  text.precision(17);
  text << value;
  return text.str();
}

/// The fatal error of setting up an 8^3 box with these sections and one reaction step, "" if none.
std::string setupError(const Options & options) {
  hemo::FatalErrorsThrow guard;
  try {
    hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
    hemocell.reactions().step();
  } catch (const hemo::FatalError & e) { return e.what(); }
  return "";
}

Options withFibrinAndThrombin(const std::string & reactions) {
  Options options;
  options.porous = linearComponent("fibrin", 1);
  options.scalars = species("thrombin", 1e-11);
  options.reactions = reactions;
  return options;
}

/// Grows a component at 1/s where the step gate of a species is open: a record of where the gate was ever open.
class Witness : public hemo::ReactionRule {
public:
  Witness(int species, T threshold, int component_)
      : gate(hemo::ReactionGate::stepAt(species, threshold)), component(component_) {}
  void evaluate(const hemo::ReactionState & in, hemo::ReactionRates & out) const override {
    if (gate(in.c) > 0) { out.dphidt[component] += 1; }
  }
  std::string name() const override { return "witness"; }
  int largestSpecies() const override { return gate.species(); }
  int largestComponent() const override { return component; }

private:
  hemo::ReactionGate gate;
  int component;
};

struct ShearRecord {
  double largestInClotWalls = 0, largestInFluid = 0;
  long clotWallVisits = 0;
};

/// Records the shear rates the rules see (no rates).
class ShearProbe : public hemo::ReactionRule {
public:
  explicit ShearProbe(ShearRecord * record_) : record(record_) {}
  void evaluate(const hemo::ReactionState & in, hemo::ReactionRates &) const override {
    if (in.clotWall) {
      record->clotWallVisits++;
      record->largestInClotWalls = std::max(record->largestInClotWalls, double(in.shearRate));
    } else {
      record->largestInFluid = std::max(record->largestInFluid, double(in.shearRate));
    }
  }
  std::string name() const override { return "shearProbe"; }
  bool needsShearRate() const override { return true; }

private:
  ShearRecord * record;
};

/// Removes a component faster than it exists.
class Dissolution : public hemo::ReactionRule {
public:
  explicit Dissolution(int component_) : component(component_) {}
  void evaluate(const hemo::ReactionState & in, hemo::ReactionRates & out) const override {
    out.dphidt[component] -= 10 / in.dt;
  }
  std::string name() const override { return "dissolution"; }
  int largestComponent() const override { return component; }

private:
  int component;
};

// ---------------------------------------------------------------- the channel of R4 and R6

/// Channel 24 x 4 x 12 with walls at z = 0 and 11, flow along x; thrombin
/// held at 2 in a patch on the bottom wall upstream (x 2 to 4, z 1 and 2),
/// transported and decaying; fibrin deposited where thrombin reaches 1,
/// resistance 2000 phi (clot walls from phi 0.5, alpha_wall 1e3).
const Channel thrombusChannel = {24, 4, 12, true};
const plb::Box3D thrombinSource(2, 4, 0, 3, 1, 2);
const T peakVelocity = 0.01;
const T fibrinRate = 0.01 / dtTauOne; // k dtr = 0.01
const T fibrinMax = 0.8;

T channelForce() {
  const T nu = 1. / 6, h = (thrombusChannel.nz - 2) / 2.;
  return peakVelocity * 2 * nu / (h * h);
}

Options thrombusOptions(int blocksAlongX) {
  Options options;
  options.porous = linearComponent("fibrin", 2000) + linearComponent("witness", 1e-12);
  options.scalars = species("thrombin", scalar_test::diffusivityAtTauOne(0.02));
  options.reactions =
      "<stepEvery>1</stepEvery>" +
      rule("<type>deposition</type><component>fibrin</component><rate>" + number(fibrinRate) + "</rate><phiMax>" +
           number(fibrinMax) + "</phiMax><gate>step</gate><species>thrombin</species><threshold>1</threshold>") +
      rule("<type>decay</type><species>thrombin</species><rate>" + number(0.002 / dtTauOne) + "</rate>");
  if (blocksAlongX > 0) {
    options.blocks[0] = blocksAlongX;
    options.blocks[1] = 1;
    options.blocks[2] = 1;
  }
  return options;
}

/// The case's part of the set-up (also at a restart): lattice, source, the test's rules, body force.
void setupThrombusChannel(hemo::HemoCell & hemocell, ShearRecord * record) {
  porous_test::setupChannel(hemocell, thrombusChannel);
  hemo::ScalarTransport & scalars = hemocell.scalars();
  hemocell.scalars().addFixedRegion(scalars.species("thrombin"), thrombinSource, 2.);
  hemocell.reactions().addRule(new Witness(scalars.species("thrombin"), 1., hemocell.porous().component("witness")));
  if (record) { hemocell.reactions().addRule(new ShearProbe(record)); }
  porous_test::setBodyForce(hemocell, channelForce());
}

void iterate(hemo::HemoCell & hemocell, int steps) {
  for (int i = 0; i < steps; i++) {
    hemocell.iterate();
    porous_test::setBodyForce(hemocell, channelForce());
  }
}

struct ThrombusFields {
  std::vector<double> fibrin, witness, thrombin, clot, lattice, mask;
};

ThrombusFields gatherThrombus(hemo::HemoCell & hemocell) {
  hemo::PorousMedium & porous = hemocell.porous();
  ThrombusFields f;
  f.fibrin = gather(porous.solidFraction(porous.component("fibrin")), thrombusChannel);
  f.witness = gather(porous.solidFraction(porous.component("witness")), thrombusChannel);
  f.thrombin = gather(hemocell.scalars().concentration(0), thrombusChannel);
  f.clot = gather(porous.clotWall(), thrombusChannel);
  f.mask = gather(hemocell.scalars().nodeMask(), thrombusChannel);
  f.lattice = porous_test::gatherLattice(hemocell, thrombusChannel);
  return f;
}

bool inside(const plb::Box3D & box, plb::plint x, plb::plint y, plb::plint z) {
  return x >= box.x0 && x <= box.x1 && y >= box.y0 && y <= box.y1 && z >= box.z0 && z <= box.z1;
}

} // namespace

// ---------------------------------------------------------------- configuration

TEST(Reactions, CreatedFromTheConfiguration) {
  Options options;
  options.porous = linearComponent("fibrin", 1) + linearComponent("platelet", 1);
  options.scalars =
      "<stepEvery>2</stepEvery>" + species("thrombin", 1e-11) + species("adp", 1e-10) + species("prothrombin", 1e-11);
  options.reactions =
      "<stepEvery>4</stepEvery><maximumSolidFraction>0.9</maximumSolidFraction>" +
      rule("<type>deposition</type><component>fibrin</component><rate>50</rate><phiMax>0.2</phiMax>"
           "<gate>hill</gate><species>thrombin</species><halfSaturation>1e-6</halfSaturation>"
           "<hillExponent>2</hillExponent><shearMax>1000</shearMax><consumption>1e-3</consumption>") +
      rule("<type>release</type><species>adp</species><component>platelet</component><rate>1e-3</rate>"
           "<shearMin>10</shearMin>") +
      rule("<type>decay</type><species>adp</species><rate>0.5</rate>") +
      rule("<type>conversion</type><from>prothrombin</from><to>thrombin</to><rate>2</rate><yield>0.5</yield>"
           "<gate>step</gate><species>adp</species><threshold>1e-7</threshold>");
  hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
  hemo::ReactionSystem & reactions = hemocell.reactions();
  EXPECT_EQ(reactions.stepEvery(), 4);
  EXPECT_EQ(reactions.maximumSolidFraction(), 0.9);
  ASSERT_EQ(reactions.numberOfRules(), 4);
  EXPECT_EQ(reactions.rule(0).name(), "deposition");
  EXPECT_EQ(reactions.rule(1).name(), "release");
  EXPECT_EQ(reactions.rule(2).name(), "decay");
  EXPECT_EQ(reactions.rule(3).name(), "conversion");
  EXPECT_TRUE(reactions.rule(0).needsShearRate());
  EXPECT_TRUE(reactions.rule(1).needsShearRate());
  EXPECT_FALSE(reactions.rule(3).needsShearRate());
  EXPECT_EQ(reactions.rule(0).maximumRate(), 50);
  EXPECT_EQ(reactions.rule(3).largestSpecies(), 2);
  EXPECT_NE(reactions.rule(0).description(reactions).find("hill(thrombin"), std::string::npos)
      << reactions.rule(0).description(reactions);
  EXPECT_EQ(reactions.numberOfSpecies(), 3);
  EXPECT_EQ(reactions.numberOfComponents(), 2);
}

TEST(Reactions, DefaultIntervalIsTheScalarsOne) {
  {
    Options options = withFibrinAndThrombin("");
    options.scalars = "<stepEvery>3</stepEvery>" + options.scalars;
    hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
    EXPECT_EQ(hemocell.reactions().stepEvery(), 0); // until resolved
    hemocell.iterate();
    EXPECT_EQ(hemocell.reactions().stepEvery(), 3);
    EXPECT_EQ(hemocell.reactions().maximumSolidFraction(), 1);
    EXPECT_EQ(hemocell.reactions().numberOfRules(), 0);
  }
  {
    Options options = withFibrinAndThrombin("");
    options.scalarsSection = false;
    hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
    hemocell.reactions().checkTimeStep();
    EXPECT_EQ(hemocell.reactions().stepEvery(), 1);
    EXPECT_EQ(hemocell.reactions().numberOfSpecies(), 0);
  }
}

TEST(Reactions, InvalidSettingsAreFatal) {
  struct Case {
    std::string reactions;
    const char * message;
  };
  const std::string deposition = "<type>deposition</type><component>fibrin</component><rate>1</rate>";
  const Case cases[] = {
      {"<stepsEvery>2</stepsEvery>", "unknown element <stepsEvery>"},
      {"<stepEvery>0</stepEvery>", "stepEvery must be at least 1"},
      {"<maximumSolidFraction>1.5</maximumSolidFraction>", "maximumSolidFraction must be in (0, 1]"},
      {rule("<type>growth</type>"), "unknown rule \"growth\""},
      {rule("<type>deposition</type><component>collagen</component><rate>1</rate>"), "no component \"collagen\""},
      {rule("<type>deposition</type><component>fibrin</component><rate>0</rate>"), "rate must be positive"},
      {rule(deposition + "<phiMax>0</phiMax>"), "phiMax must be in (0, 1]"},
      {rule(deposition + "<gate>sigmoid</gate>"), "unknown gate \"sigmoid\""},
      {rule(deposition + "<gate>step</gate><species>thrombin</species>"), "threshold"},
      {rule(deposition + "<gate>step</gate><species>thrombin</species><threshold>1</threshold>"
                         "<halfSaturation>1</halfSaturation>"),
       "unknown element <halfSaturation>"},
      {rule(deposition + "<species>thrombin</species>"), "unknown element <species>"},
      {rule(deposition + "<consumption>1</consumption>"), "species"},
      {rule(deposition + "<shearMin>10</shearMin><shearMax>5</shearMax>"), "must be at least"},
      {rule("<type>release</type><species>adp</species><component>fibrin</component><rate>1</rate>"),
       "no species \"adp\""},
      {rule("<type>conversion</type><from>thrombin</from><to>thrombin</to><rate>1</rate>"), "into itself"},
      {rule("<type>decay</type><species>thrombin</species><rate>1</rate><yield>1</yield>"), "unknown element <yield>"},
      // k dtr > 1, at the rule (interval given) and at the first step (default interval).
      {"<stepEvery>1</stepEvery>" + rule("<type>decay</type><species>thrombin</species><rate>1e9</rate>"),
       "overshoots"},
      {rule("<type>decay</type><species>thrombin</species><rate>1e9</rate>"), "overshoots"},
  };
  for (const Case & c : cases) {
    SCOPED_TRACE(c.reactions);
    const std::string error = setupError(withFibrinAndThrombin(c.reactions));
    EXPECT_NE(error.find(c.message), std::string::npos) << error;
  }
  // Rules on species need scalars, rules on components a porous medium, and the reactions one of them.
  Options noScalars = withFibrinAndThrombin(rule("<type>decay</type><species>thrombin</species><rate>1</rate>"));
  noScalars.scalarsSection = false;
  EXPECT_NE(setupError(noScalars).find("need a <scalars> section"), std::string::npos) << setupError(noScalars);
  Options noPorous = withFibrinAndThrombin(rule(deposition));
  noPorous.porousSection = false;
  EXPECT_NE(setupError(noPorous).find("need a <porousMedium> section"), std::string::npos);
  Options neither = withFibrinAndThrombin("");
  neither.scalarsSection = false;
  neither.porousSection = false;
  EXPECT_NE(setupError(neither).find("needs a <scalars> or a <porousMedium>"), std::string::npos);
}

TEST(Reactions, AccessorWithoutTheSectionIsFatal) {
  scalar_test::Options options;
  options.scalars = species("a", 1e-10);
  hemo::HemoCell hemocell(scalar_test::scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
  EXPECT_EQ(hemocell.cellfields->reactions, nullptr);
  hemo::FatalErrorsThrow guard;
  try {
    hemocell.reactions();
    ADD_FAILURE() << "no fatal error";
  } catch (const hemo::FatalError & e) {
    EXPECT_NE(std::string(e.what()).find("There are no reactions"), std::string::npos) << e.what();
  }
}

// ---------------------------------------------------------------- R1, R2, R5

// R1: uniform fields, no flow, deposition without a gate (and with a
// consumption): phi_n = phiMax (1 - (1 - k dtr)^n) to 1e-12, c_n = c_0 - y phi_n;
// the Euler error against phiMax (1 - exp(-k t)) is n (k dtr)^2 / 2 exp(-k t)
// to first order. The resistance and the binding nodes follow.
TEST(Reactions, UniformDepositionFollowsTheEulerSteps) {
  const T kDtr = 0.01, phiMax = 0.8, consumption = 0.5;
  const T k = kDtr / (2 * dtTauOne); // two fluid steps per reaction step
  Options options;
  options.porous = "<bindingSolidFraction>0.3</bindingSolidFraction>" +
                   linearComponent("fibrin", 2, "<bindsPlatelets>1</bindsPlatelets>");
  options.scalars = species("thrombin", 1e-11, "<initial>1</initial>");
  options.reactions = "<stepEvery>2</stepEvery>" +
                      rule("<type>deposition</type><component>fibrin</component><rate>" + number(k) +
                           "</rate><phiMax>0.8</phiMax><species>thrombin</species><consumption>0.5</consumption>");
  const Channel box = {8, 8, 8, false};
  hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, box);
  ASSERT_NEAR(hemo::param::dt, dtTauOne, 1e-15 * dtTauOne);
  hemo::PorousMedium & porous = hemocell.porous();
  const int steps = 150;
  T expected = 0;
  for (int n = 1; n <= steps; n++) {
    stepReactions(hemocell, 1);
    expected = phiMax * (1 - std::pow(1 - kDtr, n));
    if (n == 10) {
      // phi = 0.077: not yet a binding node (0.3).
      const std::vector<double> binding = gather(porous.bindingNodes(), box);
      EXPECT_EQ(*std::max_element(binding.begin(), binding.end()), 0);
    }
  }
  const std::vector<double> phi = gather(porous.solidFraction(0), box);
  const std::vector<double> c = gather(hemocell.scalars().concentration(0), box);
  for (size_t i = 0; i < phi.size(); i++) {
    ASSERT_NEAR(phi[i], expected, 1e-12 * expected) << i;
    ASSERT_NEAR(c[i], 1 - consumption * expected, 1e-12) << i;
  }
  // Euler against the exact solution: ahead of it ((1 - a)^n < exp(-n a)) by
  // the first-order error n (k dtr)^2 / 2 phiMax exp(-k t).
  const double t = steps * 2 * dtTauOne, exact = phiMax * (1 - std::exp(-k * t));
  const double firstOrder = phiMax * std::exp(-k * t) * steps * kDtr * kDtr / 2;
  EXPECT_GT(phi[0] - exact, 0.9 * firstOrder);
  EXPECT_LT(phi[0] - exact, 1.1 * firstOrder);
  // The lattice has the resistance of the new solid fraction; every node binds platelets.
  porous_test::forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint, plb::plint, plb::plint) {
    EXPECT_NEAR(*cell.getExternal(DESCRIPTOR<T>::ExternalField::resistanceBeginsAt), 2 * expected, 1e-12);
  });
  const std::vector<double> binding = gather(porous.bindingNodes(), box);
  EXPECT_EQ(*std::min_element(binding.begin(), binding.end()), 1);
  EXPECT_EQ(hemocell.reactions().clampedConcentrations(), 0);
  EXPECT_EQ(hemocell.reactions().clampedSolidFractions(), 0);
}

// R2: a step gate is closed, exactly, below its threshold and open at and
// above it; it is evaluated at every step (a node at the threshold that
// consumes thrombin closes its gate after one step).
TEST(Reactions, StepGateIsExactlyClosedBelowItsThreshold) {
  const T kDtr = 0.05, phiMax = 0.5, consumption = 0.1;
  const Options options = withFibrinAndThrombin(
      "<stepEvery>1</stepEvery>" +
      rule("<type>deposition</type><component>fibrin</component><rate>" + number(kDtr / dtTauOne) +
           "</rate><phiMax>0.5</phiMax><gate>step</gate><species>thrombin</species><threshold>1</threshold>"
           "<consumption>0.1</consumption>"));
  const Channel box = {8, 8, 8, false};
  hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, box);
  auto initial = [](plb::plint x) { return x < 3 ? T(0.5) : x < 5 ? T(1) : T(2); };
  hemocell.scalars().setConcentration(0, [&initial](plb::plint x, plb::plint, plb::plint) { return initial(x); });
  const int steps = 20;
  stepReactions(hemocell, steps);
  const std::vector<double> phi = gather(hemocell.porous().solidFraction(0), box);
  const std::vector<double> c = gather(hemocell.scalars().concentration(0), box);
  const T open = phiMax * (1 - std::pow(1 - kDtr, steps)), once = phiMax * kDtr;
  for (plb::plint x = 0; x < box.nx; x++) {
    for (plb::plint y = 0; y < box.ny; y++) {
      for (plb::plint z = 0; z < box.nz; z++) {
        const size_t i = index(box, x, y, z);
        if (x < 3) {
          EXPECT_EQ(phi[i], 0);
          EXPECT_EQ(c[i], 0.5);
        } else if (x < 5) {
          EXPECT_NEAR(phi[i], once, 1e-12 * once);
          EXPECT_NEAR(c[i], 1 - consumption * once, 1e-12);
        } else {
          EXPECT_NEAR(phi[i], open, 1e-12 * open);
          EXPECT_NEAR(c[i], 2 - consumption * open, 1e-12);
        }
      }
    }
  }
}

// R5: a sink larger than the amount present and solid fractions beyond their
// bound are clamped: no negative values, the sum of the solid fractions at
// most maximumSolidFraction, every clamp counted.
TEST(Reactions, ClampsKeepValuesInRangeAndAreCounted) {
  const T kDtr = 0.2;
  Options options;
  options.porous = linearComponent("p", 1) + linearComponent("q", 1);
  options.scalars = species("a", 1e-11, "<initial>1</initial>");
  const std::string rate = number(kDtr / dtTauOne);
  options.reactions = "<stepEvery>1</stepEvery><maximumSolidFraction>0.6</maximumSolidFraction>" +
                      rule("<type>deposition</type><component>p</component><rate>" + rate +
                           "</rate><species>a</species><consumption>100</consumption>") +
                      rule("<type>deposition</type><component>q</component><rate>" + rate + "</rate>");
  const Channel box = {8, 8, 8, false};
  const plb::plint nodes = box.nx * box.ny * box.nz;
  hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, box);
  hemo::ReactionSystem & reactions = hemocell.reactions();
  hemo::PorousMedium & porous = hemocell.porous();
  // Step 1: phi 0.2 each; a would be 1 - 100 * 0.2. Step 2: 0.36 each would
  // exceed 0.6, so the increases are scaled to 0.3 each. Step 3: no room left.
  const T expected[3] = {0.2, 0.3, 0.3};
  const plb::plint clampsPhi[3] = {0, nodes, 2 * nodes};
  for (int n = 0; n < 3; n++) {
    SCOPED_TRACE(n);
    stepReactions(hemocell, 1);
    const std::vector<double> p = gather(porous.solidFraction(0), box);
    const std::vector<double> q = gather(porous.solidFraction(1), box);
    const std::vector<double> a = gather(hemocell.scalars().concentration(0), box);
    for (size_t i = 0; i < p.size(); i++) {
      ASSERT_NEAR(p[i], expected[n], 1e-15);
      ASSERT_NEAR(q[i], expected[n], 1e-15);
      ASSERT_LE(p[i] + q[i], 0.6 * (1 + 1e-15));
      ASSERT_EQ(a[i], 0);
    }
    EXPECT_EQ(reactions.clampedConcentrations(), (n + 1) * nodes);
    EXPECT_EQ(reactions.clampedSolidFractions(), clampsPhi[n]);
  }
  // A sink of a component larger than its solid fraction.
  reactions.addRule(new Dissolution(0));
  stepReactions(hemocell, 1);
  const std::vector<double> p = gather(porous.solidFraction(0), box);
  const std::vector<double> q = gather(porous.solidFraction(1), box);
  EXPECT_EQ(*std::max_element(p.begin(), p.end()), 0);
  EXPECT_NEAR(q[0], 0.3 + kDtr * 0.7, 1e-15);
  EXPECT_EQ(reactions.clampedSolidFractions(), 3 * nodes);
  EXPECT_EQ(reactions.clampedConcentrations(), 4 * nodes);
  reactions.logStatus(); // collective
}

// The reaction step keeps held concentrations (fixed regions, dirichlet
// faces) at their values; elsewhere a decay follows c0 (1 - k dtr)^n.
TEST(Reactions, HeldConcentrationsStayHeld) {
  const T kDtr = 0.1;
  Options options;
  options.porous = linearComponent("fibrin", 1);
  options.scalars = species("a", 1e-11, "<initial>1</initial><boundary><xNeg>dirichlet 3</xNeg></boundary>");
  options.reactions = "<stepEvery>1</stepEvery>" +
                      rule("<type>decay</type><species>a</species><rate>" + number(kDtr / dtTauOne) + "</rate>");
  const Channel box = {8, 8, 8, false};
  hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, box);
  hemocell.setSystemPeriodicity(0, false);
  hemocell.scalars().addFixedRegion(0, plb::Box3D(4, 5, 4, 5, 4, 5), 2.);
  const int steps = 5;
  stepReactions(hemocell, steps);
  const std::vector<double> c = gather(hemocell.scalars().concentration(0), box);
  for (plb::plint x = 0; x < box.nx; x++) {
    for (plb::plint y = 0; y < box.ny; y++) {
      for (plb::plint z = 0; z < box.nz; z++) {
        const double value = c[index(box, x, y, z)];
        if (x == 0) {
          EXPECT_EQ(value, 3.);
        } else if (inside(plb::Box3D(4, 5, 4, 5, 4, 5), x, y, z)) {
          EXPECT_EQ(value, 2.);
        } else {
          EXPECT_NEAR(value, std::pow(1 - kDtr, steps), 1e-14);
        }
      }
    }
  }
}

// ---------------------------------------------------------------- R4, R6

// R4 in a channel flow: thrombin from an upstream patch, transported and
// decaying; fibrin forms exactly where thrombin reached its threshold (the
// Witness rule records where the gate was ever open), and only there.
// Nodes that reach alpha_wall are clot walls after the wall update; the rule
// keeps acting in them with shear rate 0 (in the source patch the gate is
// always open: phi follows the Euler steps exactly through the conversion).
// The same fields on one and on two blocks (and ranks), bit for bit.
TEST(Reactions, FibrinFromTransportedThrombinMakesClotWalls) {
  const int steps = 400;
  std::vector<ThrombusFields> runs;
  for (int blocks : {1, 2}) {
    SCOPED_TRACE(blocks);
    ShearRecord record;
    hemo::HemoCell hemocell(reactionConfig(thrombusOptions(blocks)), 0, args, hemo::HemoCell::MPIHandle::External);
    setupThrombusChannel(hemocell, &record);
    iterate(hemocell, steps);
    runs.push_back(gatherThrombus(hemocell));
    ThrombusFields & f = runs.back();

    // Shear rate 0 in clot walls, computed in the fluid.
    double largestInClotWalls = record.largestInClotWalls, largestInFluid = record.largestInFluid;
    long visits = record.clotWallVisits;
    MPI_Allreduce(MPI_IN_PLACE, &largestInClotWalls, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &largestInFluid, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &visits, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    EXPECT_GT(visits, 0);
    EXPECT_EQ(largestInClotWalls, 0);
    EXPECT_GT(largestInFluid, 0);

    hemo::PorousMedium & porous = hemocell.porous();
    const T inSource = fibrinMax * (1 - std::pow(1 - 0.01, steps));
    plb::plint downstream = 0, without = 0, clotWalls = 0, maskClotWalls = 0;
    for (plb::plint x = 0; x < thrombusChannel.nx; x++) {
      for (plb::plint y = 0; y < thrombusChannel.ny; y++) {
        for (plb::plint z = 1; z < thrombusChannel.nz - 1; z++) { // not the geometry walls
          const size_t i = index(thrombusChannel, x, y, z);
          ASSERT_EQ(f.fibrin[i] > 0, f.witness[i] > 0) << x << " " << y << " " << z;
          const T phi[2] = {T(f.fibrin[i]), T(f.witness[i])};
          // Every node at the wall resistance converted (no cells hold them pending).
          EXPECT_EQ(f.clot[i] == 1, porous.resistance(phi) >= porous.wallResistance()) << x << " " << y << " " << z;
          clotWalls += f.clot[i] == 1;
          maskClotWalls += f.mask[i] == 2;
          if (inside(thrombinSource, x, y, z)) {
            EXPECT_NEAR(f.fibrin[i], inSource, 1e-12 * inSource);
            EXPECT_EQ(f.thrombin[i], 2.);
            EXPECT_EQ(f.clot[i], 1.);
          } else {
            downstream += f.fibrin[i] > 0;
            without += f.fibrin[i] == 0;
          }
        }
      }
    }
    EXPECT_GT(downstream, 0); // fibrin from transported thrombin
    EXPECT_GT(without, 0);    // and none where it stayed below the threshold
    EXPECT_GE(clotWalls, 3 * 4 * 2);
    EXPECT_EQ(maskClotWalls, clotWalls); // the scalars see the clot walls
    if (plb::global::mpi().isMainProcessor()) {
      std::cout << "[ R4 ] " << blocks << " block(s): fibrin in " << downstream
                << " nodes outside the source, clot walls " << clotWalls << std::endl;
    }
  }
  EXPECT_TRUE(runs[0].fibrin == runs[1].fibrin);
  EXPECT_TRUE(runs[0].witness == runs[1].witness);
  EXPECT_TRUE(runs[0].thrombin == runs[1].thrombin);
  EXPECT_TRUE(runs[0].clot == runs[1].clot);
  EXPECT_TRUE(runs[0].lattice == runs[1].lattice);
}

// Output (every fluid field of the porous medium and the scalars, the logs of
// the reactions) does not change the run, bit for bit.
TEST(Reactions, OutputDoesNotChangeTheRun) {
  std::vector<ThrombusFields> runs;
  for (bool output : {false, true}) {
    SCOPED_TRACE(output);
    hemo::HemoCell hemocell(reactionConfig(thrombusOptions(2)), 0, args, hemo::HemoCell::MPIHandle::External);
    setupThrombusChannel(hemocell, nullptr);
    hemocell.setFluidOutputs({hemo::OUTPUT_VELOCITY, hemo::OUTPUT_SOLID_FRACTION, hemo::OUTPUT_PERMEABILITY,
                              hemo::OUTPUT_CLOT_WALL, hemo::OUTPUT_BINDING_SITES, hemo::OUTPUT_SCALARS});
    for (int part = 0; part < 4; part++) {
      iterate(hemocell, 40);
      if (output) { hemocell.writeOutput(); }
    }
    runs.push_back(gatherThrombus(hemocell));
  }
  EXPECT_TRUE(runs[0].fibrin == runs[1].fibrin);
  EXPECT_TRUE(runs[0].witness == runs[1].witness);
  EXPECT_TRUE(runs[0].thrombin == runs[1].thrombin);
  EXPECT_TRUE(runs[0].clot == runs[1].clot);
  EXPECT_TRUE(runs[0].lattice == runs[1].lattice);
}

// R6: a restart in the middle of the deposition continues exactly (fluid
// only), on the same and on another block decomposition.
TEST(Reactions, RestartContinuesExactly) {
  std::string checkpointFile;
  ThrombusFields continued;
  {
    hemo::HemoCell hemocell(reactionConfig(thrombusOptions(2)), 0, args, hemo::HemoCell::MPIHandle::External);
    setupThrombusChannel(hemocell, nullptr);
    iterate(hemocell, 150); // clot walls in the source from step 98 on
    hemocell.saveCheckPoint();
    checkpointFile = hemo::global.checkpointDirectory + "checkpoint.xml";
    iterate(hemocell, 100);
    continued = gatherThrombus(hemocell);
  }
  std::string oneBlock = checkpointFile.substr(0, checkpointFile.size() - 4) + "_oneBlock.xml";
  if (plb::global::mpi().isMainProcessor()) {
    std::ifstream in(checkpointFile);
    std::stringstream text;
    text << in.rdbuf();
    std::string xml = text.str();
    hemo_test::replaceOnce(xml, "<mABx> 2 </mABx>", "<mABx> 1 </mABx>");
    std::ofstream(oneBlock) << xml;
  }
  plb::global::mpi().barrier();
  for (const std::string & file : {checkpointFile, oneBlock}) {
    SCOPED_TRACE(file);
    std::vector<char> path(file.begin(), file.end());
    path.push_back('\0');
    hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
    setupThrombusChannel(hemocell, nullptr);
    hemocell.loadCheckPoint();
    ASSERT_EQ(hemocell.reactions().numberOfRules(), 3); // two from the configuration, the witness
    iterate(hemocell, 100);
    const ThrombusFields f = gatherThrombus(hemocell);
    EXPECT_TRUE(f.fibrin == continued.fibrin);
    EXPECT_TRUE(f.witness == continued.witness);
    EXPECT_TRUE(f.thrombin == continued.thrombin);
    EXPECT_TRUE(f.clot == continued.clot);
    EXPECT_TRUE(f.lattice == continued.lattice);
  }
}
