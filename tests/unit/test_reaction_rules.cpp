#include "gtest/gtest.h"

#include "error.h"
#include "reactionRules.h"

#include <cmath>
#include <limits>
#include <string>
#include <vector>

// The built-in reaction rules (helper/reactionRules.h) as functions of one
// node's state: gates, shear-rate windows and the rates of every rule. The
// reaction step that applies them is tested in tests/integration/test_reactions.cpp.

namespace {

struct Node {
  std::vector<T> c, phi, dcdt, dphidt;
  T shearRate = 0;
  bool clotWall = false;

  Node(std::vector<T> c_, std::vector<T> phi_) : c(c_), phi(phi_), dcdt(c_.size(), 0.), dphidt(phi_.size(), 0.) {}

  void apply(const hemo::ReactionRule & rule) {
    hemo::ReactionState in;
    in.c = c.data();
    in.phi = phi.data();
    in.shearRate = shearRate;
    in.dt = 1e-6;
    in.clotWall = clotWall;
    hemo::ReactionRates out;
    out.dcdt = dcdt.data();
    out.dphidt = dphidt.data();
    rule.evaluate(in, out);
  }
};

// The message of the fatal error raised by f(), "" if none.
template <class F>
std::string fatalMessage(F f) {
  hemo::FatalErrorsThrow guard;
  try {
    f();
  } catch (const hemo::FatalError & e) { return e.what(); }
  return "";
}

const T infinity = std::numeric_limits<T>::infinity();

} // namespace

TEST(ReactionRules, Gates) {
  const std::vector<T> c = {0.5, 2.0, 0.0, -1e-20};
  EXPECT_EQ(hemo::ReactionGate()(c.data()), 1);
  EXPECT_EQ(hemo::ReactionGate().species(), -1);
  // step: open at and above the threshold.
  EXPECT_EQ(hemo::ReactionGate::stepAt(0, 0.5)(c.data()), 1);
  EXPECT_EQ(hemo::ReactionGate::stepAt(0, 0.6)(c.data()), 0);
  EXPECT_EQ(hemo::ReactionGate::stepAt(1, 0.6)(c.data()), 1);
  // hill: c^n / (c^n + c_half^n), 0 for c <= 0.
  EXPECT_DOUBLE_EQ(hemo::ReactionGate::hillOf(1, 1.0)(c.data()), 2. / 3.);
  EXPECT_DOUBLE_EQ(hemo::ReactionGate::hillOf(1, 1.0, 2)(c.data()), 4. / 5.);
  EXPECT_DOUBLE_EQ(hemo::ReactionGate::hillOf(0, 0.5, 3)(c.data()), 0.5);
  EXPECT_EQ(hemo::ReactionGate::hillOf(2, 1.0, 2)(c.data()), 0);
  EXPECT_EQ(hemo::ReactionGate::hillOf(3, 1.0, 2)(c.data()), 0);
  EXPECT_NE(fatalMessage([] { hemo::ReactionGate::hillOf(0, 0.); }).find("half-saturation"), std::string::npos);
  EXPECT_NE(fatalMessage([] { hemo::ReactionGate::stepAt(0, -1.); }).find("threshold"), std::string::npos);
}

TEST(ReactionRules, ShearWindows) {
  const hemo::ShearWindow open;
  EXPECT_TRUE(open.open(0));
  EXPECT_TRUE(open.open(1e9));
  EXPECT_FALSE(open.restricts());
  const hemo::ShearWindow window(100, 1000);
  EXPECT_TRUE(window.restricts());
  EXPECT_FALSE(window.open(0)); // clot walls
  EXPECT_FALSE(window.open(99.9));
  EXPECT_TRUE(window.open(100));
  EXPECT_TRUE(window.open(1000));
  EXPECT_FALSE(window.open(1000.1));
  EXPECT_TRUE(hemo::ShearWindow(0, 50).restricts());
  EXPECT_FALSE(hemo::ShearWindow(0, infinity).restricts());
  EXPECT_NE(fatalMessage([] { hemo::ShearWindow(10, 5); }).find("below its lower end"), std::string::npos);
}

TEST(ReactionRules, Deposition) {
  // dphi/dt = k g h (phiMax - phi), consumption dc/dt = -y dphi/dt.
  Node node({2.0}, {0.1, 0.3});
  const hemo::DepositionRule plain(1, 50, 0.8);
  node.apply(plain);
  EXPECT_DOUBLE_EQ(node.dphidt[1], 50 * (0.8 - 0.3));
  EXPECT_EQ(node.dphidt[0], 0);
  EXPECT_EQ(node.dcdt[0], 0);
  EXPECT_FALSE(plain.needsShearRate());
  EXPECT_EQ(plain.maximumRate(), 50);
  EXPECT_EQ(plain.largestComponent(), 1);
  EXPECT_EQ(plain.largestSpecies(), -1);

  const hemo::DepositionRule gated(0, 10, 0.5, hemo::ReactionGate::hillOf(0, 2.0), hemo::ShearWindow(0, 100), 0, 3);
  EXPECT_TRUE(gated.needsShearRate());
  Node n2({2.0}, {0.1});
  n2.shearRate = 50;
  n2.apply(gated);
  const T formed = 10 * 0.5 * (0.5 - 0.1);
  EXPECT_DOUBLE_EQ(n2.dphidt[0], formed);
  EXPECT_DOUBLE_EQ(n2.dcdt[0], -3 * formed);
  // Outside the window, at phiMax and above it: nothing.
  Node n3({2.0}, {0.1});
  n3.shearRate = 101;
  n3.apply(gated);
  EXPECT_EQ(n3.dphidt[0], 0);
  Node n4({2.0}, {0.5});
  n4.apply(gated);
  Node n5({2.0}, {0.7});
  n5.apply(gated);
  EXPECT_EQ(n4.dphidt[0], 0);
  EXPECT_EQ(n5.dphidt[0], 0);
  EXPECT_EQ(n5.dcdt[0], 0);
  // A closed step gate: nothing, exactly.
  Node n6({0.5}, {0.});
  n6.apply(hemo::DepositionRule(0, 10, 0.5, hemo::ReactionGate::stepAt(0, 1.0), hemo::ShearWindow(), 0, 3));
  EXPECT_EQ(n6.dphidt[0], 0);
  EXPECT_EQ(n6.dcdt[0], 0);

  EXPECT_NE(fatalMessage([] { hemo::DepositionRule(0, 0, 0.5); }).find("rate"), std::string::npos);
  EXPECT_NE(fatalMessage([] { hemo::DepositionRule(0, 1, 1.5); }).find("phiMax"), std::string::npos);
  EXPECT_NE(fatalMessage([] {
              hemo::DepositionRule(0, 1, 0.5, hemo::ReactionGate(), hemo::ShearWindow(), -1, 2);
            }).find("consumed species"),
            std::string::npos);
}

TEST(ReactionRules, ReleaseDecayConversion) {
  // release: dc/dt = k phi h.
  Node node({1.0, 4.0, 0.0}, {0.25});
  const hemo::ReleaseRule release(2, 0, 8, hemo::ShearWindow(10, 20));
  EXPECT_TRUE(release.needsShearRate());
  EXPECT_EQ(release.maximumRate(), 0);
  node.shearRate = 15;
  node.apply(release);
  EXPECT_DOUBLE_EQ(node.dcdt[2], 8 * 0.25);
  node.shearRate = 25;
  node.apply(release);
  EXPECT_DOUBLE_EQ(node.dcdt[2], 8 * 0.25); // closed: unchanged
  Node bare({1.0, 4.0, 0.0}, {0.0});
  bare.apply(hemo::ReleaseRule(2, 0, 8));
  EXPECT_EQ(bare.dcdt[2], 0);

  // decay: dc/dt = -k c.
  const hemo::DecayRule decay(1, 3);
  node.apply(decay);
  EXPECT_DOUBLE_EQ(node.dcdt[1], -12);
  EXPECT_EQ(decay.maximumRate(), 3);
  EXPECT_EQ(decay.largestSpecies(), 1);

  // conversion: dc_a/dt = -k g c_a, dc_b/dt = +y k g c_a.
  Node conv({1.0, 4.0, 0.0}, {});
  const hemo::ConversionRule conversion(1, 2, 0.5, 2, hemo::ReactionGate::stepAt(0, 1.0));
  conv.apply(conversion);
  EXPECT_DOUBLE_EQ(conv.dcdt[1], -2);
  EXPECT_DOUBLE_EQ(conv.dcdt[2], 4);
  EXPECT_EQ(conv.dcdt[0], 0);
  EXPECT_EQ(conversion.largestSpecies(), 2);
  Node closed({0.9, 4.0, 0.0}, {});
  closed.apply(conversion);
  EXPECT_EQ(closed.dcdt[1], 0);
  EXPECT_EQ(closed.dcdt[2], 0);

  EXPECT_NE(fatalMessage([] { hemo::ConversionRule(1, 1, 1); }).find("into itself"), std::string::npos);
  EXPECT_NE(fatalMessage([] { hemo::DecayRule(0, -1); }).find("rate"), std::string::npos);
  EXPECT_NE(fatalMessage([] { hemo::ReleaseRule(0, -1, 1); }).find("component"), std::string::npos);
}

TEST(ReactionRules, RatesAddUp) {
  // Two rules on the same species add their rates.
  Node node({2.0, 0.0}, {});
  node.apply(hemo::DecayRule(0, 1));
  node.apply(hemo::ConversionRule(0, 1, 2));
  EXPECT_DOUBLE_EQ(node.dcdt[0], -2 - 4);
  EXPECT_DOUBLE_EQ(node.dcdt[1], 4);
}
