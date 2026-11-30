// A reaction rule of a case's own, written against the public header only
// (acceptance criterion of WP4 in doc/plans/thrombus_porosity_scalars_plan.md):
// nothing but hemocell.h is included before the rule.
#include <hemocell.h>

namespace {

/// Logistic growth of a species: dc/dt = r c (1 - c / K).
class LogisticGrowth : public hemo::ReactionRule {
public:
  LogisticGrowth(int species_, T rate_, T capacity_) : species(species_), rate(rate_), capacity(capacity_) {}
  void evaluate(const hemo::ReactionState & in, hemo::ReactionRates & out) const override {
    const T c = in.c[species];
    out.dcdt[species] += rate * c * (1 - c / capacity);
  }
  std::string name() const override { return "logisticGrowth"; }
  T maximumRate() const override { return rate; }
  int largestSpecies() const override { return species; }

private:
  int species;
  T rate, capacity;
};

} // namespace

#include "gtest/gtest.h"
#include "test_support.h"

#include <cmath>

TEST(Reactions, CustomRuleFromThePublicHeader) {
  const std::string config = hemo_test::testConfig("tests/validation/porous/config_channel.xml", [](std::string & xml) {
    hemo_test::replaceOnce(xml, "</hemocell>",
                           "<scalars><species><name>tracer</name><diffusivity>1e-11</diffusivity>"
                           "<initial>0.1</initial></species></scalars>"
                           "<reactions><stepEvery>1</stepEvery></reactions></hemocell>");
  });
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(config, 0, args, hemo::HemoCell::MPIHandle::External);
  hemo::param::lbm_base_parameters(*hemocell.cfg);
  const plb::plint n = 8;
  hemocell.initializeLattice(plb::defaultMultiBlockPolicy3D().getMultiBlockManagement(
      n, n, n, (*hemocell.cfg)["domain"]["fluidEnvelope"].read<int>()));
  hemocell.latticeEquilibrium(1., {0., 0., 0.});
  hemocell.lattice->initialize();
  hemocell.initializeCellfield();
  for (int axis = 0; axis < 3; axis++) { hemocell.setSystemPeriodicity(axis, true); }

  hemo::ReactionSystem & reactions = hemocell.reactions();
  const T dt = hemo::param::dt, rate = 0.05 / dt, capacity = 2;
  const int index = reactions.addRule(new LogisticGrowth(0, rate, capacity));
  EXPECT_EQ(reactions.rule(index).description(reactions), "logisticGrowth");
  const int steps = 200;
  double c = 0.1;
  for (int i = 0; i < steps; i++) {
    reactions.step();
    c += dt * (rate * c * (1 - c / capacity));
  }
  EXPECT_GT(c, 1.9); // close to the capacity
  plb::MultiScalarField3D<T> & field = hemocell.scalars().concentration(0);
  for (plb::plint bid : field.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(field.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          ASSERT_NEAR(field.getComponent(bid).get(x, y, z), c, 1e-14 * c);
        }
      }
    }
  }
}
