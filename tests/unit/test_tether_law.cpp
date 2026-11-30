#include "gtest/gtest.h"

#include "tetherLaw.h"

#include <cmath>

// Transient binding (plan, section 3.6, T1): the attraction of a vertex
// towards an anchor node and the friction weight, as functions.

namespace {
const T k = 20, r = 0.8;
}

TEST(TetherLaw, AttractionVanishesAtTheAnchorAndAtTheRange) {
  EXPECT_EQ(hemo::tetherAttraction(0, k, r), 0);
  EXPECT_EQ(hemo::tetherAttraction(r, k, r), 0);
  EXPECT_EQ(hemo::tetherAttraction(1.5 * r, k, r), 0);
  // Continuous at the range: just inside it the force is small.
  EXPECT_LT(hemo::tetherAttraction(r * (1 - 1e-9), k, r), 1e-7 * k);
}

TEST(TetherLaw, AttractionPeaksAtHalfTheRange) {
  EXPECT_DOUBLE_EQ(hemo::tetherAttraction(0.5 * r, k, r), k);
  for (T s : {0.1, 0.25, 0.4, 0.6, 0.75, 0.9}) {
    EXPECT_DOUBLE_EQ(hemo::tetherAttraction(s * r, k, r), k * 4 * s * (1 - s));
    EXPECT_LT(hemo::tetherAttraction(s * r, k, r), k);
  }
  // Well depth: the integral from 0 to r is 2/3 k r (midpoint rule).
  const int n = 100000;
  T work = 0;
  for (int i = 0; i < n; i++) { work += hemo::tetherAttraction((i + 0.5) * r / n, k, r) * r / n; }
  EXPECT_NEAR(work, 2. / 3. * k * r, 1e-8 * k * r);
}

TEST(TetherLaw, FrictionWeightFallsFromOneToZero) {
  EXPECT_EQ(hemo::tetherFrictionWeight(0, r), 1);
  EXPECT_DOUBLE_EQ(hemo::tetherFrictionWeight(0.25 * r, r), 0.75);
  EXPECT_EQ(hemo::tetherFrictionWeight(r, r), 0);
  EXPECT_EQ(hemo::tetherFrictionWeight(2 * r, r), 0);
}

TEST(TetherLaw, PairForcePointsTowardsTheAnchor) {
  const hemo::Array<T, 3> offset = {0.3, -0.2, 0.1}; // anchor minus vertex
  const T d = std::sqrt(0.09 + 0.04 + 0.01);
  hemo::Array<T, 3> force = {1., 2., 3.};
  const T weight = hemo::addTetherAttraction(offset, k, r, force);
  EXPECT_DOUBLE_EQ(weight, 1 - d / r);
  const T magnitude = hemo::tetherAttraction(d, k, r);
  for (int a = 0; a < 3; a++) { EXPECT_NEAR(force[a], (a + 1) + magnitude * offset[a] / d, 1e-14); }
}

TEST(TetherLaw, NothingBeyondTheRangeOrAtTheAnchor) {
  hemo::Array<T, 3> force = {1., 2., 3.};
  EXPECT_EQ(hemo::addTetherAttraction({r, 0., 0.}, k, r, force), 0);
  EXPECT_EQ(hemo::addTetherAttraction({0.6, 0.6, 0.}, k, r, force), 0);
  EXPECT_EQ(force[0], 1);
  EXPECT_EQ(force[1], 2);
  EXPECT_EQ(force[2], 3);
  // At the anchor: no force (direction undefined), full friction weight.
  EXPECT_EQ(hemo::addTetherAttraction({0., 0., 0.}, k, r, force), 1);
  EXPECT_EQ(force[0], 1);
  EXPECT_EQ(force[1], 2);
  EXPECT_EQ(force[2], 3);
}
