#include "gtest/gtest.h"
#include "integration/tether_setup.h"
#include "cellInfo.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <sstream>
#include <string>
#include <vector>

// Transient binding in shear flow (T3 and T4 of
// doc/plans/thrombus_porosity_scalars_plan.md, section 6): a platelet
// tethered to the anchor plane of a binding wall is pinned at low shear
// rates and moves along the wall, slower than without adhesion, at high
// ones, along a lattice axis and along the diagonal; friction up to its
// stability bound changes little. The measured speeds are printed and
// recorded in the plan (WP6 status). Run on 1 and 2 ranks (validation,
// validation_mpi).

using namespace binding_test;
using namespace tether_test;

namespace {

/// 24 x 16 x 12 nodes, walls at z = 0 and 11, binding sites on the bottom wall: anchors at z = 1.
const Channel narrow = {24, 16, 12, true};

std::string plateletComponent() {
  std::ostringstream xml;
  xml.precision(17);
  xml << "<bindingSolidFraction>0.5</bindingSolidFraction><component><name>platelet</name><permeabilityLaw>linear"
      << "</permeabilityLaw><referencePermeability>" << 5e-7 * 5e-7 / 6 / 10
      << "</referencePermeability><referenceSolidFraction>1</referenceSolidFraction><bindsPlatelets>1"
      << "</bindsPlatelets></component>";
  return xml.str();
}

struct Motion {
  /// Displacement of the centroid along the flow over the second half of the run [lattice spacings].
  T along = 0;
  /// Vertices tethered at the middle and at the end of the run.
  std::set<int> middle, end;
};

/**
 * One platelet lying flat on the binding wall (its lowest vertices 0.1
 * lattice spacings above the anchor plane) in a flow with wall shear rate
 * @p shear [1/s] along x or along the diagonal of x and y; @p adhesion k_t
 * [pN] (0: none), friction @p friction [pN s/um]. Never arrested.
 */
Motion run(T shear, bool diagonal, T adhesion, T friction, int steps) {
  Options options;
  options.porous = plateletComponent();
  options.platelets.push_back(Placement{3.065, 4.185, 1.093, 90, 0, 0});
  options.wallShearRate = shear;
  Tether tether;
  tether.force = adhesion;
  tether.range = 0.25;
  tether.friction = friction;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupTethering(hemocell, narrow, options, tether);
  const T g = setup.force, nu = hemo::param::nu_lbm, top = T(narrow.nz) - 1.5;
  const T ux = diagonal ? 1 / std::sqrt(T(2)) : 1, uy = diagonal ? 1 / std::sqrt(T(2)) : 0;
  if (diagonal) {
    // The same Poiseuille profile, along the diagonal.
    plb::initializeAtEquilibrium(
        *hemocell.lattice, plb::Box3D(0, narrow.nx - 1, 0, narrow.ny - 1, 1, narrow.nz - 2),
        [nu, g, top, ux, uy](plb::plint, plb::plint, plb::plint z, T & rho, plb::Array<T, 3> & u) {
          rho = 1;
          const T speed = g / (2 * nu) * (z - 0.5) * (top - z);
          u = plb::Array<T, 3>(ux * speed, uy * speed, 0.);
        });
  }
  hemocell.loadParticles();
  Motion motion;
  hemo::Array<T, 3> start = {0., 0., 0.};
  for (int s = 1; s <= steps; s++) {
    hemocell.iterate();
    plb::setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(),
                           DESCRIPTOR<T>::ExternalField::forceBeginsAt, plb::Array<T, 3>(ux * g, uy * g, 0.));
    if (s == steps / 2 || s == steps) {
      const CellState state = onlyCell(hemocell, setup.plt);
      std::set<int> & tethered = s == steps ? motion.end : motion.middle;
      tethered.insert(state.tetheredVertices.begin(), state.tetheredVertices.end());
      if (s == steps / 2) {
        start = state.centroid;
      } else {
        motion.along = (state.centroid[0] - start[0]) * ux + (state.centroid[1] - start[1]) * uy;
      }
    }
  }
  EXPECT_EQ(hemo::CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, setup.plt), 1);
  return motion;
}

} // namespace

// T3: pinned at 300 1/s, moving at 4000 1/s but slower than without
// adhesion; along x and along the diagonal of the anchor grid. Pinned means
// no motion downstream: while the platelet settles onto the anchor grid it
// creeps by a few hundredths of a lattice spacing, sideways or upstream.
TEST(TetheringValidation, PinnedAtLowShearMovingAtHighShear) {
  const int steps = 16000;
  const T k = 20;
  const Motion free300 = run(300, false, 0, 0, steps), free4000 = run(4000, false, 0, 0, steps);
  ASSERT_GT(free300.along, 0.05);
  ASSERT_GT(free4000.along, 0.5);
  for (bool diagonal : {false, true}) {
    SCOPED_TRACE(diagonal ? "diagonal" : "along x");
    const Motion slow = run(300, diagonal, k, 0, steps), fast = run(4000, diagonal, k, 0, steps);
    if (plb::global::mpi().isMainProcessor()) {
      std::printf("T3 %s: along the flow in steps %d to %d: %.4f at 300 1/s (without adhesion %.4f), %.4f at "
                  "4000 1/s (%.4f); tethered vertices %zu then %zu at 4000 1/s\n",
                  diagonal ? "diagonal" : "along x", steps / 2, steps, slow.along, free300.along, fast.along,
                  free4000.along, fast.middle.size(), fast.end.size());
    }
    EXPECT_LT(slow.along, 0.1 * free300.along);  // pinned: no motion downstream
    EXPECT_GT(fast.along, 0.2 * free4000.along); // moving
    EXPECT_LT(fast.along, 0.9 * free4000.along); // slower than without adhesion
    EXPECT_FALSE(slow.end.empty());
    EXPECT_FALSE(fast.end.empty());
  }
}

// T4: friction up to its stability bound (1.44e-3 pN s/um here) is applied
// (Tethering.FrictionOpposesTheVertexVelocity) but changes the speed of the
// moving platelet by a few per cent at most, less than the variation of the
// speed itself (it slides in steps): at the bound the friction force of a
// vertex is about 1 % of the attraction (known_limitations.rst). The set of
// tethered vertices changes while the platelet moves.
TEST(TetheringValidation, FrictionWithinItsBoundChangesLittle) {
  const int steps = 10000;
  const Motion none = run(4000, false, 20, 0, steps), half = run(4000, false, 20, 7e-4, steps),
               bound = run(4000, false, 20, 1.4e-3, steps);
  if (plb::global::mpi().isMainProcessor()) {
    std::printf("T4: along x at 4000 1/s in steps %d to %d: %.4f without friction, %.4f at half the bound, %.4f "
                "at the bound\n",
                steps / 2, steps, none.along, half.along, bound.along);
  }
  EXPECT_GT(none.along, 0.2);
  EXPECT_NEAR(half.along, none.along, 0.05 * none.along);
  EXPECT_NEAR(bound.along, none.along, 0.05 * none.along);
  EXPECT_FALSE(none.middle == none.end) << "the same vertices stayed tethered";
}
