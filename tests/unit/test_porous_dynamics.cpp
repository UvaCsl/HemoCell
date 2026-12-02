#include "gtest/gtest.h"

#include "porousDynamics.h"
#include "palabos3D.h"
#include "palabos3D.hh"

#include <cmath>
#include <type_traits>
#include <vector>

// The fluid descriptor with the porous resistance (hemo::descriptors::
// ForcedPorousD3Q19Descriptor) and the Guo-Darcy dynamics. Run on 1 and 2
// ranks (unit, unit_mpi).

namespace {

typedef plb::descriptors::ForcedD3Q19Descriptor<T> PlainDescriptor;
typedef DESCRIPTOR<T> PorousDescriptor;

// Populations of a node in a sheared, forced flow (not an equilibrium), and the force on it.
const T populations[19] = {0.31,  0.052, 0.061, 0.049, 0.027, 0.033, 0.026, 0.024, 0.031, 0.029,
                           0.058, 0.047, 0.055, 0.025, 0.028, 0.030, 0.023, 0.032, 0.027};
const T force[3] = {1.3e-5, -2.7e-6, 4.1e-6};

template <template <typename U> class Descriptor>
void prepare(plb::Cell<T, Descriptor> & cell) {
  cell.specifyStatisticsStatus(false);
  for (int i = 0; i < 19; i++) { cell[i] = populations[i] - Descriptor<T>::t[i]; }
  for (int d = 0; d < 3; d++) { cell.getExternal(Descriptor<T>::ExternalField::forceBeginsAt)[d] = force[d]; }
}

template <template <typename U> class Descriptor>
std::vector<T> collided(plb::Dynamics<T, Descriptor> & dynamics, bool external) {
  plb::Cell<T, Descriptor> cell(&dynamics);
  prepare(cell);
  plb::BlockStatistics statistics;
  if (external) {
    // As composite boundary dynamics do: imposed rhoBar and j.
    plb::Array<T, 3> j(0.012, -0.004, 0.002);
    dynamics.collideExternal(cell, 0.03, j, T(), statistics);
  } else {
    dynamics.collide(cell, statistics);
  }
  std::vector<T> result(19);
  for (int i = 0; i < 19; i++) { result[i] = cell[i]; }
  return result;
}

template <template <typename U> class Descriptor>
plb::Array<T, 3> velocity(plb::Dynamics<T, Descriptor> & dynamics) {
  plb::Cell<T, Descriptor> cell(&dynamics);
  prepare(cell);
  plb::Array<T, 3> u;
  dynamics.computeVelocity(cell, u);
  return u;
}

} // namespace

// The Guo force term and the streaming of the porous descriptor are Palabos'
// D3Q19 specialisations, not the generic loops.
TEST(PorousDynamics, DescriptorUsesTheD3Q19Templates) {
  static_assert(std::is_base_of<plb::externalForceTemplatesImpl<T, PlainDescriptor>,
                                plb::externalForceTemplatesImpl<T, PorousDescriptor>>::value,
                "the porous descriptor must reuse the ForcedD3Q19 force templates");
  // Copies: gtest takes its arguments by reference, and the static members
  // of the descriptors are declared without a definition.
  const int numScalars = PorousDescriptor::ExternalField::numScalars;
  const int forceBeginsAt = PorousDescriptor::ExternalField::forceBeginsAt;
  const int plainForceBeginsAt = PlainDescriptor::ExternalField::forceBeginsAt;
  EXPECT_EQ(numScalars, 4);
  EXPECT_EQ(forceBeginsAt, plainForceBeginsAt);
  static_assert(PorousDescriptor::q == PlainDescriptor::q, "same velocity set");
  // The unrolled streaming of hemoDescriptors.h streams population i
  // (1..9) from the neighbour at -c_i and assumes c_{i+9} = -c_i.
  const int offsets[9][3] = {{-1, 0, 0},  {0, -1, 0}, {0, 0, -1},  {-1, -1, 0}, {-1, 1, 0},
                             {-1, 0, -1}, {-1, 0, 1}, {0, -1, -1}, {0, -1, 1}};
  for (int i = 0; i < 9; i++) {
    for (int d = 0; d < 3; d++) {
      const int c = PorousDescriptor::c[i + 1][d], opposite = PorousDescriptor::c[i + 10][d];
      EXPECT_EQ(c, offsets[i][d]) << "population " << i + 1;
      EXPECT_EQ(opposite, -offsets[i][d]) << "population " << i + 10;
    }
  }
}

// Guo dynamics on the porous descriptor, and Guo-Darcy dynamics with zero
// resistance, compute what Guo dynamics on ForcedD3Q19Descriptor compute
// (collision, collision with imposed moments, velocity): to round-off (plan,
// D12), since the three are compiled separately and may be contracted into
// FMAs differently; a few ulps here, while an error in the arithmetic (e.g. a
// lost F/2) shows at 1e-6.
TEST(PorousDynamics, ZeroResistanceMatchesForcedD3Q19ToRoundOff) {
  const T tolerance = 1e-15; // populations and velocities are below 1 here
  for (T tau : {1.0, 1.82}) {
    plb::GuoExternalForceBGKdynamics<T, plb::descriptors::ForcedD3Q19Descriptor> plain(1. / tau);
    plb::GuoExternalForceBGKdynamics<T, DESCRIPTOR> guo(1. / tau);
    hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR> darcy(1. / tau);
    for (bool external : {false, true}) {
      const std::vector<T> reference = collided(plain, external);
      const std::vector<T> withGuo = collided(guo, external), withDarcy = collided(darcy, external);
      for (int i = 0; i < 19; i++) {
        EXPECT_NEAR(withGuo[i], reference[i], tolerance) << "tau " << tau << " external " << external << " f" << i;
        EXPECT_NEAR(withDarcy[i], reference[i], tolerance) << "tau " << tau << " external " << external << " f" << i;
      }
    }
    const plb::Array<T, 3> u = velocity(plain);
    for (int d = 0; d < 3; d++) {
      EXPECT_NEAR(velocity(guo)[d], u[d], tolerance);
      EXPECT_NEAR(velocity(darcy)[d], u[d], tolerance);
    }
  }
}

TEST(PorousDynamics, ResistanceAndForceAreLeftUnchanged) {
  hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR> darcy(1. / 1.5);
  plb::Cell<T, DESCRIPTOR> cell(&darcy);
  prepare(cell);
  *cell.getExternal(PorousDescriptor::ExternalField::resistanceBeginsAt) = 7.5;
  plb::BlockStatistics statistics;
  darcy.collide(cell, statistics);
  EXPECT_EQ(*cell.getExternal(PorousDescriptor::ExternalField::resistanceBeginsAt), 7.5);
  for (int d = 0; d < 3; d++) {
    EXPECT_EQ(cell.getExternal(PorousDescriptor::ExternalField::forceBeginsAt)[d], force[d]);
  }
}

TEST(PorousDynamics, CloneAndIdentifier) {
  hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR> darcy(1. / 1.3);
  plb::Dynamics<T, DESCRIPTOR> * copy = darcy.clone();
  EXPECT_EQ(copy->getId(), darcy.getId());
  const int guoId = plb::GuoExternalForceBGKdynamics<T, DESCRIPTOR>(1.).getId();
  EXPECT_NE(copy->getId(), guoId);
  EXPECT_DOUBLE_EQ(copy->getOmega(), 1. / 1.3);
  delete copy;
}

// V1 of the plan: a periodic box with uniform resistance alpha and body
// acceleration g. The velocity follows u_{n+1} = (u_n (1 - alpha/2) + g) /
// (1 + alpha/2) step by step and settles at the Darcy velocity g / alpha,
// also far above alpha = 2, where an explicit drag diverges.
TEST(PorousDynamics, UniformDragFollowsTheImplicitUpdateAndReachesDarcyVelocity) {
  const T g = 1e-6;
  for (T tau : {1.0, 1.82}) {
    for (T alpha : {1e-3, 1.0, 1e3}) {
      // 4^3 nodes: with 2 ranks the blocks must be wider than the envelope.
      plb::MultiBlockLattice3D<T, DESCRIPTOR> lattice(4, 4, 4, new hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR>(1. / tau));
      lattice.periodicity().toggleAll(true);
      const plb::Box3D box = lattice.getBoundingBox();
      plb::initializeAtEquilibrium(lattice, box, (T)1., plb::Array<T, 3>(0., 0., 0.));
      plb::setExternalVector(lattice, box, PorousDescriptor::ExternalField::forceBeginsAt, plb::Array<T, 3>(g, 0., 0.));
      plb::setExternalScalar(lattice, box, PorousDescriptor::ExternalField::resistanceBeginsAt, alpha);
      lattice.initialize();

      // Velocity of every local node (all equal in this uniform flow).
      auto localVelocities = [&lattice]() {
        std::vector<T> result;
        for (plb::plint bid : lattice.getLocalInfo().getBlocks()) {
          plb::SmartBulk3D bulk(lattice.getMultiBlockManagement(), bid);
          const plb::Box3D local = bulk.toLocal(bulk.getBulk());
          plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
          for (plb::plint x = local.x0; x <= local.x1; x++) {
            for (plb::plint y = local.y0; y <= local.y1; y++) {
              for (plb::plint z = local.z0; z <= local.z1; z++) {
                plb::Array<T, 3> u;
                block.get(x, y, z).computeVelocity(u);
                result.push_back(u[0]);
                // Zero up to rounding of the populations.
                EXPECT_LT(std::fabs(u[1]), 1e-15);
                EXPECT_LT(std::fabs(u[2]), 1e-15);
              }
            }
          }
        }
        return result;
      };

      const T factor = (1 - alpha / 2) / (1 + alpha / 2);
      T expected = (g / 2) / (1 + alpha / 2); // at rest: j = 0
      const int checkedSteps = 50;
      // Steps until |u - g/alpha| < 1e-12 g/alpha (|factor|^n decays), with a margin.
      const int steadySteps = int(std::ceil(std::log(1e-12) / std::log(std::fabs(factor)))) + 10;
      for (int step = 0; step <= std::max(checkedSteps, steadySteps); step++) {
        if (step <= checkedSteps) {
          for (T u : localVelocities()) {
            ASSERT_NEAR(u, expected, 1e-12 * std::fabs(expected))
                << "tau " << tau << " alpha " << alpha << " step " << step;
          }
          expected = (expected * (1 - alpha / 2) + g) / (1 + alpha / 2);
        }
        lattice.collideAndStream();
      }
      for (T u : localVelocities()) {
        EXPECT_NEAR(u, g / alpha, 1e-10 * g / alpha) << "tau " << tau << " alpha " << alpha;
      }
    }
  }
}
