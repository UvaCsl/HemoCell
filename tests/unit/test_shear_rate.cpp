#include "gtest/gtest.h"

#include "constantConversion.h"
#include "porousDynamics.h"
#include "shearRate.h"
#include "palabos3D.h"
#include "palabos3D.hh"

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>

// hemo::shearRate() against analytic shear rates of steady channel flows
// between walls at z = const, periodic in x and y, for the relaxation time of
// tau = 1 and the one of the production parameters (about 1.82). Run on 1 and
// 2 ranks (unit, unit_mpi). The plan asks for 1 % in the bulk; the measured
// errors are below 1e-5 (Couette) and 7e-5 (Poiseuille), so 0.1 % is checked.

namespace {

const plb::plint nx = 4, ny = 4, nz = 22;

// Largest relative error of shearRateLattice() against `exact(z)` over the
// nodes with `checked(z)`, on all ranks.
T largestRelativeError(plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice, const std::function<T(T)> & exact,
                       const std::function<bool(T)> & checked) {
  double largest = 0;
  plb::plint count = 0;
  for (plb::plint bid : lattice.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(lattice.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    const plb::Dot3D location = block.getLocation();
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          const T zAbsolute = T(z + location.z);
          if (!checked(zAbsolute)) { continue; }
          const T expected = exact(zAbsolute);
          largest =
              std::max(largest, double(std::fabs(hemo::shearRateLattice(block.get(x, y, z)) - expected) / expected));
          count++;
        }
      }
    }
  }
  double global = 0;
  MPI_Allreduce(&largest, &global, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  plb::plint total = 0;
  MPI_Allreduce(&count, &total, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  EXPECT_GT(total, 0);
  return T(global);
}

std::unique_ptr<plb::MultiBlockLattice3D<T, DESCRIPTOR>> channel(T tau, bool darcy) {
  plb::Dynamics<T, DESCRIPTOR> * dynamics;
  if (darcy) {
    dynamics = new hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR>(1. / tau);
  } else {
    dynamics = new plb::GuoExternalForceBGKdynamics<T, DESCRIPTOR>(1. / tau);
  }
  std::unique_ptr<plb::MultiBlockLattice3D<T, DESCRIPTOR>> lattice(
      new plb::MultiBlockLattice3D<T, DESCRIPTOR>(nx, ny, nz, dynamics));
  lattice->periodicity().toggle(0, true);
  lattice->periodicity().toggle(1, true);
  lattice->toggleInternalStatistics(false);
  return lattice;
}

void runToSteadyState(plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice, T tau) {
  // About 15 decay times of the slowest mode, (nz^2 / pi^2) / nu.
  const T nu = (tau - 0.5) / 3;
  const int steps = int(15 * nz * nz / (PI * PI) / nu);
  for (int i = 0; i < steps; i++) { lattice.collideAndStream(); }
}

} // namespace

// Couette flow: velocity boundaries at z = 0 and z = nz - 1 moving with
// -U/2 and +U/2 in x; the shear rate is U / (nz - 1) everywhere.
TEST(ShearRate, CouetteFlow) {
  for (bool darcy : {false, true}) {
    for (T tau : {1.0, 1.82}) {
      std::unique_ptr<plb::MultiBlockLattice3D<T, DESCRIPTOR>> lattice = channel(tau, darcy);
      const plb::Box3D bottom(0, nx - 1, 0, ny - 1, 0, 0), top(0, nx - 1, 0, ny - 1, nz - 1, nz - 1);
      std::unique_ptr<plb::OnLatticeBoundaryCondition3D<T, DESCRIPTOR>> boundary(
          plb::createLocalBoundaryCondition3D<T, DESCRIPTOR>());
      boundary->addVelocityBoundary2N(bottom, *lattice);
      boundary->addVelocityBoundary2P(top, *lattice);
      const T U = 0.02;
      plb::initializeAtEquilibrium(*lattice, lattice->getBoundingBox(), (T)1., plb::Array<T, 3>(0., 0., 0.));
      plb::setBoundaryVelocity(*lattice, bottom, plb::Array<T, 3>(-U / 2, 0., 0.));
      plb::setBoundaryVelocity(*lattice, top, plb::Array<T, 3>(U / 2, 0., 0.));
      lattice->initialize();
      runToSteadyState(*lattice, tau);

      const T gammaDot = U / T(nz - 1);
      const T error =
          largestRelativeError(*lattice, [gammaDot](T) { return gammaDot; }, [](T z) { return z >= 2 && z <= nz - 3; });
      EXPECT_LT(error, 1e-3) << "tau " << tau << (darcy ? " (Guo-Darcy)" : " (Guo)");
    }
  }
}

// Body-force driven Poiseuille flow between bounce-back walls at z = 0 and
// z = nz - 1 (walls half-way to the first fluid node): u = g / (2 nu) (z - z0)
// (z1 - z), shear rate g / nu |z - zc|. Checked away from the walls and from
// the centre plane, where it vanishes.
TEST(ShearRate, PoiseuilleFlow) {
  for (bool darcy : {false, true}) {
    for (T tau : {1.0, 1.82}) {
      std::unique_ptr<plb::MultiBlockLattice3D<T, DESCRIPTOR>> lattice = channel(tau, darcy);
      plb::defineDynamics(*lattice, plb::Box3D(0, nx - 1, 0, ny - 1, 0, 0), new plb::BounceBack<T, DESCRIPTOR>(1.));
      plb::defineDynamics(*lattice, plb::Box3D(0, nx - 1, 0, ny - 1, nz - 1, nz - 1),
                          new plb::BounceBack<T, DESCRIPTOR>(1.));
      const T nu = (tau - 0.5) / 3;
      const T halfWidth = T(nz - 2) / 2;
      const T g = 0.02 * 2 * nu / (halfWidth * halfWidth); // peak velocity 0.02
      plb::initializeAtEquilibrium(*lattice, lattice->getBoundingBox(), (T)1., plb::Array<T, 3>(0., 0., 0.));
      plb::setExternalVector(*lattice, lattice->getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                             plb::Array<T, 3>(g, 0., 0.));
      lattice->initialize();
      runToSteadyState(*lattice, tau);

      const T zc = T(nz - 1) / 2;
      const T error = largestRelativeError(
          *lattice, [g, nu, zc](T z) { return g / nu * std::fabs(z - zc); },
          [zc](T z) { return z >= 3 && z <= nz - 4 && std::fabs(z - zc) >= 1; });
      EXPECT_LT(error, 1e-3) << "tau " << tau << (darcy ? " (Guo-Darcy)" : " (Guo)");
      // Walls have no shear rate.
      for (plb::plint bid : lattice->getLocalInfo().getBlocks()) {
        plb::SmartBulk3D bulk(lattice->getMultiBlockManagement(), bid);
        const plb::Box3D local = bulk.toLocal(bulk.getBulk());
        plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice->getComponent(bid);
        for (plb::plint z = local.z0; z <= local.z1; z++) {
          const plb::plint zAbsolute = z + block.getLocation().z;
          if (zAbsolute == 0 || zAbsolute == nz - 1) {
            EXPECT_EQ(hemo::shearRateLattice(block.get(local.x0, local.y0, z)), 0.);
          }
        }
      }
    }
  }
}

TEST(ShearRate, SiUnitsDivideByTheTimeStep) {
  plb::GuoExternalForceBGKdynamics<T, DESCRIPTOR> dynamics(1. / 1.5);
  plb::Cell<T, DESCRIPTOR> cell(&dynamics);
  cell.specifyStatisticsStatus(false);
  for (int i = 0; i < 19; i++) { cell[i] = 1e-4 * (i % 5) - 2e-4 * (i % 3); }
  const T saved = hemo::param::dt;
  hemo::param::dt = 2.5e-7;
  EXPECT_DOUBLE_EQ(hemo::shearRate(cell), hemo::shearRateLattice(cell) / 2.5e-7);
  hemo::param::dt = saved;
}
