#include "gtest/gtest.h"
#include "integration/reaction_setup.h"
#include "shearRate.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

// Validation of the reaction rules in flow (R3 and the flow part of R4 of
// doc/plans/thrombus_porosity_scalars_plan.md, section 6), fluid only. Run on
// 1 and 2 ranks (validation, validation_mpi).

using namespace reaction_test;

namespace {

char * args[] = {(char *)"test", NULL};

const double pi = 3.14159265358979323846;

// cosh(a) / cosh(b) for a, b >= 0, without overflow.
double coshRatio(double a, double b) {
  return std::exp(a - b) * (1 + std::exp(-2 * a)) / (1 + std::exp(-2 * b));
}

void iterate(hemo::HemoCell & hemocell, int steps, T force) {
  for (int i = 0; i < steps; i++) {
    hemocell.iterate();
    porous_test::setBodyForce(hemocell, force);
  }
}

} // namespace

// R3: Poiseuille flow between walls at z = 0.5 and nz - 1.5 (shear rate
// g / nu |z - zc|); a deposition with a shear-rate window acts in exactly the
// planes whose shear rate is inside it, and hemo::shearRate() is within 1 % of
// the analytic value in the bulk. At tau = 1 and at the production tau (1.82).
TEST(ReactionValidation, ShearWindowSelectsTheNodes) {
  const Channel channel = {4, 4, 22, true};
  for (T dt : {T(-1), T(1e-7)}) {
    SCOPED_TRACE(dt);
    Options options;
    options.dt = dt;
    options.porous = linearComponent("fibrin", 1);
    options.scalarsSection = false;
    options.reactions = "<stepEvery>1</stepEvery>";
    hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, channel);
    const T nu = hemo::param::nu_lbm, h = (channel.nz - 2) / 2., zc = (channel.nz - 1) / 2.;
    const T g = 0.02 * 2 * nu / (h * h); // peak velocity 0.02
    const T slope = g / nu;              // shear rate per node from the centre plane [1/iteration]
    porous_test::setBodyForce(hemocell, g);
    porous_test::stepFluid(hemocell, int(15 * channel.nz * channel.nz / (pi * pi) / nu));

    // Shear rates in the bulk (away from the walls and the centre plane).
    double largestError = 0;
    porous_test::forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint, plb::plint, plb::plint z) {
      if (z < 3 || z > channel.nz - 4 || std::fabs(z - zc) < 1) { return; }
      const double exact = slope * std::fabs(z - zc) / hemo::param::dt;
      largestError = std::max(largestError, std::fabs(hemo::shearRate(cell) - exact) / exact);
    });
    MPI_Allreduce(MPI_IN_PLACE, &largestError, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    EXPECT_LT(largestError, 0.01);

    // Window from 2 to 6 nodes' worth of shear: the planes at |z - zc| = 2.5 to 5.5.
    const T k = 0.1 / hemo::param::dt;
    hemo::ReactionSystem & reactions = hemocell.reactions();
    reactions.addRule(new hemo::DepositionRule(
        0, k, 1., hemo::ReactionGate(), hemo::ShearWindow(2 * slope / hemo::param::dt, 6 * slope / hemo::param::dt)));
    reactions.step();
    const std::vector<double> phi = gather(hemocell.porous().solidFraction(0), channel);
    const T once = hemo::param::dt * k;
    for (plb::plint x = 0; x < channel.nx; x++) {
      for (plb::plint y = 0; y < channel.ny; y++) {
        for (plb::plint z = 0; z < channel.nz; z++) {
          const double distance = std::fabs(z - zc);
          const bool open = z > 0 && z < channel.nz - 1 && distance >= 2 && distance <= 6;
          if (open) {
            EXPECT_DOUBLE_EQ(phi[index(channel, x, y, z)], once) << z;
          } else {
            EXPECT_EQ(phi[index(channel, x, y, z)], 0) << z;
          }
        }
      }
    }
    if (plb::global::mpi().isMainProcessor()) {
      std::printf("R3 tau %.2f: largest shear-rate error %.2e\n", 3 * nu + 0.5, largestError);
    }
  }
}

// R4, the flow: a developed channel flow in which fibrin then forms uniformly
// (no gate) up to phiMax, whose resistance gives a Brinkman length of 3 nodes.
// The flow rate falls monotonically from the Poiseuille value towards the
// Brinkman flow of V2 for the final solid fraction: profile within the 2 %
// (L2) of V2.
TEST(ReactionValidation, DepositionSlowsTheFlowToTheBrinkmanFlow) {
  const Channel channel = {4, 4, 24, true};
  const T phiMax = 0.2, kDtr = 0.05;
  const double nu = 1. / 6, delta = 3, alphaFinal = nu / (delta * delta);
  Options options;
  options.porous = linearComponent("fibrin", alphaFinal / phiMax);
  options.scalarsSection = false;
  options.reactions = "<stepEvery>1</stepEvery>";
  hemo::HemoCell hemocell(reactionConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, channel);

  const double h = (channel.nz - 2) / 2., zc = (channel.nz - 1) / 2.;
  auto shape = [&](double z) { return (1 - coshRatio(std::fabs(z - zc) / delta, h / delta)) / alphaFinal; };
  const double g = 1e-3 / shape(zc); // final peak velocity 1e-3
  porous_test::setBodyForce(hemocell, g);
  auto flowRate = [&]() {
    const std::vector<double> u = porous_test::velocityProfile(hemocell, channel);
    double q = 0;
    for (double v : u) { q += v; }
    return q;
  };
  // The free flow first (no rule yet): 15 decay times of its slowest mode.
  iterate(hemocell, int(15 * (2 * h) * (2 * h) / (pi * pi) / nu), g);
  const double free = flowRate();
  hemocell.reactions().addRule(new hemo::DepositionRule(0, kDtr / hemo::param::dt, phiMax));
  // 400 steps bring phi to phiMax (to 1e-9); then 25 times the slowest decay time of the flow.
  const double slow = 1 / (alphaFinal + nu * pi * pi / (4 * h * h));
  const int steps = 400 + int(25 * slow);
  double previous = free;
  bool monotonic = true;
  for (int done = 0; done < steps; done += 50) {
    iterate(hemocell, 50, g);
    const double q = flowRate();
    monotonic = monotonic && q <= previous;
    previous = q;
  }
  EXPECT_TRUE(monotonic);
  const std::vector<double> u = porous_test::velocityProfile(hemocell, channel);
  double squared = 0, norm = 0, q = 0, qExact = 0;
  for (plb::plint z = 1; z <= channel.nz - 2; z++) {
    const double exact = g * shape(z);
    squared += (u[z] - exact) * (u[z] - exact);
    norm += exact * exact;
    q += u[z];
    qExact += exact;
  }
  const double error = std::sqrt(squared / norm);
  EXPECT_LT(error, 0.02);
  if (plb::global::mpi().isMainProcessor()) {
    std::printf("R4 flow: free flow rate %.4e, final %.4e (Brinkman %.4e, %+.2f %%), L2 error %.2e\n", free, q, qExact,
                100 * (q - qExact) / qExact, error);
  }
}
