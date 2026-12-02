#include "gtest/gtest.h"
#include "integration/porous_setup.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

// Validation of the porous medium (V1 to V9 of
// doc/plans/thrombus_porosity_scalars_plan.md, section 6), fluid only, at
// tau = 1 and at the tau of the production parameters (1.82). Run on 1 and 2
// ranks (validation, validation_mpi). V5 is
// PorousDynamics.ZeroResistancePipeflowMatchesGuoToRoundOff.

using namespace porous_test;

namespace {

const double pi = 3.14159265358979323846;

ChannelOptions forTau(T tau) {
  ChannelOptions options;
  options.dt = tau == 1 ? -1 : 1e-7; // 1e-7 s: tau 1.82 with dx 0.5 um, nu 1.1e-6 m^2/s
  options.porous = "<wallResistance>1e4</wallResistance>";
  return options;
}

char * args[] = {(char *)"test", NULL};

// cosh(a) / cosh(b) for a, b >= 0, without overflow.
double coshRatio(double a, double b) {
  return std::exp(a - b) * (1 + std::exp(-2 * a)) / (1 + std::exp(-2 * b));
}

// |(1 - alpha/2) / (1 + alpha/2)|, the per-step factor of the implicit drag in uniform flow.
double dragFactor(double alpha) {
  return std::fabs((1 - alpha / 2) / (1 + alpha / 2));
}

// Steps for a mode decaying by `factor` per step to reach `fraction` (>= 1 step).
int stepsToDecay(double factor, double fraction) {
  if (factor <= 0) { return 1; }
  return int(std::ceil(std::log(fraction) / std::log(factor)));
}

bool allFinite(const std::vector<double> & values) {
  for (double v : values) {
    if (!std::isfinite(v)) { return false; }
  }
  return true;
}

// ---------------------------------------------------------------- V1

struct UniformResult {
  double recurrenceError; // largest relative deviation from u_{n+1} = (u_n (1 - alpha/2) + g) / (1 + alpha/2), 50 steps
  double darcyError;      // relative error of the steady velocity against g / alpha
};

UniformResult uniformDrag(T tau, T alpha) {
  // 8^3 nodes: with 2 ranks the blocks must be wider than the envelope (2).
  const Channel box = {8, 8, 8, false};
  hemo::HemoCell hemocell(channelConfig(forTau(tau)), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, box);
  const int medium = addResistanceComponent(hemocell, "medium", alpha);
  hemocell.porous().setSolidFraction(medium, hemocell.lattice->getBoundingBox(), 1.);
  const T g = 1e-6;
  setBodyForce(hemocell, g);
  UniformResult result = {0, 0};
  double expected = (g / 2) / (1 + alpha / 2); // at rest
  const int checked = 50;
  for (int step = 0; step <= checked; step++) {
    const double u = velocityProfile(hemocell, box)[0];
    result.recurrenceError = std::max(result.recurrenceError, std::fabs(u - expected) / std::fabs(expected));
    expected = (expected * (1 - alpha / 2) + g) / (1 + alpha / 2);
    stepFluid(hemocell, 1);
  }
  stepFluid(hemocell, std::max(0, stepsToDecay(dragFactor(alpha), 1e-13) - checked));
  result.darcyError = std::fabs(velocityProfile(hemocell, box)[0] - g / alpha) / (g / alpha);
  return result;
}

// ---------------------------------------------------------------- V2

struct BrinkmanResult {
  double delta; // Brinkman length sqrt(nu / alpha) [nodes]
  double error; // L2 error of the profile, relative
  // Relative error against g / alpha at the centre (the two middle planes,
  // 11 nodes from the walls), where the solution is g / alpha.
  double darcyError;
  bool finite;
};

// Channel between bounce-back walls at z = 0.5 and nz - 1.5, uniform
// resistance, body acceleration g: u(z) = (g/alpha) [1 - cosh((z - zc)/delta) / cosh(h/delta)].
BrinkmanResult brinkmanChannel(T tau, T alpha) {
  const Channel channel = {4, 4, 24, true};
  hemo::HemoCell hemocell(channelConfig(forTau(tau)), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, channel);
  const int medium = addResistanceComponent(hemocell, "medium", alpha);
  hemocell.porous().setSolidFraction(medium, hemocell.lattice->getBoundingBox(), 1.);
  const double nu = hemo::param::nu_lbm, delta = std::sqrt(nu / alpha);
  const double h = (channel.nz - 2) / 2., zc = (channel.nz - 1) / 2.;
  auto shape = [&](double z) { return (1 - coshRatio(std::fabs(z - zc) / delta, h / delta)) / alpha; };
  const double g = 1e-3 / shape(zc); // peak velocity 1e-3
  setBodyForce(hemocell, g);
  // Slowest decaying mode: the drag plus the lowest diffusive mode, and the
  // oscillating mode of the implicit drag for alpha > 2.
  const double slow = 1 / (alpha + nu * pi * pi / (4 * h * h));
  const int steps = int(25 * slow) + stepsToDecay(dragFactor(alpha), 1e-12) + 100;
  stepFluid(hemocell, steps);
  const std::vector<double> u = velocityProfile(hemocell, channel);
  BrinkmanResult result = {delta, 0, 0, allFinite(u)};
  double squared = 0, norm = 0;
  for (plb::plint z = 1; z <= channel.nz - 2; z++) {
    const double exact = g * shape(z);
    squared += (u[z] - exact) * (u[z] - exact);
    norm += exact * exact;
    // Near the walls the profile misses boundary layers thinner than a node
    // (bounce-back and viscosity give the first node a deficit of about
    // nu / alpha, and BGK a kinetic layer of a few nodes at tau 1.82); the
    // centre must have the Darcy velocity.
    if (std::fabs(z - zc) < 1 && std::fabs(exact - g / alpha) <= 1e-12 * g / alpha) {
      result.darcyError = std::max(result.darcyError, std::fabs(u[z] - g / alpha) / (g / alpha));
    }
  }
  result.error = std::sqrt(squared / norm);
  return result;
}

// ---------------------------------------------------------------- V6

struct StepResult {
  bool finite;
  bool bounded;            // largest |u| in the plug never exceeds its value at the step
  double densityDeviation; // largest |rho - 1| after the step
  double densityBound;     // 2 u0 / c_s (stopping the flow) + 3 g L (the steady pressure head)
  double remaining;        // largest |u| in the plug after the observed steps, relative to the peak before
};

// A running channel flow (resistance 1e-3 everywhere) whose cross-section is
// closed at x = 3, 4 by a plug of resistance alpha (or, with `pending`, by an
// impermeable plug held back from conversion: resistance maximumResistance).
StepResult stepChange(T tau, T alpha, bool pending, int observedSteps = 400) {
  const Channel channel = {8, 4, 24, true};
  hemo::HemoCell hemocell(channelConfig(forTau(tau)), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, channel);
  hemo::PorousMedium & porous = hemocell.porous();
  const int base = addResistanceComponent(hemocell, "base", 1e-3);
  const int plug = pending ? porous.addComponent("plug", new hemo::ImpermeableLaw(1.))
                           : addResistanceComponent(hemocell, "plug", alpha);
  porous.setSolidFraction(base, hemocell.lattice->getBoundingBox(), 1.);
  const double nu = hemo::param::nu_lbm, h = (channel.nz - 2) / 2.;
  const double g = 1e-3 * 2 * nu / (h * h); // peak velocity about 1e-3
  setBodyForce(hemocell, g);
  stepFluid(hemocell, int(25 / (1e-3 + nu * pi * pi / (4 * h * h))));

  const std::vector<double> before = velocityProfile(hemocell, channel);
  const double u0 = *std::max_element(before.begin(), before.end());
  const plb::Box3D slab(3, 4, 0, channel.ny - 1, 1, channel.nz - 2);
  porous.setSolidFraction(plug, slab, 1.);
  auto largestInPlug = [&]() {
    double largest = 0;
    bool finite = true;
    forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint x, plb::plint, plb::plint z) {
      plb::Array<T, 3> u;
      cell.computeVelocity(u);
      for (int d = 0; d < 3; d++) { finite = finite && std::isfinite(u[d]); }
      if (x >= 3 && x <= 4 && z >= 1 && z <= channel.nz - 2) {
        largest = std::max(largest, std::sqrt(double(u[0] * u[0] + u[1] * u[1] + u[2] * u[2])));
      }
    });
    double values[2] = {largest, finite ? 0. : 1.};
    MPI_Allreduce(MPI_IN_PLACE, values, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return std::make_pair(values[0], values[1] == 0);
  };
  StepResult result = {true, true, 0, 2 * u0 * std::sqrt(3.) + 3 * g * channel.nx, 0};
  // Not step by step: the oscillating mode of the implicit drag (alpha > 2)
  // and the pressure waves of the sudden stop, which come back through the
  // periodic channel, make |u| in the plug go up and down while it decays.
  const double atStep = largestInPlug().first;
  double previous = atStep;
  for (int step = 0; step < observedSteps; step++) {
    stepFluid(hemocell, 1);
    const std::pair<double, bool> now = largestInPlug();
    result.finite = result.finite && now.second;
    if (now.first > atStep * (1 + 1e-10)) { result.bounded = false; }
    previous = now.first;
    result.densityDeviation = std::max(result.densityDeviation, largestDensityDeviation(hemocell));
  }
  result.remaining = previous / u0;
  return result;
}

} // namespace

// V1 through the porous medium (the raw dynamics are checked in
// PorousDynamics.UniformDragFollowsTheImplicitUpdateAndReachesDarcyVelocity).
TEST(PorousValidation, V1UniformDrag) {
  for (T tau : {1.0, 1.82}) {
    for (T alpha : {1e-3, 1.0, 1e3}) {
      const UniformResult r = uniformDrag(tau, alpha);
      EXPECT_LT(r.recurrenceError, 1e-10) << "tau " << tau << " alpha " << alpha;
      EXPECT_LT(r.darcyError, 1e-10) << "tau " << tau << " alpha " << alpha;
    }
  }
}

// V2: Brinkman channel, resolved boundary layers (delta 3 and 6 nodes). The
// 2 % holds at tau = 1; at the production tau the error is recorded, as the
// plan asks: BGK with bounce-back puts the wall at a tau-dependent position
// (the slip grows with 16 tau^2 - 16 tau + 1, 25 times larger at 1.82 than at
// 1), which matters most for boundary layers of a few nodes.
TEST(PorousValidation, V2BrinkmanChannel) {
  for (T tau : {1.0, 1.82}) {
    const T nu = (tau - 0.5) / 3;
    for (T delta : {3.0, 6.0}) {
      const BrinkmanResult r = brinkmanChannel(tau, nu / (delta * delta));
      EXPECT_TRUE(r.finite);
      if (tau == 1) { EXPECT_LT(r.error, 0.02) << "tau " << tau << " delta " << delta; }
      if (plb::global::mpi().isMainProcessor()) {
        std::printf("V2 tau %.2f delta %.1f nodes: L2 error %.2e\n", tau, delta, r.error);
      }
    }
  }
}

// V3: half porous, half free channel; two-layer Brinkman-Stokes solution
// with continuous velocity and shear stress at the interface. Asserted at
// tau = 1, recorded at the production tau (BGK wall position, see V2).
TEST(PorousValidation, V3TwoLayerChannel) {
  const Channel channel = {4, 4, 24, true};
  for (T tau : {1.0, 1.82}) {
    hemo::HemoCell hemocell(channelConfig(forTau(tau)), 0, args, hemo::HemoCell::MPIHandle::External);
    setupChannel(hemocell, channel);
    const double nu = hemo::param::nu_lbm, delta = 3, alpha = nu / (delta * delta);
    const int medium = addResistanceComponent(hemocell, "medium", alpha);
    const plb::plint k = 11; // porous nodes z = 1 .. k, free k + 1 .. nz - 2
    hemocell.porous().setSolidFraction(medium, plb::Box3D(0, channel.nx - 1, 0, channel.ny - 1, 1, k), 1.);
    // s = z - 0.5: walls at s = 0 and H, interface at s = k.
    const double H = channel.nz - 2, si = k, g = 1e-6;
    const double U = g / alpha, ch = std::cosh(si / delta), sh = std::sinh(si / delta), d = si - H;
    const double B = (g / (2 * nu) * d * d - U * d * sh / delta - U * (1 - ch)) / (sh - d * ch / delta);
    const double C = -U * sh / delta + B * ch / delta + g / nu * d;
    auto exact = [&](double s) {
      return s <= si ? U * (1 - std::cosh(s / delta)) + B * std::sinh(s / delta)
                     : -g / (2 * nu) * (s - H) * (s - H) + C * (s - H);
    };
    setBodyForce(hemocell, g);
    stepFluid(hemocell, int(25 * H * H / (pi * pi * nu)));
    const std::vector<double> u = velocityProfile(hemocell, channel);
    double flow = 0, exactFlow = 0, largest = 0, peak = 0;
    for (plb::plint z = 1; z <= channel.nz - 2; z++) {
      flow += u[z];
      exactFlow += exact(z - 0.5);
      largest = std::max(largest, std::fabs(u[z] - exact(z - 0.5)));
      peak = std::max(peak, std::fabs(exact(z - 0.5)));
    }
    EXPECT_TRUE(allFinite(u));
    if (tau == 1) {
      EXPECT_LT(std::fabs(flow - exactFlow) / exactFlow, 0.03) << "tau " << tau;
      EXPECT_LT(largest / peak, 0.03) << "tau " << tau;
    }
    if (plb::global::mpi().isMainProcessor()) {
      std::printf("V3 tau %.2f: flow rate error %.2e, largest profile error %.2e of the peak\n", tau,
                  std::fabs(flow - exactFlow) / exactFlow, largest / peak);
    }
  }
}

// V4: Poiseuille flow between slabs (periodic in z, slab at z = 0..2): drag
// nodes just below the wall resistance, the same slabs as clot walls, and
// geometry walls.
TEST(PorousValidation, V4SlabsDragClotAndGeometryWalls) {
  const Channel channel = {4, 4, 23, false};
  const plb::Box3D slab(0, channel.nx - 1, 0, channel.ny - 1, 0, 2);
  for (T tau : {1.0, 1.82}) {
    std::vector<double> profile[3];
    std::vector<double> lattice[3];
    double peak = 0;
    for (int way = 0; way < 3; way++) { // 0 drag, 1 clot walls, 2 geometry walls
      ChannelOptions options = forTau(tau);
      options.porous = "<wallResistance>1000</wallResistance>";
      hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
      setupChannel(hemocell, channel);
      hemo::PorousMedium & porous = hemocell.porous();
      if (way == 0) {
        porous.setSolidFraction(addResistanceComponent(hemocell, "drag", 0.99 * porous.wallResistance()), slab, 1.);
      } else if (way == 1) {
        porous.setSolidFraction(porous.addComponent("plug", new hemo::ImpermeableLaw(1.)), slab, 1.);
        porous.updateWalls();
        EXPECT_EQ(porous.convertedNodes(), channel.nx * channel.ny * 3);
      } else {
        plb::defineDynamics(*hemocell.lattice, slab, new plb::BounceBack<T, DESCRIPTOR>(1.));
      }
      const double nu = hemo::param::nu_lbm, W = 20;
      const double g = 1e-3 * 8 * nu / (W * W);
      setBodyForce(hemocell, g);
      stepFluid(hemocell, int(25 * W * W / (pi * pi * nu)));
      profile[way] = velocityProfile(hemocell, channel);
      lattice[way] = gatherLattice(hemocell, channel);
      peak = *std::max_element(profile[way].begin(), profile[way].end());
    }
    // Clot walls and geometry walls: the same flow, bit for bit (both are bounce-back).
    EXPECT_TRUE(lattice[1] == lattice[2]) << "tau " << tau;
    // Inside the drag slab the fluid nearly stops.
    double inSlab = 0;
    for (plb::plint z = 0; z <= 2; z++) { inSlab = std::max(inSlab, std::fabs(profile[0][z])); }
    EXPECT_LT(inSlab / peak, 2 / 1000.) << "tau " << tau;
    // Effective width of the drag slabs from Q ~ W^3; the change at conversion
    // must not exceed a half-node shift of each wall.
    double flow[3] = {0, 0, 0};
    for (int way = 0; way < 3; way++) {
      for (plb::plint z = 3; z < channel.nz; z++) { flow[way] += profile[way][z]; }
    }
    const double width = 20 * std::cbrt(flow[0] / flow[2]);
    // At most a half-node shift of each wall: asserted at tau = 1; at the
    // production tau the shift is recorded (BGK wall position, see V2).
    if (tau == 1) { EXPECT_LE(std::fabs(width - 20), 1.) << "tau " << tau; }
    if (plb::global::mpi().isMainProcessor()) {
      std::printf("V4 tau %.2f: drag-slab walls shifted by %+.3f nodes each; flow rate changes by %+.2f %% at "
                  "conversion; largest velocity in the drag slab %.1e of the peak\n",
                  tau, (width - 20) / 2, 100 * (flow[1] / flow[0] - 1), inSlab / peak);
    }
  }
}

// V6: step change of the resistance in a running flow, up to the wall
// resistance, and pending nodes held back from conversion (maximumResistance).
// The plan asks for a monotone decrease of |u| in the porous region; that holds
// in uniform flow (V1), but here waves and the oscillating mode of the drag
// make it go up and down, so the check is that it never exceeds its value at
// the step (no amplification), with the density within its bound.
TEST(PorousValidation, V6StepChangeOfResistance) {
  for (T tau : {1.0, 1.82}) {
    for (T alpha : {1e-3, 1.0, 1e3}) {
      const StepResult r = stepChange(tau, alpha, false);
      EXPECT_TRUE(r.finite) << "tau " << tau << " alpha " << alpha;
      EXPECT_TRUE(r.bounded) << "tau " << tau << " alpha " << alpha;
      EXPECT_LT(r.densityDeviation, r.densityBound) << "tau " << tau << " alpha " << alpha;
    }
    const StepResult r = stepChange(tau, 0, true);
    EXPECT_TRUE(r.finite) << "tau " << tau << " pending";
    EXPECT_TRUE(r.bounded) << "tau " << tau << " pending";
    EXPECT_LT(r.densityDeviation, r.densityBound) << "tau " << tau << " pending";
  }
}

// V7: a porous block across block boundaries: the same fields with one block
// and with 2 x 2 blocks (on 2 ranks also across ranks), bit for bit.
TEST(PorousValidation, V7PorousBlockAcrossBlockBoundaries) {
  const Channel channel = {8, 8, 12, true};
  std::vector<double> result[2];
  for (int layout = 0; layout < 2; layout++) {
    ChannelOptions options = forTau(1.82);
    options.blocks[0] = layout ? 2 : 1;
    options.blocks[1] = layout ? 2 : 1;
    options.blocks[2] = 1;
    hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    setupChannel(hemocell, channel);
    const int medium = addResistanceComponent(hemocell, "medium", 5.);
    hemocell.porous().setSolidFraction(medium, [](plb::plint x, plb::plint y, plb::plint z) {
      return x >= 2 && x <= 5 && y >= 3 && y <= 4 && z >= 3 && z <= 8 ? 0.2 + 0.1 * (x - 2) : 0.;
    });
    setBodyForce(hemocell, 2e-6);
    stepFluid(hemocell, 300);
    result[layout] = gatherLattice(hemocell, channel);
  }
  EXPECT_TRUE(result[0] == result[1]);
}

// V8: the solid fraction of a block of nodes across a block boundary and the
// periodic boundary is raised past the wall resistance in a running flow.
TEST(PorousValidation, V8ConversionInARunningFlow) {
  const Channel channel = {8, 6, 12, true};
  auto inBlock = [](plb::plint x, plb::plint y, plb::plint z) {
    return x >= 3 && x <= 4 && (y == 5 || y == 0) && z >= 4 && z <= 6;
  };
  const plb::plint blockNodes = 2 * 2 * 3;
  std::vector<double> final[2];
  std::string checkpointFile;
  for (int layout = 0; layout < 2; layout++) {
    ChannelOptions options = forTau(1.82);
    options.porous = "<wallResistance>1000</wallResistance><wallUpdateEvery>5</wallUpdateEvery>";
    options.blocks[0] = layout ? 2 : 1;
    options.blocks[1] = 1;
    options.blocks[2] = 1;
    hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    setupChannel(hemocell, channel);
    hemocell.enableBoundaryParticles(5., 0.5, 5); // so that the wall-repulsion list is kept
    hemo::PorousMedium & porous = hemocell.porous();
    const int dense = addResistanceComponent(hemocell, "dense", 2000.); // 2 alpha_wall at phi = 1
    const T g = 2e-6;
    auto run = [&](int steps) {
      for (int i = 0; i < steps; i++) {
        hemocell.iterate();
        setBodyForce(hemocell, g);
      }
    };
    setBodyForce(hemocell, g);
    porous.setSolidFraction(dense,
                            [&](plb::plint x, plb::plint y, plb::plint z) { return inBlock(x, y, z) ? 0.25 : 0.; });
    run(402); // iterations 0..401, about 17 viscous times: nearly steady, below the wall resistance
    EXPECT_EQ(porous.convertedNodes(), 0);
    porous.setSolidFraction(dense,
                            [&](plb::plint x, plb::plint y, plb::plint z) { return inBlock(x, y, z) ? 1. : 0.; });
    run(1); // 402
    if (layout == 1) {
      hemocell.saveCheckPoint(); // with pending nodes
      checkpointFile = hemo::global.checkpointDirectory + "checkpoint.xml";
    }
    run(2); // 403, 404
    EXPECT_EQ(porous.convertedNodes(), 0);
    // The fastest the converting nodes move just before the conversion.
    double moving = 0;
    forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint x, plb::plint y, plb::plint z) {
      plb::Array<T, 3> u;
      cell.computeVelocity(u);
      if (inBlock(x, y, z)) { moving = std::max(moving, std::sqrt(double(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]))); }
    });
    MPI_Allreduce(MPI_IN_PLACE, &moving, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    const double before = largestDensityDeviation(hemocell);
    run(1); // 405: wall update
    EXPECT_EQ(porous.convertedNodes(), blockNodes);
    double after = 0;
    for (int i = 0; i < 20; i++) {
      run(1);
      after = std::max(after, largestDensityDeviation(hemocell));
    }
    EXPECT_LE(after, before + 2 * moving * std::sqrt(3.) + 1e-12);

    // Bounce-back on exactly the flagged nodes in bulk and envelope of every
    // block, and the wall-repulsion lists equal to ones built from scratch.
    std::map<plb::plint, std::vector<plb::Dot3D>> kept;
    for (plb::plint bid : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
      kept[bid] = hemocell.cellfields->immersedParticles->getComponent(bid).boundaryParticles;
    }
    hemocell.cellfields->populateBoundaryParticles(); // collective
    for (plb::plint bid : porous.clotWall().getLocalInfo().getBlocks()) {
      plb::BlockLattice3D<T, DESCRIPTOR> & block = hemocell.lattice->getComponent(bid);
      const plb::ScalarField3D<int> & flags = porous.clotWall().getComponent(bid);
      const plb::Dot3D at = block.getLocation();
      for (plb::plint x = 0; x < block.getNx(); x++) {
        for (plb::plint y = 0; y < block.getNy(); y++) {
          for (plb::plint z = 0; z < block.getNz(); z++) {
            const plb::plint ax = ((x + at.x) % 8 + 8) % 8, ay = ((y + at.y) % 6 + 6) % 6, az = z + at.z;
            EXPECT_EQ(flags.get(x, y, z) == 1, inBlock(ax, ay, az));
            if (az > 0 && az < 11) { EXPECT_EQ(block.get(x, y, z).getDynamics().isBoundary(), inBlock(ax, ay, az)); }
          }
        }
      }
      EXPECT_TRUE(kept[bid] == hemocell.cellfields->immersedParticles->getComponent(bid).boundaryParticles);
    }
    // A later decrease of the solid fraction leaves the walls.
    porous.setSolidFraction(dense, hemocell.lattice->getBoundingBox(), 0.);
    run(10);
    plb::plint walls = 0;
    forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint x, plb::plint y, plb::plint z) {
      if (inBlock(x, y, z) && cell.getDynamics().isBoundary()) { walls++; }
    });
    plb::global::mpi().reduceAndBcast(walls, MPI_SUM);
    EXPECT_EQ(walls, blockNodes);
    final[layout] = gatherLattice(hemocell, channel);
  }
  // The same populations with one block and with two.
  EXPECT_TRUE(final[0] == final[1]);

  // Restart from the checkpoint with pending nodes: the conversion happens at
  // iteration 405 again and the run ends as the uninterrupted one (fluid
  // only: the same code path, bit for bit).
  std::vector<char> path(checkpointFile.begin(), checkpointFile.end());
  path.push_back('\0');
  hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, channel);
  hemocell.enableBoundaryParticles(5., 0.5, 5);
  addResistanceComponent(hemocell, "dense", 2000.);
  hemocell.loadCheckPoint();
  ASSERT_EQ(hemocell.iter, 403u);
  hemo::PorousMedium & porous = hemocell.porous();
  auto run = [&](int steps) {
    for (int i = 0; i < steps; i++) {
      hemocell.iterate();
      setBodyForce(hemocell, 2e-6);
    }
  };
  run(2);
  EXPECT_EQ(porous.convertedNodes(), 0);
  run(21);
  EXPECT_EQ(porous.convertedNodes(), blockNodes);
  porous.setSolidFraction(porous.component("dense"), hemocell.lattice->getBoundingBox(), 0.);
  run(10);
  EXPECT_TRUE(gatherLattice(hemocell, channel) == final[1]);
}

// V9: V1, V2 and V6 for resistances from the explicit limit 2 up to 1e4; the
// largest for which all pass is PorousMedium::validatedWallResistance.
TEST(PorousValidation, V9ResistanceSweep) {
  if (plb::global::mpi().isMainProcessor()) {
    std::printf("V9  tau  alpha    V1 Darcy err  V2 delta  V2 L2 err  V2 Darcy err  V6 |u| left  V6 drho/bound\n");
  }
  for (T tau : {1.0, 1.82}) {
    for (T alpha : {2., 10., 1e2, 1e3, 1e4}) {
      const UniformResult v1 = uniformDrag(tau, alpha);
      const BrinkmanResult v2 = brinkmanChannel(tau, alpha);
      const StepResult v6 = stepChange(tau, alpha, false, 300);
      if (plb::global::mpi().isMainProcessor()) {
        std::printf("V9  %.2f %7.0e   %.1e       %.3f     %.1e    %.1e       %.1e      %.2f\n", tau, alpha,
                    v1.darcyError, v2.delta, v2.error, v2.darcyError, v6.remaining,
                    v6.densityDeviation / v6.densityBound);
      }
      if (alpha > hemo::PorousMedium::validatedWallResistance) { continue; }
      EXPECT_LT(v1.recurrenceError, 1e-10) << "tau " << tau << " alpha " << alpha;
      EXPECT_LT(v1.darcyError, 1e-10) << "tau " << tau << " alpha " << alpha;
      EXPECT_TRUE(v2.finite) << "tau " << tau << " alpha " << alpha;
      // Unresolved boundary layers (delta < 3 nodes): the Darcy velocity at the
      // centre (exact at tau = 1; at 1.82 the kinetic layer of BGK, decaying by
      // 1 - 1/tau per node from the walls, leaves up to 2e-6 at alpha = 10; a
      // wrong drag balance shows at 1e-3 or more).
      EXPECT_LT(v2.darcyError, 1e-4) << "tau " << tau << " alpha " << alpha;
      EXPECT_TRUE(v6.finite) << "tau " << tau << " alpha " << alpha;
      EXPECT_TRUE(v6.bounded) << "tau " << tau << " alpha " << alpha;
      EXPECT_LT(v6.densityDeviation, v6.densityBound) << "tau " << tau << " alpha " << alpha;
    }
  }
}
