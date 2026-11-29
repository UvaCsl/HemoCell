#include "gtest/gtest.h"
#include "pipeflow_setup.h"
#include "porousDynamics.h"

#include <functional>
#include <memory>
#include <string>
#include <vector>

// The Guo-Darcy dynamics with zero resistance everywhere (no porous medium)
// do the arithmetic of the Guo dynamics: the pipeflow case with cells ends in
// the same state to round-off (plan, decision D12: compilers that contract
// multiply-adds into FMAs, as GCC does by default, may round the two code
// paths differently; built with -ffp-contract=off they agree bit for bit).
// A checkpoint restores the lattice exactly. Run on 1 and 2 ranks (unit,
// unit_mpi).

using namespace pipeflow_test;

namespace {

plb::Dynamics<T, DESCRIPTOR> * guoDarcy() {
  return new hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR>(1.0 / hemo::param::tau);
}

plb::Dynamics<T, DESCRIPTOR> * guo() {
  return new plb::GuoExternalForceBGKdynamics<T, DESCRIPTOR>(1.0 / hemo::param::tau);
}

// Identifier of the dynamics of the bulk nodes that are not walls, on all
// local blocks; -1 if they differ.
int fluidDynamicsId(hemo::HemoCell & hemocell) {
  int id = 0;
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *hemocell.lattice;
  for (plb::plint bid : lattice.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(lattice.getMultiBlockManagement(), bid);
    const plb::Box3D box = bulk.toLocal(bulk.getBulk());
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    for (plb::plint x = box.x0; x <= box.x1; x++) {
      for (plb::plint y = box.y0; y <= box.y1; y++) {
        for (plb::plint z = box.z0; z <= box.z1; z++) {
          const plb::Dynamics<T, DESCRIPTOR> & dynamics = block.get(x, y, z).getDynamics();
          if (dynamics.isBoundary()) { continue; }
          if (id == 0) {
            id = dynamics.getId();
          } else if (dynamics.getId() != id) {
            return -1;
          }
        }
      }
    }
  }
  return id;
}

State run(std::function<plb::Dynamics<T, DESCRIPTOR> *()> dynamics, unsigned int steps) {
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(pipeflowConfig(), 0, args, hemo::HemoCell::MPIHandle::External);
  PipeflowSetup setup;
  setup.backgroundDynamics = dynamics;
  setupPipeflow(hemocell, setup);
  {
    std::unique_ptr<plb::Dynamics<T, DESCRIPTOR>> expected(dynamics());
    EXPECT_EQ(fluidDynamicsId(hemocell), expected->getId());
  }
  hemocell.loadParticles();
  setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                    setup.drivingForce);
  iterate(hemocell, setup, steps);
  return captureState(hemocell);
}

} // namespace

// WP0 task 3 and V5 of the plan, with the tolerances of D12 (measured in WP0
// with differently contracted builds after 200 to 2000 steps: positions 2e-14,
// velocities 5e-11, forces 2e-8 of their scale; an error in the arithmetic
// gives 1e-3 or more). Identities and the resistance must agree exactly.
TEST(PorousDynamics, ZeroResistancePipeflowMatchesGuoToRoundOff) {
  const unsigned int steps = 300;
  const State reference = run(guo, steps);
  const State darcy = run(guoDarcy, steps);
  EXPECT_FALSE(reference.particles.empty());
  EXPECT_FALSE(reference.fluid.empty());
  ASSERT_EQ(reference.particles.size(), darcy.particles.size());
  ASSERT_EQ(reference.fluid.size(), darcy.fluid.size());

  const size_t p = State::particleValues;
  EXPECT_EQ(largestScaledDifference(reference.particles, darcy.particles, p, 12, 15), 0.);  // IDs and type
  EXPECT_LE(largestScaledDifference(reference.particles, darcy.particles, p, 3, 6), 1e-12); // positions
  EXPECT_LE(largestScaledDifference(reference.particles, darcy.particles, p, 0, 3), 1e-8);  // velocities
  EXPECT_LE(largestScaledDifference(reference.particles, darcy.particles, p, 6, 12), 1e-6); // forces

  const size_t f = State::fluidValues, q = DESCRIPTOR<T>::q;
  const size_t force = q + DESCRIPTOR<T>::ExternalField::forceBeginsAt;
  const size_t resistance = q + DESCRIPTOR<T>::ExternalField::resistanceBeginsAt;
  EXPECT_LE(largestScaledDifference(reference.fluid, darcy.fluid, f, 0, q), 1e-8);             // populations
  EXPECT_LE(largestScaledDifference(reference.fluid, darcy.fluid, f, force, force + 3), 1e-6); // force
  EXPECT_EQ(largestScaledDifference(reference.fluid, darcy.fluid, f, resistance, resistance + 1), 0.);
}

// WP1 acceptance of the plan: a run with the porous medium enabled (Guo-Darcy
// dynamics, the medium with an empty component, wall updates at every
// particle update) and no solid equals a run without it, to round-off (D12).
TEST(PorousDynamics, PorousMediumWithoutSolidMatchesNoPorousMediumToRoundOff) {
  auto runWith = [](bool porous) {
    char * args[] = {(char *)"test", NULL};
    const std::string config =
        porous ? hemo_test::testConfig(pipeflow_config,
                                       [](std::string & xml) {
                                         hemo_test::replaceOnce(xml, "</hemocell>",
                                                                "<porousMedium><component><name>fibrin</name>"
                                                                "<permeabilityLaw>davies</permeabilityLaw>"
                                                                "<fibreRadius>5e-8</fibreRadius></component>"
                                                                "</porousMedium></hemocell>");
                                       })
               : pipeflowConfig();
    hemo::HemoCell hemocell(config, 0, args, hemo::HemoCell::MPIHandle::External);
    PipeflowSetup setup;
    setupPipeflow(hemocell, setup);
    EXPECT_EQ(hemocell.cellfields->porousMedium != nullptr, porous);
    hemocell.loadParticles();
    setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(),
                      DESCRIPTOR<T>::ExternalField::forceBeginsAt, setup.drivingForce);
    iterate(hemocell, setup, 200);
    if (porous) { EXPECT_EQ(hemocell.porous().convertedNodes(), 0); }
    return captureState(hemocell);
  };
  const State without = runWith(false);
  const State with = runWith(true);
  ASSERT_EQ(without.particles.size(), with.particles.size());
  ASSERT_EQ(without.fluid.size(), with.fluid.size());
  const size_t p = State::particleValues;
  EXPECT_EQ(largestScaledDifference(without.particles, with.particles, p, 12, 15), 0.);
  EXPECT_LE(largestScaledDifference(without.particles, with.particles, p, 3, 6), 1e-12);
  EXPECT_LE(largestScaledDifference(without.particles, with.particles, p, 0, 3), 1e-8);
  EXPECT_LE(largestScaledDifference(without.particles, with.particles, p, 6, 12), 1e-6);
  const size_t f = State::fluidValues, q = DESCRIPTOR<T>::q;
  EXPECT_LE(largestScaledDifference(without.fluid, with.fluid, f, 0, q), 1e-8);
}

// A checkpoint brings back the lattice exactly, the resistance and the
// Guo-Darcy dynamics included, also into a lattice created with other
// dynamics. (Continuing from a restart is not bit-identical with continuing
// the original run, with any dynamics: the particles come back in another
// storage order, which changes the summation order of force spreading.)
TEST(PorousDynamics, CheckpointRestoresResistanceAndDynamics) {
  char * args[] = {(char *)"test", NULL};
  std::string checkpointFile;
  State saved;
  {
    hemo::HemoCell hemocell(pipeflowConfig(), 0, args, hemo::HemoCell::MPIHandle::External);
    PipeflowSetup setup;
    setup.backgroundDynamics = guoDarcy;
    setupPipeflow(hemocell, setup);
    hemocell.loadParticles();
    // A porous slab across the pipe (alpha survives the force reset of iterate()).
    const plb::Box3D box = hemocell.lattice->getBoundingBox();
    const plb::plint x = (box.x0 + box.x1) / 2;
    plb::setExternalScalar(*hemocell.lattice, plb::Box3D(x, x + 2, box.y0, box.y1, box.z0, box.z1),
                           DESCRIPTOR<T>::ExternalField::resistanceBeginsAt, (T)0.5);
    setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(),
                      DESCRIPTOR<T>::ExternalField::forceBeginsAt, setup.drivingForce);
    iterate(hemocell, setup, 20);
    hemocell.saveCheckPoint();
    checkpointFile = hemo::global.checkpointDirectory + "checkpoint.xml";
    saved = captureState(hemocell);
  }
  std::vector<char> path(checkpointFile.begin(), checkpointFile.end());
  path.push_back('\0');
  hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
  PipeflowSetup setup;
  setup.backgroundDynamics = guo;
  setupPipeflow(hemocell, setup);
  hemocell.loadCheckPoint();
  const int guoDarcyId = hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR>(1.).getId();
  EXPECT_EQ(fluidDynamicsId(hemocell), guoDarcyId);
  const State restored = captureState(hemocell);
  EXPECT_EQ(firstDifference(saved.fluid, restored.fluid), -1);
  // The slab is there and the run goes on.
  T largestResistance = 0;
  for (size_t i = DESCRIPTOR<T>::q + DESCRIPTOR<T>::ExternalField::resistanceBeginsAt; i < restored.fluid.size();
       i += DESCRIPTOR<T>::q + DESCRIPTOR<T>::ExternalField::numScalars) {
    largestResistance = std::max(largestResistance, restored.fluid[i]);
  }
  double global = largestResistance;
  plb::global::mpi().reduceAndBcast(global, MPI_MAX);
  EXPECT_EQ(global, 0.5);
  iterate(hemocell, setup, 10);
  EXPECT_EQ(hemocell.iter, 30u);
}
