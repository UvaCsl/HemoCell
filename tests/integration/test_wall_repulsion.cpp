#include "gtest/gtest.h"
#include "pipeflow_setup.h"
#include "binding_setup.h"

#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <vector>

using namespace pipeflow_test;

namespace {

// Largest |force_repulsion| of all particles, over all ranks.
T maxRepulsionForce(hemo::HemoCell & hemocell) {
  T localMax = 0;
  for (plint blockId : hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks()) {
    for (const hemo::HemoCellParticle & particle :
         hemocell.cellfields->immersedParticles->getComponent(blockId).particles) {
      const hemo::Array<T, 3> & f = particle.sv.force_repulsion;
      localMax = std::max(localMax, std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]));
    }
  }
  T globalMax = 0;
  MPI_Allreduce(&localMax, &globalMax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  return globalMax;
}

} // namespace

// Every block computes the repulsion of the particles it holds, envelope
// copies included, and spreads their forces into its lattice nodes, envelope
// included; the envelope nodes collide there and stream into the bulk. So a
// copy anywhere in the lattice block must get the repulsion its owner gets,
// or runs depend on the decomposition. Copies on the outermost envelope layer
// missed partners and wall nodes one layer further out, and the wall nodes of
// the lattice's outermost periodic envelope layer were not listed (the
// lattice communicates one layer per step). A channel of 2 x 2 blocks with
// platelets on the wall across block and periodic boundaries, one stacked
// on another, cell-cell and wall repulsion; pairs are summed in another order
// on another block, so the forces agree to round-off.
TEST(Repulsion, EnvelopeCopiesGetTheOwnersRepulsion) {
  static_assert(sizeof(T) == sizeof(double), "MPI_DOUBLE below assumes T == double");
  const binding_test::Channel channel = {24, 16, 12, true};
  binding_test::Options options;
  options.noPorousMedium = true;
  options.binding_enabled = false;
  options.wallSites = false;
  options.blocks[0] = 2;
  options.blocks[1] = 2;
  options.blocks[2] = 1;
  // Flat on the bottom wall [micrometre]: across the corner of four blocks
  // (x = 12, y = 8 nodes) with a second one on top, across the periodic
  // boundary x = 0, across the periodic boundary y = 0.
  options.platelets = {{6.0, 4.0, 1.093, 90, 0, 0},
                       {6.0, 4.0, 2.35, 90, 0, 0},
                       {0.3, 4.0, 1.093, 90, 0, 0},
                       {9.0, 0.2, 1.093, 90, 0, 0}};
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(binding_test::bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const binding_test::BindingChannel setup = binding_test::setupBinding(hemocell, channel, options);
  hemocell.setRepulsion(5.0, 0.5); // pN, um
  hemocell.enableBoundaryParticles(5.0, 0.7, 1);
  hemocell.loadParticles();
  binding_test::step(hemocell, setup, 20);

  // The update iterate() performs at the current positions.
  hemocell.cellfields->applyRepulsionForce();
  hemocell.cellfields->applyBoundaryRepulsionForce(false);

  // The owners' forces, from all ranks: base cell ID, vertex ID, force.
  hemo::HemoCellFields & fields = *hemocell.cellfields;
  std::vector<double> local;
  for (plint bid : fields.immersedParticles->getLocalInfo().getBlocks()) {
    hemo::HemoCellParticleField & block = fields.immersedParticles->getComponent(bid);
    for (const hemo::HemoCellParticle & p : block.particles) {
      if (!block.isContainedABS(p.sv.position, block.localDomain)) { continue; }
      local.insert(local.end(), {double(fields.base_cell_id(p.sv.cellId)), double(p.sv.vertexId),
                                 p.sv.force_repulsion[0], p.sv.force_repulsion[1], p.sv.force_repulsion[2]});
    }
  }
  const int size = plb::global::mpi().getSize();
  int count = int(local.size());
  std::vector<int> counts(size), offsets(size, 0);
  MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  for (int r = 1; r < size; r++) { offsets[r] = offsets[r - 1] + counts[r - 1]; }
  std::vector<double> all(offsets[size - 1] + counts[size - 1]);
  MPI_Allgatherv(local.data(), count, MPI_DOUBLE, all.data(), counts.data(), offsets.data(), MPI_DOUBLE,
                 MPI_COMM_WORLD);
  std::map<std::pair<plint, int>, hemo::Array<T, 3>> owner;
  T scale = 0;
  for (size_t i = 0; i < all.size(); i += 5) {
    owner[std::make_pair(plint(all[i]), int(all[i + 1]))] = {all[i + 2], all[i + 3], all[i + 4]};
    scale = std::max(scale, T(std::fabs(all[i + 2]) + std::fabs(all[i + 3]) + std::fabs(all[i + 4])));
  }
  ASSERT_EQ(owner.size(), 4u * size_t((*hemocell.cellfields)[setup.plt]->numVertex));
  ASSERT_GT(scale, 0.0);

  // Every copy whose nearest node lies in its lattice block (whose force
  // reaches the block's nodes) against its owner.
  plint copies = 0, withForce = 0, differing = 0;
  for (plint bid : fields.immersedParticles->getLocalInfo().getBlocks()) {
    hemo::HemoCellParticleField & block = fields.immersedParticles->getComponent(bid);
    const plb::Dot3D at = block.atomicLattice->getLocation();
    const plint n[3] = {block.atomicLattice->getNx(), block.atomicLattice->getNy(), block.atomicLattice->getNz()};
    for (const hemo::HemoCellParticle & p : block.particles) {
      if (block.isContainedABS(p.sv.position, block.localDomain)) { continue; }
      const plint node[3] = {hemo::nearestNode(p.sv.position[0] - at.x), hemo::nearestNode(p.sv.position[1] - at.y),
                             hemo::nearestNode(p.sv.position[2] - at.z)};
      if (node[0] < 0 || node[1] < 0 || node[2] < 0 || node[0] >= n[0] || node[1] >= n[1] || node[2] >= n[2]) {
        continue;
      }
      const auto it = owner.find(std::make_pair(plint(fields.base_cell_id(p.sv.cellId)), int(p.sv.vertexId)));
      ASSERT_NE(it, owner.end()) << "a copy without owner";
      copies++;
      const hemo::Array<T, 3> & f = p.sv.force_repulsion;
      if (f[0] != 0 || f[1] != 0 || f[2] != 0) { withForce++; }
      const T d = std::fabs(f[0] - it->second[0]) + std::fabs(f[1] - it->second[1]) + std::fabs(f[2] - it->second[2]);
      if (d > 1e-12 * scale) { differing++; }
    }
  }
  plb::global::mpi().reduceAndBcast(copies, MPI_SUM);
  plb::global::mpi().reduceAndBcast(withForce, MPI_SUM);
  plb::global::mpi().reduceAndBcast(differing, MPI_SUM);
  EXPECT_GT(copies, 200);
  EXPECT_GT(withForce, 50);
  EXPECT_EQ(differing, 0) << "of " << copies << " copies";
}

// Wall repulsion without cell-cell repulsion used to add to force_repulsion at
// every update without ever resetting it, so the wall force kept growing (and
// stayed applied after a vertex moved away from the wall).
TEST(Repulsion, WallRepulsionAloneDoesNotAccumulate) {
  static_assert(sizeof(T) == sizeof(double), "MPI_DOUBLE below assumes T == double");
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(pipeflowConfig(), 0, args, hemo::HemoCell::MPIHandle::External);
  PipeflowSetup setup;
  setupPipeflow(hemocell, setup, 0.0); // allow vertices next to the wall
  hemocell.loadParticles();

  const unsigned int interval = (*hemocell.cfg)["ibm"]["stepParticleEvery"].read<unsigned int>();
  hemocell.enableBoundaryParticles(5.0, 1.0, interval); // k 5 pN, cutoff 1 um
  ASSERT_FALSE(hemocell.repulsionEnabled);

  setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                    setup.drivingForce);
  iterate(hemocell, setup, 2 * interval); // includes wall-repulsion updates

  // The update iterate() performs, applied twice at the same positions: the
  // result must not depend on how often it was applied.
  hemocell.cellfields->applyBoundaryRepulsionForce(!hemocell.repulsionEnabled);
  const T once = maxRepulsionForce(hemocell);
  hemocell.cellfields->applyBoundaryRepulsionForce(!hemocell.repulsionEnabled);
  const T twice = maxRepulsionForce(hemocell);

  ASSERT_GT(once, 0.0); // some vertices are within the cutoff of the wall
  EXPECT_DOUBLE_EQ(twice, once);
}

#ifdef FORCE_LIMIT
// The repulsion constant is given in pN, and the repulsion force of a vertex
// (particle and wall repulsion together) is capped at FORCE_LIMIT: without
// the cap, k * r_c / d grows without bound as a vertex approaches.
TEST(Repulsion, ConstantInPicoNewtonAndForceCapped) {
  static_assert(sizeof(T) == sizeof(double), "MPI_DOUBLE below assumes T == double");
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(pipeflowConfig(), 0, args, hemo::HemoCell::MPIHandle::External);
  PipeflowSetup setup;
  setupPipeflow(hemocell, setup, 0.0); // allow vertices next to the wall
  hemocell.loadParticles();

  const unsigned int interval = (*hemocell.cfg)["ibm"]["stepParticleEvery"].read<unsigned int>();
  hemocell.setRepulsion(5.0, 0.5); // 5 pN, 0.5 um
  EXPECT_DOUBLE_EQ(hemocell.cellfields->repulsionConstant, 5.0e-12 / hemo::param::df);
  hemocell.setRepulsionTimeScaleSeperation(interval);
  hemocell.enableBoundaryParticles(1e6, 1.0, interval); // 1e6 pN: far above the cap within the cutoff
  EXPECT_DOUBLE_EQ(hemocell.cellfields->boundaryRepulsionConstant, 1e6 * 1e-12 / hemo::param::df);

  setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                    setup.drivingForce);
  iterate(hemocell, setup, 1); // the first step updates (and caps) the repulsion

  const T maxForce = maxRepulsionForce(hemocell);
  EXPECT_NEAR(maxForce, hemo::param::f_limit, 1e-12 * hemo::param::f_limit);
}
#endif
