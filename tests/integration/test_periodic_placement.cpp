#include "gtest/gtest.h"
#include "pipeflow_setup.h"
#include "binding_setup.h"
#include "cellInfo.h"
#include "parallelism/mpiManager.h"

#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <set>
#include <string>
#include <vector>

// A cell whose centre lies in the domain but whose surface crosses a periodic
// boundary (here x = 0 of the pipeflow domain, periodic in x) is skipped and
// counted at load by default; with setPlaceCellsAcrossPeriodicBoundaries() it
// is placed as images on both sides and stays one complete cell while the
// simulation runs. Run on 1 and 2 ranks (unit, unit_mpi).

using namespace pipeflow_test;

namespace {

void copyFile(const std::string & from, const std::string & to) {
  std::ifstream in(from);
  std::ofstream out(to);
  out << in.rdbuf();
}

struct Options {
  bool placeImages = false;
  std::string rbcPositions; // contents of the .pos file of the RBCs (micrometres, degrees)
  T forceFactor = 1;        // times the pipeflow driving force
  T initialVelocity = 0;    // of the fluid along the pipe [lattice units]
  unsigned int steps = 20;
};

struct Result {
  long cellsAfterLoad = 0;
  T relativeVolumeError = -1; // max over cells at load (images assembled into one shape)
  long cellsAfterSteps = 0;
  long distinctCellsAfterSteps = 0; // distinct base cell IDs of the counted cells
  long homeImagesWithShiftedId = 0; // counted cells whose ID is not the base ID (centre crossed)
  T volumeErrorAfterSteps = -1;     // max relative deviation from the reference volume
  long skippedCrossing = 0;         // main rank
};

// Volume errors of the cells whose centre lies on this rank (relative to the
// reference volume), and their IDs.
void measureCells(hemo::HemoCell & hemocell, const std::string & type, T & maxError, std::vector<long> & ids) {
  hemo::CellInformationFunctionals::calculateCellVolume(&hemocell);
  hemo::CellInformationFunctionals::calculateCellPosition(&hemocell);
  const T reference = (*hemocell.cellfields)[type]->meshmetric->getVolume();
  T error = -1;
  std::vector<long> local;
  for (const auto & entry : hemo::CellInformationFunctionals::info_per_cell) {
    if (!entry.second.centerLocal) { continue; }
    error = std::max(error, std::fabs(entry.second.volume - reference) / reference);
    local.push_back(long(entry.first));
  }
  hemo::CellInformationFunctionals::clear_list();
  MPI_Allreduce(&error, &maxError, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  // Gather the IDs of all ranks.
  int count = local.size(), size = plb::global::mpi().getSize();
  std::vector<int> counts(size), offsets(size, 0);
  MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, MPI_COMM_WORLD);
  for (int r = 1; r < size; r++) { offsets[r] = offsets[r - 1] + counts[r - 1]; }
  ids.resize(offsets[size - 1] + counts[size - 1]);
  MPI_Allgatherv(local.data(), count, MPI_LONG, ids.data(), counts.data(), offsets.data(), MPI_LONG, MPI_COMM_WORLD);
}

Result run(const Options & options) {
  const std::string rbc = hemo_test::outputRoot() + "periodic_RBC";
  const std::string plt = hemo_test::outputRoot() + "periodic_PLT";
  if (plb::global::mpi().isMainProcessor()) {
    copyFile(std::string(rbc_name) + ".xml", rbc + ".xml");
    copyFile(std::string(plt_name) + ".xml", plt + ".xml");
    std::ofstream(rbc + ".pos") << options.rbcPositions;
    std::ofstream(plt + ".pos") << "0\n";
  }
  plb::global::mpi().barrier();

  Result result;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(pipeflowConfig(), 0, args, hemo::HemoCell::MPIHandle::External);
  PipeflowSetup setup;
  setupPipeflow(hemocell, setup, 0.5, rbc, plt);
  if (options.placeImages) { hemocell.setPlaceCellsAcrossPeriodicBoundaries(true); }
  if (options.initialVelocity != 0) { hemocell.latticeEquilibrium(1., {options.initialVelocity, 0., 0.}); }
  hemocell.loadParticles();
  result.skippedCrossing = (*hemocell.cellfields)[rbc]->cellsCrossingPeriodicBoundary;
  result.cellsAfterLoad = hemo::CellInformationFunctionals::getTotalNumberOfCells(&hemocell);
  std::vector<long> ids;
  measureCells(hemocell, rbc, result.relativeVolumeError, ids);

  for (int d = 0; d < 3; d++) { setup.drivingForce[d] *= options.forceFactor; }
  setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                    setup.drivingForce);
  iterate(hemocell, setup, options.steps);
  result.cellsAfterSteps = hemo::CellInformationFunctionals::getTotalNumberOfCells(&hemocell);
  measureCells(hemocell, rbc, result.volumeErrorAfterSteps, ids);
  std::set<long> bases;
  for (const long id : ids) {
    bases.insert(long(hemocell.cellfields->base_cell_id(id)));
    if (hemocell.cellfields->base_cell_id(id) != id) { result.homeImagesWithShiftedId++; }
  }
  result.distinctCellsAfterSteps = bases.size();
  return result;
}

} // namespace

// One RBC centred 0.5 um from the x = 0 face, on the pipe axis (13 um).
const char * oneCellAcrossTheBoundary = "1\n0.5 13 13 0 0 0\n";

TEST(CellLoading, CellAcrossPeriodicBoundaryIsSkippedAndCountedByDefault) {
  Options options;
  options.rbcPositions = oneCellAcrossTheBoundary;
  const Result result = run(options);
  EXPECT_EQ(result.cellsAfterLoad, 0);
  if (plb::global::mpi().isMainProcessor()) { EXPECT_EQ(result.skippedCrossing, 1); }
}

TEST(CellLoading, CellAcrossPeriodicBoundaryIsPlacedOnRequest) {
  Options options;
  options.placeImages = true;
  options.rbcPositions = oneCellAcrossTheBoundary;
  const Result result = run(options);
  EXPECT_EQ(result.cellsAfterLoad, 1);
  EXPECT_GE(result.relativeVolumeError, 0); // measured
  EXPECT_LT(result.relativeVolumeError, 1e-9);
  EXPECT_EQ(result.cellsAfterSteps, 1);
  EXPECT_EQ(result.skippedCrossing, 0);
}

// Cells that cross the periodic boundary and (on 2 ranks) the block boundary
// in the middle of the pipe while the simulation runs stay complete: one RBC
// 0.7 um before the x = L face, whose centre crosses it (its home image then
// carries a shifted ID), and one in the middle. The fluid starts at 0.02
// lattice units per step along the pipe and the driving force is raised
// tenfold, so that the cells move a few lattice nodes in 100 steps.
TEST(CellLoading, CellsCrossingPeriodicAndBlockBoundariesAreConserved) {
  Options options;
  options.placeImages = true;
  options.rbcPositions = "2\n50.8 13 13 0 0 0\n25.75 13 13 0 0 0\n";
  options.forceFactor = 10;
  options.initialVelocity = 0.02;
  options.steps = 100;
  const Result result = run(options);
  ASSERT_EQ(result.cellsAfterLoad, 2);
  EXPECT_EQ(result.cellsAfterSteps, 2);
  EXPECT_EQ(result.distinctCellsAfterSteps, 2);
  EXPECT_EQ(result.homeImagesWithShiftedId, 1); // the first cell crossed x = L
  EXPECT_LT(result.volumeErrorAfterSteps, 0.01);
}

// The whole-cell exchange of syncEnvelopes() sends one reply per partner rank
// and unpacks it once per overlap with that rank, each time shifted by the
// overlap's offset; receive() must leave the reply as it is. It shifted the
// reply itself, so the offsets added up.
TEST(ParticleTransfer, ShiftedReceiveLeavesTheMessageUnchanged) {
  const binding_test::Channel channel = {16, 16, 12, true};
  binding_test::Options options;
  options.noPorousMedium = true;
  options.binding_enabled = false;
  options.wallSites = false;
  options.plateletType = true; // a cell type, no cells
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(binding_test::bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const binding_test::BindingChannel setup = binding_test::setupBinding(hemocell, channel, options);
  hemocell.loadParticles();
  const std::vector<plb::plint> & blocks = hemocell.cellfields->immersedParticles->getLocalInfo().getBlocks();
  ASSERT_FALSE(blocks.empty());
  hemo::HemoCellParticleField & block = hemocell.cellfields->immersedParticles->getComponent(blocks[0]);
  const plb::Box3D & bulk = block.localDomain;
  const plb::Dot3D location = block.getLocation();
  // A vertex one node beyond the periodic boundary x = 0 seen from x = nx:
  // shifted by -nx it lands one node inside this block.
  hemo::HemoCellParticle::serializeValues_t sv =
      hemo::HemoCellParticle(
          hemo::Array<T, 3>({T(bulk.x0 + location.x + channel.nx + 1), T((bulk.y0 + bulk.y1) / 2 + location.y),
                             T((bulk.z0 + bulk.z1) / 2 + location.z)}),
          7, 0, 0)
          .sv;
  std::vector<hemo::NoInitChar> message(sizeof(sv));
  for (size_t i = 0; i < sizeof(sv); i++) { message[i].value = reinterpret_cast<const char *>(&sv)[i]; }
  const std::vector<hemo::NoInitChar> sent = message;
  const size_t before = block.particles.size();
  block.getDataTransfer().receive(bulk, message, plb::Dot3D(-channel.nx, 0, 0));
  EXPECT_EQ(std::memcmp(message.data(), sent.data(), message.size()), 0);
  ASSERT_EQ(block.particles.size(), before + 1);
  const hemo::HemoCellParticle & received = block.particles.back();
  EXPECT_EQ(received.sv.position[0], sv.position[0] - channel.nx);
  EXPECT_EQ(received.sv.position[1], sv.position[1]);
  // One crossing in -x: the ID of the image one domain length further on.
  EXPECT_EQ(received.sv.cellId, sv.cellId - plb::plint(hemocell.cellfields->number_of_cells));
  (void)setup;
}

// The consequence: in a channel periodic in x and y split into two blocks
// along x, the two blocks share overlaps with several offsets (along x,
// along y, both), and the vertices of a cell across the periodic boundary
// x = 0 that lie beyond the regular envelope (3 nodes) did not reach the
// other rank: the cell was deleted as broken at the first step. A red blood
// cell of cases/thrombus_channel, where it showed (as 5 of 232 cells on 2
// ranks); on 1 rank both blocks are local and the reply is not used.
TEST(ParticleTransfer, CellAcrossPeriodicBoundaryStaysCompleteOnTwoBlocks) {
  const binding_test::Channel channel = {64, 60, 24, true};
  binding_test::Options options;
  options.noPorousMedium = true;
  options.binding_enabled = false;
  options.wallSites = false;
  options.blocks[0] = 2;
  options.blocks[1] = 1;
  options.blocks[2] = 1;
  options.particleEnvelope = 25; // more than the diameter of a red blood cell
  options.reportDeletedCells = true;
  // [micrometre, degrees]; push_back: assigning a one-element list gives a
  // false -Warray-bounds with the sanitizers (GCC 13).
  options.rbcs.push_back(binding_test::Placement{30.8783072, 20.2545679, 6.0, -64.8789218, 68.3856305, 11.8743124});
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(binding_test::bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const binding_test::BindingChannel setup = binding_test::setupBinding(hemocell, channel, options);
  hemocell.loadParticles();
  ASSERT_EQ(hemo::CellInformationFunctionals::getTotalNumberOfCells(&hemocell), 1);
  binding_test::step(hemocell, setup, 10);
  EXPECT_EQ(hemo::CellInformationFunctionals::getTotalNumberOfCells(&hemocell), 1);
  // The cell, assembled from its images, has its reference volume.
  T volumeError = -1;
  std::vector<long> ids;
  measureCells(hemocell, setup.rbc, volumeError, ids);
  EXPECT_EQ(ids.size(), 1u);
  EXPECT_GE(volumeError, 0); // measured
  EXPECT_LT(volumeError, 0.01);
}
