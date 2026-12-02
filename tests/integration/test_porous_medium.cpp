#include "gtest/gtest.h"
#include "porous_setup.h"
#include "pipeflow_setup.h"
#include "error.h"

#include <hdf5.h>
#include <hdf5_hl.h>

#include <cmath>
#include <limits>
#include <set>
#include <string>
#include <vector>

// The porous medium (helper/porousMedium.h): configuration, resistance,
// conversion into clot walls, checkpoints and output. Run on 1 and 2 ranks
// (unit, unit_mpi). The validations of the flow are in tests/validation/porous.

using namespace porous_test;

namespace {

const Channel smallChannel = {6, 4, 10, true};

// The error message of setting up a channel with these options, "" if none.
std::string setupError(const ChannelOptions & options) {
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  try {
    hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    setupChannel(hemocell, smallChannel);
  } catch (const hemo::FatalError & e) { return e.what(); }
  return "";
}

// The resistance stored in the lattice at every local node (bulk and envelope) agrees with the solid fractions.
void expectResistanceMatchesSolidFractions(hemo::HemoCell & hemocell) {
  hemo::PorousMedium & porous = hemocell.porous();
  const int n = porous.numberOfComponents();
  for (plb::plint bid : hemocell.lattice->getLocalInfo().getBlocks()) {
    plb::BlockLattice3D<T, DESCRIPTOR> & block = hemocell.lattice->getComponent(bid);
    std::vector<T> phi(n);
    for (plb::plint x = 0; x < block.getNx(); x++) {
      for (plb::plint y = 0; y < block.getNy(); y++) {
        for (plb::plint z = 0; z < block.getNz(); z++) {
          plb::Cell<T, DESCRIPTOR> & cell = block.get(x, y, z);
          for (int c = 0; c < n; c++) { phi[c] = porous.solidFraction(c).getComponent(bid).get(x, y, z); }
          const T expected = cell.getDynamics().isBoundary()
                                 ? 0
                                 : std::min(porous.resistance(phi.data()), hemo::PorousMedium::maximumResistance);
          ASSERT_EQ(*cell.getExternal(DESCRIPTOR<T>::ExternalField::resistanceBeginsAt), expected)
              << "block " << bid << " node " << x << " " << y << " " << z;
        }
      }
    }
  }
}

} // namespace

TEST(PorousMedium, CreatedFromTheConfiguration) {
  ChannelOptions options;
  options.porous = "<wallResistance>500</wallResistance><wallUpdateEvery>4</wallUpdateEvery>"
                   "<protectCells>0</protectCells>"
                   "<component><name>platelet</name><permeabilityLaw>kozenyCarman</permeabilityLaw>"
                   "<diameter>2e-6</diameter><bindsPlatelets>1</bindsPlatelets></component>"
                   "<component><name>fibrin</name><permeabilityLaw>davies</permeabilityLaw>"
                   "<fibreRadius>5e-8</fibreRadius></component>";
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  hemo::PorousMedium & porous = hemocell.porous();
  EXPECT_EQ(porous.wallResistance(), 500.);
  EXPECT_EQ(porous.wallUpdateEvery(), 4);
  EXPECT_FALSE(porous.protectCells());
  ASSERT_EQ(porous.numberOfComponents(), 2);
  EXPECT_EQ(porous.component("fibrin"), 1);
  EXPECT_TRUE(porous.bindsPlatelets(porous.component("platelet")));
  EXPECT_FALSE(porous.bindsPlatelets(porous.component("fibrin")));
  EXPECT_EQ(porous.componentRecord(), "platelet:kozenyCarman,fibrin:davies");
  const int guoDarcy = hemo::GuoDarcyBGKdynamics<T, DESCRIPTOR>(1.).getId();
  EXPECT_EQ(hemocell.lattice->getBackgroundDynamics().getId(), guoDarcy);
}

TEST(PorousMedium, DefaultsAndTheWallUpdateInterval) {
  ChannelOptions options;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  EXPECT_EQ(hemocell.porous().wallResistance(), hemo::PorousMedium::defaultWallResistance);
  EXPECT_TRUE(hemocell.porous().protectCells());
  EXPECT_EQ(hemocell.porous().wallUpdateEvery(), 0); // until the first iteration
  hemocell.iterate();
  EXPECT_EQ(hemocell.porous().wallUpdateEvery(), 1); // the particle velocity update interval
}

TEST(PorousMedium, InvalidSettingsAreFatal) {
  ChannelOptions options;
  options.porous = "<wallResistance>1e5</wallResistance>";
  EXPECT_NE(setupError(options).find("at most"), std::string::npos) << setupError(options);
  options.porous = "<wallResistance>0</wallResistance>";
  EXPECT_NE(setupError(options).find("wallResistance must be positive"), std::string::npos);
  options.porous = "<wallUpdateEvery>0</wallUpdateEvery>";
  EXPECT_NE(setupError(options).find("at least 1"), std::string::npos);
  options.porous = "<wallResistence>100</wallResistence>";
  EXPECT_NE(setupError(options).find("unknown element <wallResistence>"), std::string::npos);
  options.porous = "<component><name>a</name><permeabilityLaw>davies</permeabilityLaw><fibreRadius>1e-7</fibreRadius>"
                   "</component><component><name>a</name><permeabilityLaw>davies</permeabilityLaw>"
                   "<fibreRadius>1e-7</fibreRadius></component>";
  EXPECT_NE(setupError(options).find("already a component named a"), std::string::npos);
  options.porous = "<component><name>a b</name><permeabilityLaw>davies</permeabilityLaw><fibreRadius>1e-7"
                   "</fibreRadius></component>";
  EXPECT_NE(setupError(options).find("letters, digits"), std::string::npos);
}

TEST(PorousMedium, NeedsGuoDarcyDynamics) {
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  hemo::HemoCell hemocell(channelConfig(ChannelOptions()), 0, args, hemo::HemoCell::MPIHandle::External);
  hemo::param::lbm_base_parameters(*hemocell.cfg);
  hemocell.initializeLattice(plb::defaultMultiBlockPolicy3D().getMultiBlockManagement(6, 4, 10, 2),
                             new plb::GuoExternalForceBGKdynamics<T, DESCRIPTOR>(1. / hemo::param::tau));
  try {
    hemocell.initializeCellfield();
    ADD_FAILURE() << "accepted Guo dynamics";
  } catch (const hemo::FatalError & e) {
    EXPECT_NE(std::string(e.what()).find("GuoDarcyBGKdynamics"), std::string::npos) << e.what();
  }
}

TEST(PorousMedium, ResistanceFollowsTheSolidFractions) {
  ChannelOptions options;
  options.porous = "<component><name>fibrin</name><permeabilityLaw>davies</permeabilityLaw>"
                   "<fibreRadius>5e-8</fibreRadius></component>"
                   "<component><name>plug</name><permeabilityLaw>impermeable</permeabilityLaw>"
                   "<referenceSolidFraction>0.5</referenceSolidFraction></component>";
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  hemo::PorousMedium & porous = hemocell.porous();
  const int fibrin = porous.component("fibrin"), plug = porous.component("plug");
  // The whole field from a function, then a box that reaches beyond the
  // domain in x (clipped, not wrapped) and into the bottom wall.
  porous.setSolidFraction(fibrin, [](plb::plint x, plb::plint, plb::plint z) { return x == 1 && z == 5 ? 0.3 : 0.; });
  porous.setSolidFraction(fibrin, plb::Box3D(4, 7, 0, 3, 0, 3), 0.1);
  porous.setSolidFraction(plug, plb::Box3D(2, 2, 1, 1, 6, 6), 0.5);
  expectResistanceMatchesSolidFractions(hemocell);

  // Spot values: alpha = nu dt / K.
  const T alpha = nuDt() * hemo::DaviesPermeability(5e-8).inversePermeability(0.3);
  forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint x, plb::plint y, plb::plint z) {
    const T stored = *cell.getExternal(DESCRIPTOR<T>::ExternalField::resistanceBeginsAt);
    if (x == 1 && z == 5) { EXPECT_DOUBLE_EQ(stored, alpha); }
    if (x == 2 && y == 1 && z == 6) { EXPECT_EQ(stored, hemo::PorousMedium::maximumResistance); }
    if (z == 0) { EXPECT_EQ(stored, 0.); } // wall
  });

  // Solid volume: the fibrin box above the wall (x 4, 5; y 0..3; z 1..3) at
  // 0.1 plus the four nodes at x = 1, z = 5 at 0.3.
  const T dx3 = hemo::param::dx * hemo::param::dx * hemo::param::dx;
  EXPECT_NEAR(porous.totalSolidVolume(fibrin), (2 * 4 * 3 * 0.1 + 4 * 0.3) * dx3, 1e-12 * dx3);

  hemo::FatalErrorsThrow guard;
  EXPECT_THROW(porous.setSolidFraction(fibrin, plb::Box3D(0, 0, 0, 0, 1, 1), 1.5), hemo::FatalError);
  EXPECT_THROW(porous.component("platelet"), hemo::FatalError);
}

TEST(PorousMedium, DenseNodesBecomeClotWalls) {
  ChannelOptions options;
  options.porous = "<wallResistance>100</wallResistance>";
  options.blocks[0] = 2;
  options.blocks[1] = 1;
  options.blocks[2] = 1;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  hemo::PorousMedium & porous = hemocell.porous();
  const int dense = addResistanceComponent(hemocell, "dense", 200); // twice alpha_wall at phi = 1
  // Straddles the block boundary at x = 3 and the periodic boundary in y.
  const plb::Box3D box(2, 3, 0, 0, 4, 5);
  porous.setSolidFraction(dense, plb::Box3D(2, 3, 0, 0, 4, 5), 1.);
  porous.setSolidFraction(dense, plb::Box3D(4, 4, 0, 0, 4, 4), 0.49); // alpha 98: stays a drag node
  porous.updateWalls();
  EXPECT_EQ(porous.convertedNodes(), 4);
  EXPECT_EQ(porous.pendingNodes(), 0);

  // Bounce-back on exactly the flagged nodes, in bulk and envelope of every block, with resistance 0.
  plb::MultiScalarField3D<int> & walls = porous.clotWall();
  for (plb::plint bid : walls.getLocalInfo().getBlocks()) {
    plb::BlockLattice3D<T, DESCRIPTOR> & block = hemocell.lattice->getComponent(bid);
    const plb::ScalarField3D<int> & flags = walls.getComponent(bid);
    const plb::Dot3D at = block.getLocation();
    for (plb::plint x = 0; x < block.getNx(); x++) {
      for (plb::plint y = 0; y < block.getNy(); y++) {
        for (plb::plint z = 0; z < block.getNz(); z++) {
          const plb::plint ax = ((x + at.x) % 6 + 6) % 6, ay = ((y + at.y) % 4 + 4) % 4, az = z + at.z;
          const bool inBox = ax >= 2 && ax <= 3 && ay == 0 && az >= 4 && az <= 5;
          EXPECT_EQ(flags.get(x, y, z) == 1, inBox) << ax << " " << ay << " " << az;
          // Not the geometry walls: Palabos fills only the first envelope
          // layer of the lattice when the periodicity is set after
          // initializeCellfield(), so the second keeps the background dynamics.
          if (az <= 0 || az >= 9) { continue; }
          EXPECT_EQ(block.get(x, y, z).getDynamics().isBoundary(), inBox) << ax << " " << ay << " " << az;
          if (inBox) {
            EXPECT_EQ(*block.get(x, y, z).getExternal(DESCRIPTOR<T>::ExternalField::resistanceBeginsAt), 0.);
          }
        }
      }
    }
  }
  // Clot walls stay when the solid fraction drops; the drag node keeps its resistance.
  porous.setSolidFraction(dense, box, 0.);
  porous.updateWalls();
  EXPECT_EQ(porous.convertedNodes(), 4);
  forEachBulkNode(hemocell, [&](plb::Cell<T, DESCRIPTOR> & cell, plb::plint x, plb::plint y, plb::plint z) {
    if (x >= 2 && x <= 3 && y == 0 && z >= 4 && z <= 5) { EXPECT_TRUE(cell.getDynamics().isBoundary()); }
    if (x == 4 && y == 0 && z == 4) {
      EXPECT_FALSE(cell.getDynamics().isBoundary());
      EXPECT_NEAR(*cell.getExternal(DESCRIPTOR<T>::ExternalField::resistanceBeginsAt), 98., 1e-12);
    }
  });
  expectResistanceMatchesSolidFractions(hemocell);
}

TEST(PorousMedium, WallUpdatesRunInIterate) {
  ChannelOptions options;
  options.porous = "<wallResistance>100</wallResistance><wallUpdateEvery>3</wallUpdateEvery>";
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  const int dense = addResistanceComponent(hemocell, "dense", 200);
  hemocell.iterate(); // iteration 0: a wall update, nothing to convert
  hemocell.porous().setSolidFraction(dense, plb::Box3D(1, 1, 1, 1, 5, 5), 1.);
  hemocell.iterate(); // 1
  hemocell.iterate(); // 2
  EXPECT_EQ(hemocell.porous().convertedNodes(), 0);
  hemocell.iterate(); // 3: wall update
  EXPECT_EQ(hemocell.porous().convertedNodes(), 1);
}

TEST(PorousMedium, WallUpdateIntervalMustFitTheParticleUpdates) {
  ChannelOptions options;
  options.porous = "<wallUpdateEvery>3</wallUpdateEvery>";
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  hemocell.setParticleVelocityUpdateTimeScaleSeparation(2);
  try {
    hemocell.iterate();
    ADD_FAILURE() << "accepted";
  } catch (const hemo::FatalError & e) {
    EXPECT_NE(std::string(e.what()).find("not a multiple"), std::string::npos) << e.what();
  }
}

// protectCells: nodes that hold a cell vertex stay pending (pipeflow with cells).
TEST(PorousMedium, CellVerticesKeepNodesPending) {
  for (bool protect : {true, false}) {
    char * args[] = {(char *)"test", NULL};
    const std::string config = hemo_test::testConfig(pipeflow_test::pipeflow_config, [protect](std::string & xml) {
      hemo_test::replaceOnce(xml, "</hemocell>",
                             std::string("<porousMedium><protectCells>") + (protect ? "1" : "0") +
                                 "</protectCells></porousMedium></hemocell>");
    });
    hemo::HemoCell hemocell(config, 0, args, hemo::HemoCell::MPIHandle::External);
    pipeflow_test::PipeflowSetup setup;
    pipeflow_test::setupPipeflow(hemocell, setup);
    hemocell.loadParticles();
    hemocell.iterate(); // synchronised particle envelopes
    hemo::PorousMedium & porous = hemocell.porous();
    const int plug = porous.addComponent("plug", new hemo::ImpermeableLaw(1.));
    const plb::Box3D box = hemocell.lattice->getBoundingBox();
    porous.setSolidFraction(plug, box, 1.);

    // Fluid nodes that hold a vertex, on all ranks.
    plb::plint occupied = 0, fluid = 0;
    for (plb::plint bid : hemocell.lattice->getLocalInfo().getBlocks()) {
      hemo::HemoCellParticleField & particles = hemocell.cellfields->immersedParticles->getComponent(bid);
      plb::SmartBulk3D bulk(hemocell.lattice->getMultiBlockManagement(), bid);
      const plb::Box3D local = bulk.toLocal(bulk.getBulk());
      plb::BlockLattice3D<T, DESCRIPTOR> & block = hemocell.lattice->getComponent(bid);
      for (plb::plint x = local.x0; x <= local.x1; x++) {
        for (plb::plint y = local.y0; y <= local.y1; y++) {
          for (plb::plint z = local.z0; z <= local.z1; z++) {
            if (block.get(x, y, z).getDynamics().isBoundary()) { continue; }
            fluid++;
            if (particles.particlesAtNode(x, y, z) > 0) { occupied++; }
          }
        }
      }
    }
    plb::global::mpi().reduceAndBcast(occupied, MPI_SUM);
    plb::global::mpi().reduceAndBcast(fluid, MPI_SUM);
    ASSERT_GT(occupied, 0);
    porous.updateWalls();
    EXPECT_EQ(porous.pendingNodes(), protect ? occupied : 0);
    EXPECT_EQ(porous.convertedNodes(), protect ? fluid - occupied : fluid);
  }
}

TEST(PorousMedium, CheckpointRestoresFieldsAndWalls) {
  ChannelOptions options;
  options.dt = 1e-7;
  options.porous = "<wallResistance>100</wallResistance>"
                   "<component><name>fibrin</name><permeabilityLaw>davies</permeabilityLaw>"
                   "<fibreRadius>5e-8</fibreRadius></component>";
  char * args[] = {(char *)"test", NULL};
  std::string checkpointFile;
  std::vector<double> saved, continued;
  {
    hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    setupChannel(hemocell, smallChannel);
    hemo::PorousMedium & porous = hemocell.porous();
    const int dense = addResistanceComponent(hemocell, "dense", 200);
    porous.setSolidFraction(porous.component("fibrin"), plb::Box3D(0, 5, 0, 3, 3, 4), 0.05);
    porous.setSolidFraction(dense, plb::Box3D(1, 2, 1, 2, 6, 6), 1.);
    porous.updateWalls();
    setBodyForce(hemocell, 1e-6);
    stepFluid(hemocell, 20);
    hemocell.saveCheckPoint();
    checkpointFile = hemo::global.checkpointDirectory + "checkpoint.xml";
    saved = gatherLattice(hemocell, smallChannel);
    stepFluid(hemocell, 10);
    continued = gatherLattice(hemocell, smallChannel);
    ASSERT_FALSE(continued == saved); // the flow develops
  }
  std::vector<char> path(checkpointFile.begin(), checkpointFile.end());
  path.push_back('\0');
  {
    hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
    setupChannel(hemocell, smallChannel);
    addResistanceComponent(hemocell, "dense", 200);
    hemocell.loadCheckPoint();
    EXPECT_TRUE(gatherLattice(hemocell, smallChannel) == saved);
    expectResistanceMatchesSolidFractions(hemocell);
    plb::plint walls = 0;
    forEachBulkNode(hemocell, [&walls](plb::Cell<T, DESCRIPTOR> & cell, plb::plint, plb::plint, plb::plint z) {
      if (z != 0 && z != 9 && cell.getDynamics().isBoundary()) { walls++; }
    });
    plb::global::mpi().reduceAndBcast(walls, MPI_SUM);
    EXPECT_EQ(walls, 4);
    // The fluid is local, so the continuation is the same code path: exact.
    stepFluid(hemocell, 10);
    EXPECT_TRUE(gatherLattice(hemocell, smallChannel) == continued);
  }
  // Another set of components is refused.
  hemo::FatalErrorsThrow guard;
  hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  try {
    hemocell.loadCheckPoint();
    ADD_FAILURE() << "accepted";
  } catch (const hemo::FatalError & e) {
    EXPECT_NE(std::string(e.what()).find("components"), std::string::npos) << e.what();
  }
}

TEST(PorousMedium, OutputHasSolidFractionPermeabilityAndClotWalls) {
  ChannelOptions options;
  options.porous = "<wallResistance>100</wallResistance>"
                   "<component><name>fibrin</name><permeabilityLaw>davies</permeabilityLaw>"
                   "<fibreRadius>5e-8</fibreRadius></component>";
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  setupChannel(hemocell, smallChannel);
  hemo::PorousMedium & porous = hemocell.porous();
  const int fibrin = porous.component("fibrin");
  const int dense = addResistanceComponent(hemocell, "dense", 200);
  porous.setSolidFraction(fibrin, plb::Box3D(0, 5, 0, 3, 2, 2), 0.1);
  porous.setSolidFraction(dense, plb::Box3D(0, 5, 0, 3, 7, 7), 1.);
  porous.updateWalls();
  hemocell.setFluidOutputs({hemo::OUTPUT_SOLID_FRACTION, hemo::OUTPUT_PERMEABILITY, hemo::OUTPUT_CLOT_WALL});
  hemocell.writeOutput();
  plb::global::mpi().barrier();

  const T permeability = 1 / hemo::DaviesPermeability(5e-8).inversePermeability(0.1);
  const std::string step = "000000000000";
  for (plb::plint bid : hemocell.lattice->getLocalInfo().getBlocks()) {
    const std::string file = plb::global::directories().getOutputDir() + "/hdf5/" + step + "/Fluid." + step + ".p." +
                             std::to_string(bid) + ".h5";
    hid_t h5 = H5Fopen(file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    ASSERT_GE(h5, 0) << file;
    plb::SmartBulk3D bulk(hemocell.lattice->getMultiBlockManagement(), bid);
    const plb::Box3D box = bulk.getBulk();
    const size_t nodes = box.getNx() * box.getNy() * box.getNz();
    std::vector<float> phi(nodes), dense(nodes), k(nodes), clot(nodes);
    ASSERT_GE(H5LTread_dataset_float(h5, "SolidFraction_fibrin", phi.data()), 0);
    ASSERT_GE(H5LTread_dataset_float(h5, "SolidFraction_dense", dense.data()), 0);
    ASSERT_GE(H5LTread_dataset_float(h5, "Permeability", k.data()), 0);
    ASSERT_GE(H5LTread_dataset_float(h5, "ClotWall", clot.data()), 0);
    H5Fclose(h5);
    size_t i = 0; // (z, y, x) order
    for (plb::plint z = box.z0; z <= box.z1; z++) {
      for (plb::plint y = box.y0; y <= box.y1; y++) {
        for (plb::plint x = box.x0; x <= box.x1; x++, i++) {
          EXPECT_EQ(phi[i], z == 2 ? 0.1f : 0.f);
          EXPECT_EQ(clot[i], z == 7 ? 1.f : 0.f);
          if (z == 0 || z == 7 || z == 9) {
            EXPECT_EQ(k[i], 0.f); // walls
          } else if (z == 2) {
            EXPECT_FLOAT_EQ(k[i], float(permeability));
          } else {
            EXPECT_EQ(k[i], std::numeric_limits<float>::infinity());
          }
        }
      }
    }
  }
}
