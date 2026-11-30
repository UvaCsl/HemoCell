#include "gtest/gtest.h"
#include "scalar_setup.h"
#include "pipeflow_setup.h"
#include "error.h"

#include <hdf5.h>
#include <hdf5_hl.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

// The scalar transport (helper/scalarTransport.h): configuration, sources,
// walls and clot walls, conservation, decompositions, restarts and output
// (plan, section 6: S1, S5, S6, S7, S9). Run on 1 and 2 ranks (unit,
// unit_mpi). The accuracy of the scheme is validated in tests/validation/scalars.

using namespace scalar_test;

namespace {

/// The fatal error of setting up a small box with these scalars and stepping once, "" if none.
std::string setupError(const std::string & scalars, bool periodic = true) {
  Options options;
  options.scalars = scalars;
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  try {
    hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, Channel{8, 8, 8, !periodic});
    hemocell.scalars().step();
  } catch (const hemo::FatalError & e) { return e.what(); }
  return "";
}

/// Channel 32 x 16 x 12 with walls at z = 0 and 11 and a porous obstacle (resistance 1) in the middle, so that
/// the flow driven along x is three-dimensional.
const Channel obstacleChannel = {32, 16, 12, true};

std::string obstacleComponent() {
  std::ostringstream xml;
  xml.precision(17);
  // Resistance 1 at solid fraction 1, tau = 1 (nu dt = dx^2 / 6).
  xml << "<component><name>obstacle</name><permeabilityLaw>linear</permeabilityLaw><referencePermeability>"
      << 5e-7 * 5e-7 / 6 << "</referencePermeability><referenceSolidFraction>1</referenceSolidFraction></component>";
  return xml.str();
}

/// The obstacle channel at rest with a Gaussian of species 0 upstream of the obstacle.
void setupObstacleChannel(hemo::HemoCell & hemocell) {
  porous_test::setupChannel(hemocell, obstacleChannel);
  hemo::PorousMedium & porous = hemocell.porous();
  porous.setSolidFraction(porous.component("obstacle"), plb::Box3D(14, 18, 5, 10, 3, 8), 1.);
  hemocell.scalars().setConcentration(0, [](plb::plint x, plb::plint y, plb::plint z) {
    return std::exp(-((x - 8.) * (x - 8.) + (y - 7.5) * (y - 7.5) + (z - 5.5) * (z - 5.5)) / 8.);
  });
}

/// Fluid steps with the scalars (iterate()), the body force set again after each.
void iterate(hemo::HemoCell & hemocell, int steps, T force) {
  for (int i = 0; i < steps; i++) {
    hemocell.iterate();
    porous_test::setBodyForce(hemocell, force);
  }
}

const T obstacleForce = 2e-5;

/// Nodes of the scalar domain mask with @p value (bulk, all ranks).
plb::plint countMask(hemo::ScalarTransport & scalars, int value) {
  plb::plint count = 0;
  plb::MultiScalarField3D<int> & mask = scalars.nodeMask();
  for (plb::plint bid : mask.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(mask.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    const plb::ScalarField3D<int> & m = mask.getComponent(bid);
    for (plb::plint x = local.x0; x <= local.x1; x++) {
      for (plb::plint y = local.y0; y <= local.y1; y++) {
        for (plb::plint z = local.z0; z <= local.z1; z++) { count += m.get(x, y, z) == value; }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(count, MPI_SUM);
  return count;
}

Options obstacleOptions() {
  Options options;
  options.porous = obstacleComponent();
  options.scalars = species("tracer", diffusivityAtTauOne(0.02));
  return options;
}

} // namespace

TEST(Scalars, CreatedFromTheConfiguration) {
  Options options;
  options.scalars = "<stepEvery>2</stepEvery><limiter>superbee</limiter><cflMax>0.4</cflMax>" +
                    species("thrombin", 5e-11,
                            "<clotWallDiffusivityFactor>0.5</clotWallDiffusivityFactor><initial>0.25</initial>"
                            "<boundary><zNeg>dirichlet 1.5</zNeg><zPos>zeroGradient</zPos></boundary>") +
                    species("adp", 2e-10);
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
  hemo::ScalarTransport & scalars = hemocell.scalars();
  EXPECT_EQ(scalars.stepEvery(), 2);
  EXPECT_EQ(scalars.limiter(), hemo::FluxLimiter::superbee);
  EXPECT_EQ(scalars.cflMax(), 0.4);
  ASSERT_EQ(scalars.numberOfSpecies(), 2);
  const int thrombin = scalars.species("thrombin");
  EXPECT_EQ(scalars.speciesName(thrombin), "thrombin");
  EXPECT_EQ(scalars.diffusivity(thrombin), 5e-11);
  EXPECT_EQ(scalars.clotWallFactor(thrombin), 0.5);
  EXPECT_EQ(scalars.boundary(thrombin, 4), hemo::ScalarBoundary::dirichlet);
  EXPECT_EQ(scalars.boundary(thrombin, 5), hemo::ScalarBoundary::zeroGradient);
  EXPECT_EQ(scalars.speciesRecord().find("thrombin:5"), 0u);
  EXPECT_NE(scalars.speciesRecord().find(",adp:2"), std::string::npos);
  // 8^3 nodes of 0.25 (the walls are not part of the scalar domain: no walls here).
  EXPECT_NEAR(scalars.totalAmount(thrombin), 0.25 * 512 * std::pow(5e-7, 3), 1e-12 * 0.25 * 512 * std::pow(5e-7, 3));
  EXPECT_EQ(scalars.totalAmount(scalars.species("adp")), 0);
}

TEST(Scalars, DefaultSettings) {
  Options options;
  options.scalars = species("a", 1e-10);
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
  hemo::ScalarTransport & scalars = hemocell.scalars();
  EXPECT_EQ(scalars.stepEvery(), 1);
  EXPECT_EQ(scalars.limiter(), hemo::FluxLimiter::monotonizedCentral);
  EXPECT_EQ(scalars.cflMax(), hemo::ScalarTransport::defaultCflMax);
  EXPECT_EQ(scalars.clotWallFactor(0), 1);
  EXPECT_EQ(scalars.boundary(0, 0), hemo::ScalarBoundary::noFlux);
}

TEST(Scalars, InvalidSettingsAreFatal) {
  struct Case {
    std::string scalars;
    const char * message;
    bool periodic;
  };
  const std::string good = species("a", 1e-10);
  const Case cases[] = {
      {"<stepsEvery>2</stepsEvery>" + good, "unknown element <stepsEvery>", true},
      {"<stepEvery>0</stepEvery>" + good, "stepEvery must be at least 1", true},
      {"<limiter>fromm</limiter>" + good, "unknown limiter", true},
      {"<cflMax>1.5</cflMax>" + good, "cflMax must be in (0, 1]", true},
      {species("a", 0), "diffusivity must be positive", true},
      {species("a b", 1e-10), "use letters, digits", true},
      {good + good, "already is a species named a", true},
      {species("a", 1e-10, "<clotWallDiffusivityFactor>-1</clotWallDiffusivityFactor>"), "at least 0", true},
      {species("a", 1e-10, "<colour>red</colour>"), "unknown element <colour>", true},
      {species("a", 1e-10, "<boundary><xLeft>noFlux</xLeft></boundary>"), "unknown element <xLeft>", true},
      {species("a", 1e-10, "<boundary><zNeg>dirichlet</zNeg></boundary>"), "needs a value", false},
      {species("a", 1e-10, "<boundary><zNeg>sticky</zNeg></boundary>"), "unknown condition", false},
      {species("a", 1e-10, "<boundary><zNeg>noFlux 3</zNeg></boundary>"), "unexpected \"3\"", false},
      // Periodicity must agree with the lattice (checked at the first step).
      {species("a", 1e-10, "<boundary><xNeg>dirichlet 1</xNeg></boundary>"), "periodic exactly where", true},
      {species("a", 1e-10, "<boundary><zNeg>periodic</zNeg></boundary>"), "periodic exactly where", false},
      // D dt / dx^2 = 0.2 per step, above 1/6.
      {species("a", diffusivityAtTauOne(0.2)), "stability limit 1/6", true},
  };
  for (const Case & c : cases) {
    SCOPED_TRACE(c.scalars);
    const std::string error = setupError(c.scalars, c.periodic);
    EXPECT_NE(error.find(c.message), std::string::npos) << error;
  }
  EXPECT_EQ(setupError(good + species("b", 1e-10, "<boundary><zNeg>dirichlet 0</zNeg></boundary>"), false), "");
}

// S1: a uniform concentration stays uniform in pipe flow with cells (whose
// velocity field is not discretely divergence-free).
TEST(Scalars, UniformFieldStaysUniformWithCells) {
  char * args[] = {(char *)"test", NULL};
  const std::string config = hemo_test::testConfig(pipeflow_test::pipeflow_config, [](std::string & xml) {
    hemo_test::replaceOnce(xml, "</hemocell>",
                           "<scalars>" + species("tracer", 5e-11, "<initial>0.7</initial>") + "</scalars></hemocell>");
  });
  hemo::HemoCell hemocell(config, 0, args, hemo::HemoCell::MPIHandle::External);
  pipeflow_test::PipeflowSetup setup;
  pipeflow_test::setupPipeflow(hemocell, setup);
  hemocell.loadParticles();
  pipeflow_test::iterate(hemocell, setup, 100);
  T low, high;
  hemocell.scalars().range(0, low, high);
  EXPECT_NEAR(low, 0.7, 1e-12);
  EXPECT_NEAR(high, 0.7, 1e-12);
}

// S5: the total amount is conserved to round-off without flow (closed box).
// With flow it changes by the sum of c times the discrete divergence of the
// face velocities (advective form, plan 3.2): around a porous obstacle,
// whose sharp edges give the face-averaged velocity a divergence although the
// lattice conserves mass (measured: 3.6e-4 from rest and 2.3e-4 in the
// developed flow over 400 steps), and in pipe flow with cells (1.1e-8 over
// 200 steps). The bounds are about three times these values.
TEST(Scalars, TotalAmount) {
  char * args[] = {(char *)"test", NULL};
  {
    Options options;
    options.scalars = species("tracer", diffusivityAtTauOne(0.1));
    hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    const Channel box = {12, 12, 12, true};
    porous_test::setupChannel(hemocell, box);
    hemocell.setSystemPeriodicity(0, false);
    hemocell.setSystemPeriodicity(1, false); // closed: walls in z, no flux through the other faces
    hemocell.scalars().setConcentration(0, [](plb::plint x, plb::plint, plb::plint) { return x < 4 ? 1. : 0.; });
    const T start = hemocell.scalars().totalAmount(0);
    stepScalars(hemocell, 2000); // 14 diffusion times of the box (144 / (pi^2 d) steps)
    EXPECT_NEAR(hemocell.scalars().totalAmount(0), start, 1e-13 * start);
    T low, high;
    hemocell.scalars().range(0, low, high);
    EXPECT_NEAR(high - low, 0, 1e-4); // mixed
  }
  for (bool developed : {false, true}) {
    hemo::HemoCell hemocell(scalarConfig(obstacleOptions()), 0, args, hemo::HemoCell::MPIHandle::External);
    setupObstacleChannel(hemocell);
    porous_test::setBodyForce(hemocell, obstacleForce);
    if (developed) { porous_test::stepFluid(hemocell, 3000); }
    const T start = hemocell.scalars().totalAmount(0);
    iterate(hemocell, 400, obstacleForce);
    const T drift = std::fabs(hemocell.scalars().totalAmount(0) / start - 1);
    if (plb::global::mpi().isMainProcessor()) {
      std::cout << "[ S5 ] obstacle channel " << (developed ? "(developed flow)" : "(from rest)")
                << ", 400 steps: relative drift of the total amount " << drift << std::endl;
    }
    EXPECT_LT(drift, developed ? 7e-4 : 1e-3);
  }
  {
    const std::string config = hemo_test::testConfig(pipeflow_test::pipeflow_config, [](std::string & xml) {
      hemo_test::replaceOnce(xml, "</hemocell>", "<scalars>" + species("tracer", 5e-11) + "</scalars></hemocell>");
    });
    hemo::HemoCell hemocell(config, 0, args, hemo::HemoCell::MPIHandle::External);
    pipeflow_test::PipeflowSetup setup;
    pipeflow_test::setupPipeflow(hemocell, setup);
    hemocell.loadParticles();
    const plb::plint nx = hemocell.lattice->getBoundingBox().getNx();
    hemocell.scalars().setConcentration(
        0, [nx](plb::plint x, plb::plint, plb::plint) { return 1 + 0.5 * std::sin(2 * M_PI * x / double(nx)); });
    const T start = hemocell.scalars().totalAmount(0);
    pipeflow_test::iterate(hemocell, setup, 200);
    const T drift = std::fabs(hemocell.scalars().totalAmount(0) / start - 1);
    if (plb::global::mpi().isMainProcessor()) {
      std::cout << "[ S5 ] pipe flow with cells, 200 steps: relative drift of the total amount " << drift << std::endl;
    }
    EXPECT_LT(drift, 3e-8);
  }
}

// S6: the obstacle channel gives the same concentrations and populations on
// one block and on four blocks (and ranks), bit for bit.
TEST(Scalars, SameFieldsOnEveryDecomposition) {
  std::vector<std::vector<double>> concentrations, lattices;
  for (int blocks : {1, 2}) {
    SCOPED_TRACE(blocks);
    Options options = obstacleOptions();
    options.blocks[0] = blocks;
    options.blocks[1] = blocks;
    options.blocks[2] = 1;
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    setupObstacleChannel(hemocell);
    porous_test::setBodyForce(hemocell, obstacleForce);
    iterate(hemocell, 200, obstacleForce);
    concentrations.push_back(gatherConcentration(hemocell, obstacleChannel, 0));
    lattices.push_back(porous_test::gatherLattice(hemocell, obstacleChannel));
  }
  EXPECT_TRUE(concentrations[0] == concentrations[1]);
  EXPECT_TRUE(lattices[0] == lattices[1]);
  // The tracer has moved and spread.
  double largest = 0;
  for (double c : concentrations[0]) { largest = std::max(largest, c); }
  EXPECT_LT(largest, 0.9);
}

// S7: a restart continues exactly (fluid only), on the same and on another block decomposition.
TEST(Scalars, RestartContinuesExactly) {
  char * args[] = {(char *)"test", NULL};
  std::string checkpointFile;
  std::vector<double> continued;
  // Two components and two species: repeated elements of the configuration
  // come back from checkpoint.xml.
  Options options = obstacleOptions();
  options.blocks[0] = 2;
  options.blocks[1] = 2;
  options.blocks[2] = 1;
  options.porous += "<component><name>inert</name><permeabilityLaw>impermeable</permeabilityLaw>"
                    "<referenceSolidFraction>1</referenceSolidFraction></component>";
  options.scalars += species("second", diffusivityAtTauOne(0.05), "<initial>0.5</initial>");
  std::vector<double> second;
  {
    hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    setupObstacleChannel(hemocell);
    hemocell.scalars().setConcentration(1, [](plb::plint x, plb::plint, plb::plint) { return T(x % 5); });
    porous_test::setBodyForce(hemocell, obstacleForce);
    iterate(hemocell, 50, obstacleForce);
    hemocell.saveCheckPoint();
    checkpointFile = hemo::global.checkpointDirectory + "checkpoint.xml";
    iterate(hemocell, 50, obstacleForce);
    continued = gatherConcentration(hemocell, obstacleChannel, 0);
    second = gatherConcentration(hemocell, obstacleChannel, 1);
  }
  // The same checkpoint restarted on one block: its configuration with other block counts.
  std::string otherLayout = checkpointFile.substr(0, checkpointFile.size() - 4) + "_oneBlock.xml";
  if (plb::global::mpi().isMainProcessor()) {
    std::ifstream in(checkpointFile);
    std::stringstream text;
    text << in.rdbuf();
    std::string xml = text.str();
    // The checkpoint writer prints values as "<mABx> 2 </mABx>".
    for (const char * axis : {"x", "y"}) {
      hemo_test::replaceOnce(xml, std::string("<mAB") + axis + "> 2 </mAB", std::string("<mAB") + axis + "> 1 </mAB");
    }
    std::ofstream(otherLayout) << xml;
  }
  plb::global::mpi().barrier();
  for (const std::string & file : {checkpointFile, otherLayout}) {
    SCOPED_TRACE(file);
    std::vector<char> path(file.begin(), file.end());
    path.push_back('\0');
    hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, obstacleChannel);
    hemocell.loadCheckPoint();
    ASSERT_EQ(hemocell.porous().numberOfComponents(), 2);
    ASSERT_EQ(hemocell.scalars().numberOfSpecies(), 2);
    iterate(hemocell, 50, obstacleForce);
    EXPECT_TRUE(gatherConcentration(hemocell, obstacleChannel, 0) == continued);
    EXPECT_TRUE(gatherConcentration(hemocell, obstacleChannel, 1) == second);
  }
}

TEST(Scalars, CheckpointWithOtherSpeciesIsRefused) {
  char * args[] = {(char *)"test", NULL};
  std::string checkpointFile;
  {
    Options options;
    options.scalars = species("a", 1e-10);
    hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
    hemocell.scalars().addSpecies("late", 1e-10); // not in the configuration of the restart
    hemocell.saveCheckPoint();
    checkpointFile = hemo::global.checkpointDirectory + "checkpoint.xml";
  }
  std::vector<char> path(checkpointFile.begin(), checkpointFile.end());
  path.push_back('\0');
  hemo::FatalErrorsThrow guard;
  hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, Channel{8, 8, 8, false});
  try {
    hemocell.loadCheckPoint();
    ADD_FAILURE() << "accepted";
  } catch (const hemo::FatalError & e) {
    EXPECT_NE(std::string(e.what()).find("species"), std::string::npos) << e.what();
  }
}

// Sources: a volumetric source, a flux through the faces of wall nodes (all
// of a box, or binding sites only), a held region and a held domain face.
TEST(Scalars, SourcesAndHeldValues) {
  const Channel box = {8, 8, 8, true}; // walls at z = 0 and 7
  const T dx3 = std::pow(5e-7, 3);
  Options options;
  options.porous = "<component><name>p</name><permeabilityLaw>impermeable</permeabilityLaw>"
                   "<referenceSolidFraction>1</referenceSolidFraction></component>";
  options.scalars = "<stepEvery>2</stepEvery>" + species("a", diffusivityAtTauOne(0.01)) +
                    species("b", diffusivityAtTauOne(0.01)) +
                    species("c", diffusivityAtTauOne(0.01), "<boundary><xNeg>dirichlet 2</xNeg></boundary>");
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, box);
  hemocell.setSystemPeriodicity(0, false);
  hemo::ScalarTransport & scalars = hemocell.scalars();
  const T dts = 2 * hemo::param::dt;
  // Species a: 3 x 2 x 2 nodes at 1e6 unit/(m^3 s) and the bottom wall under x <= 1 at 1e-3 unit/(m^2 s).
  scalars.addSource(0, plb::Box3D(2, 4, 2, 3, 3, 4), 1e6);
  scalars.addWallFlux(0, plb::Box3D(0, 1, 0, 7, 0, 0), 1e-3);
  // Species b: the flux only through binding sites (the bottom wall under y <= 3).
  plb::Box3D sites(0, 7, 0, 3, 0, 0);
  hemocell.cellfields->populateBindingSites(&sites);
  scalars.addWallFlux(1, plb::Box3D(0, 7, 0, 7, 0, 0), 1e-3, true);
  // Species c: held at 3 in a box, at 2 on the xNeg face.
  scalars.addFixedRegion(2, plb::Box3D(5, 6, 5, 6, 3, 3), 3.);
  const int steps = 10;
  stepScalars(hemocell, steps);
  const T sourceAmount = 1e6 * 12 * dts * dx3 * steps;
  const T wallAmount = 1e-3 * 16 * dts * 5e-7 * 5e-7 * steps; // 2 x 8 wall nodes, one fluid face each
  EXPECT_NEAR(scalars.totalAmount(0), sourceAmount + wallAmount, 1e-12 * (sourceAmount + wallAmount));
  const T siteAmount = 1e-3 * 32 * dts * 5e-7 * 5e-7 * steps;
  EXPECT_NEAR(scalars.totalAmount(1), siteAmount, 1e-12 * siteAmount);
  const std::vector<double> c = gatherConcentration(hemocell, box, 2);
  for (plb::plint y = 0; y < box.ny; y++) {
    for (plb::plint z = 1; z < box.nz - 1; z++) { EXPECT_EQ(c[index(box, 0, y, z)], 2.); }
  }
  for (plb::plint x = 5; x <= 6; x++) {
    for (plb::plint y = 5; y <= 6; y++) { EXPECT_EQ(c[index(box, x, y, 3)], 3.); }
  }
  EXPECT_GT(c[index(box, 1, 3, 3)], 0); // diffused from the face
}

// Where a held region overlaps a dirichlet face the face's value holds, on
// every block alike (the held regions were once appended again per block, so
// that the region won on all blocks but the first of a rank).
TEST(Scalars, HeldValuesAreTheSameOnEveryBlock) {
  const Channel box = {8, 8, 8, false};
  Options options;
  options.scalars = species("a", diffusivityAtTauOne(0.01), "<boundary><xNeg>dirichlet 2</xNeg></boundary>");
  options.blocks[0] = 1;
  options.blocks[1] = 2;
  options.blocks[2] = 1;
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, box);
  hemocell.setSystemPeriodicity(0, false);
  hemocell.scalars().addFixedRegion(0, plb::Box3D(0, 1, 0, 7, 0, 7), 3.);
  stepScalars(hemocell, 2);
  const std::vector<double> c = gatherConcentration(hemocell, box, 0);
  for (plb::plint y = 0; y < box.ny; y++) {
    for (plb::plint z = 0; z < box.nz; z++) {
      EXPECT_EQ(c[index(box, 0, y, z)], 2.) << y << " " << z;
      EXPECT_EQ(c[index(box, 1, y, z)], 3.) << y << " " << z;
    }
  }
}

// S9: two reservoirs held at c = 1 and 0 (x faces) and between them a slab of
// four nodes: clot walls with factor 1, 0.5 and 0, geometry walls. The steady
// flux equals the series resistance of the faces (fluid D, clot walls f D,
// interfaces the harmonic mean); zero through geometry walls and with f = 0.
// Then a fluid node holding scalar converts: it keeps its amount.
TEST(Scalars, SlabsOfClotWallsAndWalls) {
  const Channel box = {40, 4, 4, false};
  const T d = 0.1;
  for (int variant = 0; variant < 4; variant++) { // clot walls f = 1, 0.5, 0; geometry walls
    const T f = variant == 0 ? 1 : variant == 1 ? 0.5 : 0;
    SCOPED_TRACE(variant);
    Options options;
    options.porous = "<component><name>p</name><permeabilityLaw>impermeable</permeabilityLaw>"
                     "<referenceSolidFraction>1</referenceSolidFraction></component>";
    std::ostringstream factor;
    factor << "<clotWallDiffusivityFactor>" << f << "</clotWallDiffusivityFactor>";
    options.scalars = species("a", diffusivityAtTauOne(d),
                              factor.str() + "<boundary><xNeg>dirichlet 1</xNeg><xPos>dirichlet 0</xPos></boundary>");
    char * args[] = {(char *)"test", NULL};
    hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
    porous_test::setupChannel(hemocell, box);
    hemocell.setSystemPeriodicity(0, false);
    const plb::Box3D slab(18, 21, 0, 3, 0, 3);
    hemo::PorousMedium & porous = hemocell.porous();
    if (variant == 3) {
      plb::defineDynamics(*hemocell.lattice, slab, new plb::BounceBack<T, DESCRIPTOR>(1.));
    } else {
      porous.setSolidFraction(porous.component("p"), slab, 1.);
      porous.updateWalls(); // the scalars see the clot walls (refreshMask())
    }
    hemo::ScalarTransport & scalars = hemocell.scalars();
    stepScalars(hemocell, 1);
    EXPECT_EQ(countMask(scalars, variant == 3 ? 1 : 2), 64);
    EXPECT_EQ(countMask(scalars, variant == 3 ? 2 : 1), 0);
    stepScalars(hemocell, 30000);
    const std::vector<double> c = gatherConcentration(hemocell, box, 0);
    const double flux = d * (c[index(box, 5, 1, 1)] - c[index(box, 6, 1, 1)]);
    double expected = 0;
    if (variant < 2) {
      // 39 faces: 34 in the fluid, 2 interfaces 2f/(1+f), 3 inside the slab f.
      const double resistance = 34 + 2 * (1 + f) / (2 * f) + 3 / f;
      expected = d / resistance;
    }
    if (plb::global::mpi().isMainProcessor()) {
      std::cout << "[ S9 ] variant " << variant << ": steady flux " << flux << ", series resistance " << expected
                << std::endl;
    }
    if (expected > 0) {
      EXPECT_NEAR(flux, expected, 1e-6 * expected);
      // As the physical slab D_slab dc / L with dc across the slab's faces (x = 17.5 to 21.5).
      const double inside = c[index(box, 18, 1, 1)] - c[index(box, 21, 1, 1)];
      EXPECT_NEAR(flux, f * d * inside / 3, 1e-6 * expected);
    } else {
      // Nothing passes the slab.
      for (plb::plint x = 22; x < box.nx; x++) { EXPECT_EQ(c[index(box, x, 1, 1)], 0.) << x; }
    }

    if (variant == 0) {
      // A fluid node that holds scalar converts into a clot wall: it keeps its
      // amount, and the total does not change.
      const T before = scalars.totalAmount(0);
      const double held = c[index(box, 10, 1, 1)];
      ASSERT_GT(held, 0.5);
      porous.setSolidFraction(porous.component("p"), plb::Box3D(10, 10, 1, 1, 1, 1), 1.);
      porous.updateWalls();
      EXPECT_EQ(scalars.totalAmount(0), before);
      EXPECT_EQ(gatherConcentration(hemocell, box, 0)[index(box, 10, 1, 1)], held);
      EXPECT_EQ(countMask(scalars, 2), 4 * 4 * 4 + 1);
    }
  }
}

TEST(Scalars, OutputHasTheConcentrations) {
  Options options;
  options.scalars = species("thrombin", 5e-11) + species("adp", 5e-11);
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(scalarConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const Channel box = {6, 4, 10, true};
  porous_test::setupChannel(hemocell, box);
  hemocell.scalars().setConcentration(1, [](plb::plint x, plb::plint, plb::plint z) { return T(x + 10 * z); });
  hemocell.setFluidOutputs({hemo::OUTPUT_SCALARS});
  hemocell.writeOutput();
  plb::global::mpi().barrier();
  const std::string step = "000000000000";
  for (plb::plint bid : hemocell.lattice->getLocalInfo().getBlocks()) {
    const std::string file = plb::global::directories().getOutputDir() + "/hdf5/" + step + "/Fluid." + step + ".p." +
                             std::to_string(bid) + ".h5";
    hid_t h5 = H5Fopen(file.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    ASSERT_GE(h5, 0) << file;
    plb::SmartBulk3D bulk(hemocell.lattice->getMultiBlockManagement(), bid);
    const plb::Box3D b = bulk.getBulk();
    std::vector<float> thrombin(b.getNx() * b.getNy() * b.getNz()), adp(thrombin.size());
    ASSERT_GE(H5LTread_dataset_float(h5, "Scalar_thrombin", thrombin.data()), 0);
    ASSERT_GE(H5LTread_dataset_float(h5, "Scalar_adp", adp.data()), 0);
    H5Fclose(h5);
    size_t i = 0; // (z, y, x) order
    for (plb::plint z = b.z0; z <= b.z1; z++) {
      for (plb::plint y = b.y0; y <= b.y1; y++) {
        for (plb::plint x = b.x0; x <= b.x1; x++, i++) {
          EXPECT_EQ(thrombin[i], 0.f);
          EXPECT_EQ(adp[i], float(x + 10 * z));
        }
      }
    }
  }
}

TEST(Scalars, OutputWithoutScalarsIsFatal) {
  porous_test::ChannelOptions options;
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  hemo::HemoCell hemocell(porous_test::channelConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  porous_test::setupChannel(hemocell, Channel{6, 4, 10, true});
  hemocell.setFluidOutputs({hemo::OUTPUT_SCALARS});
  try {
    hemocell.iterate();
    ADD_FAILURE() << "accepted";
  } catch (const hemo::FatalError & e) {
    EXPECT_NE(std::string(e.what()).find("OUTPUT_SCALARS"), std::string::npos) << e.what();
  }
}

// The advection-diffusion lattice that <enableCEPACfield> switched on was replaced by <scalars>.
TEST(Scalars, RemovedScalarLatticeIsFatal) {
  porous_test::ChannelOptions options;
  const std::string config = hemo_test::testConfig(porous_test::channelConfig(options), [](std::string & xml) {
    hemo_test::replaceOnce(xml, "<parameters>", "<parameters><enableCEPACfield>1</enableCEPACfield>");
  });
  char * args[] = {(char *)"test", NULL};
  hemo::FatalErrorsThrow guard;
  try {
    hemo::HemoCell hemocell(config, 0, args, hemo::HemoCell::MPIHandle::External);
    ADD_FAILURE() << "accepted";
  } catch (const hemo::FatalError & e) {
    EXPECT_NE(std::string(e.what()).find("<scalars>"), std::string::npos) << e.what();
  }
}
