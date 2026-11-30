#include "gtest/gtest.h"
#include "binding_setup.h"
#include "pipeflow_setup.h"
#include "reaction_setup.h"
#include "cellInfo.h"
#include "fluidInfo.h"
#include "particleInfo.h"
#include "writeCellInfoCSV.h"

#include <algorithm>
#include <string>
#include <vector>

// Every feature of the thrombus model at once, with cells (plan, WP5 and the
// regression items of section 6): platelets bind to a patch of the wall and
// to each other's deposits, the patch and the bound platelets produce
// thrombin, the bound platelets release ADP, fibrin forms where thrombin
// exceeds a threshold at low shear, nodes become clot walls; wall repulsion
// from walls and dense deposits. Output and statistics do not change such a
// run, and a restart continues it to round-off. Run on 1 and 2 ranks (unit,
// unit_mpi).

using namespace binding_test;

namespace {

/// 24 x 16 x 12 nodes, walls at z = 0 and 11, wall shear rate 1000 1/s.
const Channel channel = {24, 16, 12, true};
/// The patch of the bottom wall whose nodes are binding sites and let thrombin in.
const plb::Box3D patch(0, 11, 0, 15, 0, 0);

/// The configuration: platelet deposits of resistance 6 (solid fraction 0.6)
/// that bind platelets, fibrin of resistance 2000 at its phiMax 0.4, two
/// species, five rules. The rates are much faster than in
/// cases/thrombus_example, so that the stages happen within 100 steps.
Options thrombusOptions() {
  Options options;
  options.porous =
      "<bindingSolidFraction>0.5</bindingSolidFraction><repulsionSolidFraction>0.5</repulsionSolidFraction>" +
      reaction_test::linearComponent("platelet", 10, "<bindsPlatelets>1</bindsPlatelets>") +
      reaction_test::linearComponent("fibrin", 5000);
  options.binding = "<bindingDistance>1</bindingDistance><boundSolidFraction>0.6</boundSolidFraction>";
  options.wallSites = false;
  // On the patch (binds at once), on top of it (binds to the deposit), and downstream above the bare wall.
  options.platelets = {{3.065, 4.185, 1.3, 90, 0, 0}, {3.065, 4.185, 2.638, 90, 0, 0}, {9.065, 4.185, 3.0, 90, 0, 0}};
  using reaction_test::rule;
  options.sections = "<scalars><stepEvery>2</stepEvery>" + scalar_test::species("thrombin", 5e-11) +
                     scalar_test::species("ADP", 2.5e-10) + "</scalars><reactions>" +
                     rule("<type>release</type><species>thrombin</species><component>platelet</component>"
                          "<rate>20</rate>") +
                     rule("<type>decay</type><species>thrombin</species><rate>200</rate>") +
                     rule("<type>release</type><species>ADP</species><component>platelet</component><rate>1</rate>") +
                     rule("<type>decay</type><species>ADP</species><rate>100</rate>") +
                     rule("<type>deposition</type><component>fibrin</component><rate>3e5</rate><phiMax>0.4</phiMax>"
                          "<gate>step</gate><species>thrombin</species><threshold>1e-6</threshold>"
                          "<shearMax>500</shearMax>") +
                     "</reactions>";
  return options;
}

/// The channel, the platelets (not loaded), the binding sites of the patch,
/// the wall flux of thrombin through them and the wall repulsion.
BindingChannel setupThrombus(hemo::HemoCell & hemocell, Options & options) {
  const BindingChannel setup = setupBinding(hemocell, channel, options);
  options.directory = setup.plt.substr(0, setup.plt.size() - 3);
  plb::Box3D sites = patch;
  hemocell.cellfields->populateBindingSites(&sites);
  // Through the binding sites of the whole bottom wall, i.e. of the patch.
  hemocell.scalars().addWallFlux(hemocell.scalars().species("thrombin"),
                                 plb::Box3D(0, channel.nx - 1, 0, channel.ny - 1, 0, 0), 1e-7, true);
  hemocell.enableBoundaryParticles(5., 0.5, 1);
  hemocell.setOutputs(setup.plt, {hemo::OUTPUT_POSITION, hemo::OUTPUT_TRIANGLES, hemo::OUTPUT_FORCE,
                                  hemo::OUTPUT_FORCE_VOLUME, hemo::OUTPUT_FORCE_BENDING, hemo::OUTPUT_FORCE_LINK,
                                  hemo::OUTPUT_FORCE_AREA, hemo::OUTPUT_FORCE_VISC, hemo::OUTPUT_FORCE_REPULSION});
  hemocell.setFluidOutputs({hemo::OUTPUT_VELOCITY, hemo::OUTPUT_DENSITY, hemo::OUTPUT_FORCE, hemo::OUTPUT_SHEAR_RATE,
                            hemo::OUTPUT_STRAIN_RATE, hemo::OUTPUT_SHEAR_STRESS, hemo::OUTPUT_BOUNDARY,
                            hemo::OUTPUT_BINDING_SITES, hemo::OUTPUT_SOLID_FRACTION, hemo::OUTPUT_PERMEABILITY,
                            hemo::OUTPUT_CLOT_WALL, hemo::OUTPUT_SCALARS});
  return setup;
}

/// What a run leaves: the local particles and lattice in storage order, and
/// the fields of the porous medium and the scalars of every node.
struct Result {
  pipeflow_test::State state;
  std::vector<double> platelet, fibrin, walls, binding, thrombin, adp;
  std::vector<T> positions;
  plb::plint bound = 0, converted = 0, clamped = 0;
};

Result capture(hemo::HemoCell & hemocell, const BindingChannel & setup) {
  Result r;
  r.state = pipeflow_test::captureState(hemocell);
  hemo::PorousMedium & porous = hemocell.porous();
  r.platelet = solidFraction(hemocell, channel, porous.component("platelet"));
  r.fibrin = solidFraction(hemocell, channel, porous.component("fibrin"));
  r.walls = walls(hemocell, channel);
  r.binding = gatherNodes(hemocell, channel, [&porous](plb::plint bid, plb::plint x, plb::plint y, plb::plint z) {
    return double(porous.bindingNodes().getComponent(bid).get(x, y, z));
  });
  r.thrombin = scalar_test::gatherConcentration(hemocell, channel, hemocell.scalars().species("thrombin"));
  r.adp = scalar_test::gatherConcentration(hemocell, channel, hemocell.scalars().species("ADP"));
  for (const auto & cell : gatherCells(hemocell, setup.plt)) {
    for (const hemo::Array<T, 3> & v : cell.second) { r.positions.insert(r.positions.end(), v.begin(), v.end()); }
  }
  const std::vector<plb::plint> & bound = porous.boundCells();
  const size_t ctype = (*hemocell.cellfields)[setup.plt]->ctype;
  r.bound = ctype < bound.size() ? bound[ctype] : 0;
  r.converted = porous.convertedNodes();
  r.clamped = hemocell.reactions().clampedConcentrations() + hemocell.reactions().clampedSolidFractions();
  return r;
}

/// Output, statistics and the logs of every part (none of them may change the state).
void readEverything(hemo::HemoCell & hemocell, const BindingChannel & setup) {
  hemo::CellInformationFunctionals::calculateCellVolume(&hemocell);
  hemo::CellInformationFunctionals::calculateCellStretch(&hemocell);
  hemo::CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, setup.plt);
  hemo::CellInformationFunctionals::clear_list();
  hemo::FluidInfo::calculateVelocityStatistics(&hemocell);
  hemo::ParticleInfo::calculateForceStatistics(&hemocell);
  T minimum, maximum;
  hemocell.scalars().range(hemocell.scalars().species("thrombin"), minimum, maximum);
  hemocell.scalars().totalAmount(hemocell.scalars().species("ADP"));
  hemocell.writeOutput();
  hemo::writeCellInfo_CSV(hemocell);
}

/// Runs @p steps steps; with @p readEvery > 0 reads everything after every
/// readEvery steps; with @p checkpointAt > 0 saves a checkpoint after that
/// step (its checkpoint.xml in @p checkpoint).
Result run(int steps, int readEvery, int checkpointAt = 0, std::string * checkpoint = nullptr,
           Options * used = nullptr) {
  Options options = thrombusOptions();
  char * args[] = {(char *)"test", NULL};
  hemo::HemoCell hemocell(bindingConfig(options), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupThrombus(hemocell, options);
  hemocell.loadParticles();
  for (int i = 1; i <= steps; i++) {
    step(hemocell, setup);
    if (readEvery > 0 && i % readEvery == 0) { readEverything(hemocell, setup); }
    if (i == checkpointAt) {
      hemocell.saveCheckPoint();
      *checkpoint = hemo::global.checkpointDirectory + "checkpoint.xml";
    }
  }
  if (used) { *used = options; }
  return capture(hemocell, setup);
}

plb::plint count(const std::vector<double> & field, double above) {
  return plb::plint(std::count_if(field.begin(), field.end(), [above](double v) { return v > above; }));
}

} // namespace

// The plan's regression item "Output.DoesNotChangeTrajectory extended to runs
// with the porous medium, scalars and reactions": output of every field,
// statistics and the logs after every 7 steps leave the run bit for bit as
// it is without them.
TEST(Thrombus, OutputDoesNotChangeTheRun) {
  const int steps = 100;
  const Result quiet = run(steps, 0);
  // Every stage happened: both platelets on the patch bound, thrombin above
  // the threshold, fibrin, clot walls beyond the geometry walls, ADP.
  ASSERT_EQ(quiet.bound, 2);
  ASSERT_GT(*std::max_element(quiet.thrombin.begin(), quiet.thrombin.end()), 1e-6);
  ASSERT_GT(count(quiet.fibrin, 0.01), 0);
  ASSERT_GT(count(quiet.walls, 0.5), 2 * channel.nx * channel.ny);
  ASSERT_GT(count(quiet.adp, 0), 0);
  ASSERT_FALSE(quiet.positions.empty());

  const Result busy = run(steps, 7);
  EXPECT_EQ(pipeflow_test::firstDifference(quiet.state.particles, busy.state.particles), -1)
      << quiet.state.particles.size() << " vs " << busy.state.particles.size() << " particle values";
  EXPECT_EQ(pipeflow_test::firstDifference(quiet.state.fluid, busy.state.fluid), -1);
  EXPECT_TRUE(quiet.platelet == busy.platelet);
  EXPECT_TRUE(quiet.fibrin == busy.fibrin);
  EXPECT_TRUE(quiet.walls == busy.walls);
  EXPECT_TRUE(quiet.binding == busy.binding);
  EXPECT_TRUE(quiet.thrombin == busy.thrombin);
  EXPECT_TRUE(quiet.adp == busy.adp);
  EXPECT_EQ(quiet.bound, busy.bound);
  EXPECT_EQ(quiet.converted, busy.converted);
  EXPECT_EQ(quiet.clamped, busy.clamped);
}

// A checkpoint after the first clot walls formed (between steps 60 and 80);
// the restart continues to round-off (D12) with the same bound cells and
// clot walls, more of which form after it, and the same counters.
TEST(Thrombus, RestartContinuesToRoundOff) {
  const int steps = 100, checkpointAt = 80;
  std::string checkpoint;
  Options options;
  const Result original = run(steps, 0, checkpointAt, &checkpoint, &options);
  ASSERT_FALSE(checkpoint.empty());

  char * args[] = {(char *)"test", NULL};
  std::vector<char> path(checkpoint.begin(), checkpoint.end());
  path.push_back('\0');
  hemo::HemoCell hemocell(path.data(), 0, args, hemo::HemoCell::MPIHandle::External);
  const BindingChannel setup = setupThrombus(hemocell, options);
  hemocell.loadCheckPoint();
  ASSERT_EQ(hemocell.iter, plb::plint(checkpointAt));
  const plb::plint clotWalls = count(walls(hemocell, channel), 0.5) - 2 * channel.nx * channel.ny;
  ASSERT_GT(clotWalls, 0) << "no clot walls at the checkpoint";
  EXPECT_EQ(hemocell.porous().convertedNodes(), clotWalls);
  step(hemocell, setup, steps - checkpointAt);
  const Result restarted = capture(hemocell, setup);

  ASSERT_GT(original.converted, clotWalls) << "no clot walls formed after the checkpoint";
  EXPECT_EQ(restarted.converted, original.converted);
  EXPECT_EQ(restarted.bound, original.bound);
  EXPECT_TRUE(restarted.walls == original.walls);
  EXPECT_TRUE(restarted.binding == original.binding);
  ASSERT_EQ(restarted.positions.size(), original.positions.size());
  EXPECT_LE(pipeflow_test::largestScaledDifference(original.positions, restarted.positions, 3, 0, 3), 1e-12);
  for (const auto & field :
       {std::make_pair(&original.platelet, &restarted.platelet), std::make_pair(&original.fibrin, &restarted.fibrin),
        std::make_pair(&original.thrombin, &restarted.thrombin), std::make_pair(&original.adp, &restarted.adp)}) {
    ASSERT_EQ(field.first->size(), field.second->size());
    EXPECT_LE(pipeflow_test::largestScaledDifference(*field.first, *field.second, 1, 0, 1), 1e-8);
  }
}
