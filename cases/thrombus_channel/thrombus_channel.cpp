/*
This file is part of the HemoCell library

HemoCell is developed and maintained by the Computational Science Lab
in the University of Amsterdam. Any questions or remarks regarding this library
can be sent to: info@hemocell.eu

When using the HemoCell library in scientific work please cite the
corresponding paper: https://doi.org/10.3389/fphys.2017.00563

The HemoCell library is free software: you can redistribute it and/or
modify it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of the
License, or (at your option) any later version.

The library is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/


// Thrombus formation in a channel (README.md): blood (red blood cells and
// platelets) flows between two parallel walls past an injured patch of the
// bottom wall. Platelets are tethered to the patch, and to the deposits of
// bound platelets, and bind once arrested (transient binding). The patch and
// the bound platelets produce thrombin; thrombin turns fibrinogen into fibrin
// monomer, which forms fibrin at low shear; nodes dense with platelets and
// fibrin become clot walls. Every parameter of config.xml and PLT.xml is
// illustrative, not calibrated.

#include "hemocell.h"
#include "rbcHighOrderModel.h"
#include "pltSimpleModel.h"
#include "cellInfo.h"

#include "palabos3D.h"
#include "palabos3D.hh"

#include <cmath>
#include <memory>

using namespace hemo;
using namespace plb;
using namespace std;

namespace {

/// The first lattice node at or after @p micrometres along an axis (node i lies at i dx).
plint nodeAtOrAfter(T micrometres) {
  return plint(std::ceil(micrometres * 1e-6 / param::dx - 1e-9));
}

/// Mean x velocity [lattice units] of the nodes between the walls (0 in walls and clot walls). Collective.
T meanVelocity(HemoCell & hemocell, const Box3D & interior) {
  std::unique_ptr<MultiScalarField3D<T>> ux = computeVelocityComponent(*hemocell.lattice, interior, 0);
  return computeAverage(*ux);
}

/// Sets the body force that drives the flow on all nodes. Collective.
void applyDrivingForce(HemoCell & hemocell, T force) {
  setExternalVector(*hemocell.lattice, hemocell.lattice->getBoundingBox(), DESCRIPTOR<T>::ExternalField::forceBeginsAt,
                    plb::Array<T, DESCRIPTOR<T>::d>(force, 0., 0.));
}

} // namespace

int main(int argc, char * argv[]) {
  if (argc < 2) {
    cout << "Usage: " << argv[0] << " <configuration.xml>" << endl;
    return -1;
  }

  HemoCell hemocell(argv[1], argc, argv);
  Config * cfg = hemocell.cfg;

  // Plane Poiseuille flow between the bounce-back walls at z = 0 and
  // z = nz - 1 (no-slip planes at z = 0.5 and z = nz - 1.5), driven by a
  // constant body force (a constant pressure gradient): the flow rate falls
  // as cells and deposits add resistance, the wall shear stress does not.
  const plint nx = (*cfg)["domain"]["nx"].read<plint>();
  const plint ny = (*cfg)["domain"]["ny"].read<plint>();
  const plint nz = (*cfg)["domain"]["nz"].read<plint>();
  const T wallShearRate = (*cfg)["parameters"]["wallShearRate"].read<T>(); // [1/s] of plasma at the walls
  param::lbm_base_parameters(*cfg);
  const T height = T(nz) - 2.;                                             // [lattice spacings]
  const T force = 2. * param::nu_lbm * wallShearRate * param::dt / height; // [lattice units]: wall stress = force H / 2
  param::u_lbm_max = wallShearRate * param::dt * height / 4.;              // centre of the cell-free channel
  param::printParameters();
  hlog << "(thrombus_channel) Poiseuille flow, wall shear rate " << wallShearRate << " 1/s: body force " << force
       << " lattice units, " << force * param::df / (param::dx * param::dx * param::dx)
       << " N/m^3 (pressure gradient); centre velocity without cells " << param::u_lbm_max * param::dx / param::dt
       << " m/s (" << param::u_lbm_max << " lattice units)" << endl;

  hemocell.lattice = new MultiBlockLattice3D<T, DESCRIPTOR>(
      defaultMultiBlockPolicy3D().getMultiBlockManagement(nx, ny, nz, (*cfg)["domain"]["fluidEnvelope"].read<int>()),
      defaultMultiBlockPolicy3D().getBlockCommunicator(), defaultMultiBlockPolicy3D().getCombinedStatistics(),
      defaultMultiBlockPolicy3D().getMultiCellAccess<T, DESCRIPTOR>(), hemo::newFluidDynamics(*cfg));
  hemocell.lattice->toggleInternalStatistics(false);
  hemocell.lattice->periodicity().toggle(0, true);
  hemocell.lattice->periodicity().toggle(1, true);

  const Box3D bottom(0, nx - 1, 0, ny - 1, 0, 0);
  const Box3D top(0, nx - 1, 0, ny - 1, nz - 1, nz - 1);
  defineDynamics(*hemocell.lattice, bottom, new BounceBack<T, DESCRIPTOR>(1.));
  defineDynamics(*hemocell.lattice, top, new BounceBack<T, DESCRIPTOR>(1.));
  // Start from the parabolic profile of the cell-free channel.
  const T nu = param::nu_lbm;
  initializeAtEquilibrium(*hemocell.lattice, Box3D(0, nx - 1, 0, ny - 1, 1, nz - 2),
                          [force, nu, nz](plint, plint, plint z, T & rho, plb::Array<T, 3> & u) {
                            rho = 1.;
                            u = plb::Array<T, 3>(force / (2. * nu) * (T(z) - 0.5) * (T(nz) - 1.5 - T(z)), 0., 0.);
                          });
  applyDrivingForce(hemocell, force);
  hemocell.lattice->initialize();

  // Creates the porous medium, the scalars and the reaction rules of config.xml.
  hemocell.initializeCellfield();

  const int particleEvery = (*cfg)["ibm"]["stepParticleEvery"].read<int>();
  hemocell.addCellType<RbcHighOrderModel>("RBC", RBC_FROM_SPHERE);
  hemocell.setMaterialTimeScaleSeparation("RBC", (*cfg)["ibm"]["stepMaterialEvery"].read<int>());
  hemocell.setInitialMinimumDistanceFromSolid("RBC", 0.5); // [micrometre]
  hemocell.addCellType<PltSimpleModel>("PLT", ELLIPSOID_FROM_SPHERE);
  hemocell.setMaterialTimeScaleSeparation("PLT", (*cfg)["ibm"]["stepPlateletMaterialEvery"].read<int>());
  hemocell.setParticleVelocityUpdateTimeScaleSeparation(particleEvery);
  hemocell.enableSolidifyMechanics("PLT"); // binding settings of PLT.xml: mode tethered
  // Transient binding needs wall repulsion; the adhesion is applied at its
  // updates. Dense deposits repel cells as walls do (<repulsionSolidFraction>).
  hemocell.enableBoundaryParticles((*cfg)["domain"]["kRep"].read<T>(), (*cfg)["domain"]["BRepCutoff"].read<T>(),
                                   particleEvery);
  // RBC.pos and PLT.pos are packed periodically in x and y (README.md).
  hemocell.setPlaceCellsAcrossPeriodicBoundaries(true);

  hemocell.setOutputs("RBC", {OUTPUT_POSITION, OUTPUT_TRIANGLES});
  hemocell.setOutputs(
      "PLT", {OUTPUT_POSITION, OUTPUT_TRIANGLES, OUTPUT_VELOCITY, OUTPUT_FORCE_REPULSION, OUTPUT_ARREST_COUNT});
  hemocell.setFluidOutputs({OUTPUT_VELOCITY, OUTPUT_SHEAR_RATE, OUTPUT_BOUNDARY, OUTPUT_BINDING_SITES,
                            OUTPUT_SOLID_FRACTION, OUTPUT_CLOT_WALL, OUTPUT_SCALARS});

  // The injury: the nodes of the bottom wall under the patch bind platelets
  // and let thrombin into the fluid.
  XMLElement injury = (*cfg)["injury"];
  Box3D patch(nodeAtOrAfter(injury["xMin"].read<T>()), nodeAtOrAfter(injury["xMax"].read<T>()) - 1,
              nodeAtOrAfter(injury["yMin"].read<T>()), nodeAtOrAfter(injury["yMax"].read<T>()) - 1, 0, 0);
  if (patch.x0 < 0 || patch.x1 >= nx || patch.x0 > patch.x1 || patch.y0 < 0 || patch.y1 >= ny || patch.y0 > patch.y1) {
    hemo::fatal("(thrombus_channel) The injury patch must lie on the bottom wall, xMin < xMax, yMin < yMax.");
  }
  const T thrombinFlux = injury["thrombinFlux"].read<T>(); // [mol/(m^2 s)]
  hlog << "(thrombus_channel) Injury patch: nodes x " << patch.x0 << " to " << patch.x1 << ", y " << patch.y0 << " to "
       << patch.y1 << " of the bottom wall; thrombin flux " << thrombinFlux << " mol/(m^2 s)" << endl;
  hemocell.cellfields->populateBindingSites(&patch);
  hemocell.scalars().addWallFlux(hemocell.scalars().species("thrombin"), patch, thrombinFlux);

  if (!cfg->checkpointed) {
    hemocell.loadParticles();
    hemocell.writeOutput();
  } else {
    hemocell.loadCheckPoint();
  }
  // The body force is part of the checkpointed lattice; set it in any case.
  applyDrivingForce(hemocell, force);

  const plint tmax = (*cfg)["sim"]["tmax"].read<plint>();
  const plint tmeas = (*cfg)["sim"]["tmeas"].read<plint>();
  const plint tcheckpoint = (*cfg)["sim"]["tcheckpoint"].read<plint>();
  // Mean velocity of the nodes of the cell-free channel without deposits, the reference of the log.
  const Box3D interior(0, nx - 1, 0, ny - 1, 1, nz - 2);
  T cellFreeMeanVelocity = 0;
  for (plint z = 1; z <= nz - 2; z++) {
    cellFreeMeanVelocity += force / (2. * nu) * (T(z) - 0.5) * (T(nz) - 1.5 - T(z));
  }
  cellFreeMeanVelocity /= T(nz - 2);

  hlog << "(thrombus_channel) Starting simulation..." << endl;
  while (hemocell.iter < tmax) {
    hemocell.iterate();
    // iterate() clears the force of the lattice.
    applyDrivingForce(hemocell, force);

    if (hemocell.iter % tmeas == 0) {
      const T mean = meanVelocity(hemocell, interior);
      hlog << "(thrombus_channel) Iteration " << hemocell.iter << " (" << hemocell.iter * param::dt * 1e3
           << " ms): " << CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, "PLT")
           << " free platelets, mean velocity " << mean * param::dx / param::dt << " m/s ("
           << mean / cellFreeMeanVelocity << " of the cell-free channel)" << endl;
      // Bound and tethered platelets and the deposited volumes go to the log
      // and csv/bound_cells.csv.
      hemocell.writeOutput();
    }
    if (hemocell.iter % tcheckpoint == 0) { hemocell.saveCheckPoint(); }
  }
  hemo::global.statistics.outputStatistics();
  hlog << "(thrombus_channel) Simulation finished" << endl;
  return 0;
}
