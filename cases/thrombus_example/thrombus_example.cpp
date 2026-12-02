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

// Thrombus formation on an injury patch of a wall in shear flow (README.md):
// platelets bind to the patch and to each other's deposits, the patch and the
// bound platelets produce thrombin, the bound platelets release ADP, fibrin
// forms where thrombin exceeds a threshold at low shear, and the permeability
// of the deposit falls until its densest nodes become clot walls. Every
// parameter of config.xml and PLT.xml is illustrative, not calibrated.

#include "hemocell.h"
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

} // namespace

int main(int argc, char * argv[]) {
  if (argc < 2) {
    cout << "Usage: " << argv[0] << " <configuration.xml>" << endl;
    return -1;
  }

  HemoCell hemocell(argv[1], argc, argv);
  Config * cfg = hemocell.cfg;

  // Couette flow between the bounce-back wall at z = 0 (no-slip plane at
  // z = 0.5) and the moving wall at z = nz - 1 (velocity condition).
  const plint nx = (*cfg)["domain"]["nx"].read<plint>();
  const plint ny = (*cfg)["domain"]["ny"].read<plint>();
  const plint nz = (*cfg)["domain"]["nz"].read<plint>();
  const T shearRate = (*cfg)["parameters"]["shearRate"].read<T>(); // [1/s]
  param::lbm_base_parameters(*cfg);
  const T height = T(nz) - 1.5;                         // [lattice spacings]
  const T topVelocity = shearRate * param::dt * height; // [lattice units]
  param::u_lbm_max = topVelocity;
  param::printParameters();
  hlog << "(thrombus_example) Couette flow, shear rate " << shearRate << " 1/s, top wall at "
       << topVelocity * param::dx / param::dt << " m/s (" << topVelocity << " lattice units)" << endl;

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
  std::unique_ptr<OnLatticeBoundaryCondition3D<T, DESCRIPTOR>> boundaryCondition(
      createLocalBoundaryCondition3D<T, DESCRIPTOR>());
  boundaryCondition->setVelocityConditionOnBlockBoundaries(*hemocell.lattice, top);
  setBoundaryVelocity(*hemocell.lattice, top, plb::Array<T, 3>(topVelocity, 0., 0.));
  // Start from the developed linear profile.
  initializeAtEquilibrium(*hemocell.lattice, Box3D(0, nx - 1, 0, ny - 1, 1, nz - 1),
                          [topVelocity, height](plint, plint, plint z, T & rho, plb::Array<T, 3> & u) {
                            rho = 1.;
                            u = plb::Array<T, 3>(topVelocity * (T(z) - 0.5) / height, 0., 0.);
                          });
  hemocell.lattice->initialize();

  // Creates the porous medium, the scalars and the reaction rules of config.xml.
  hemocell.initializeCellfield();

  hemocell.addCellType<PltSimpleModel>("PLT", ELLIPSOID_FROM_SPHERE);
  hemocell.setMaterialTimeScaleSeparation("PLT", (*cfg)["ibm"]["stepMaterialEvery"].read<int>());
  hemocell.setParticleVelocityUpdateTimeScaleSeparation((*cfg)["ibm"]["stepParticleEvery"].read<int>());
  hemocell.enableSolidifyMechanics("PLT"); // binding settings of PLT.xml
  hemocell.enableBoundaryParticles((*cfg)["domain"]["kRep"].read<T>(), (*cfg)["domain"]["BRepCutoff"].read<T>(),
                                   (*cfg)["ibm"]["stepMaterialEvery"].read<int>());

  hemocell.setOutputs("PLT", {OUTPUT_POSITION, OUTPUT_TRIANGLES, OUTPUT_FORCE});
  hemocell.setFluidOutputs({OUTPUT_VELOCITY, OUTPUT_SHEAR_RATE, OUTPUT_BOUNDARY, OUTPUT_BINDING_SITES,
                            OUTPUT_SOLID_FRACTION, OUTPUT_PERMEABILITY, OUTPUT_CLOT_WALL, OUTPUT_SCALARS});

  // The injury: the nodes of the bottom wall under the patch bind platelets
  // and let thrombin into the fluid.
  XMLElement injury = (*cfg)["injury"];
  Box3D patch(nodeAtOrAfter(injury["xMin"].read<T>()), nodeAtOrAfter(injury["xMax"].read<T>()) - 1,
              nodeAtOrAfter(injury["yMin"].read<T>()), nodeAtOrAfter(injury["yMax"].read<T>()) - 1, 0, 0);
  if (patch.x0 < 0 || patch.x1 >= nx || patch.x0 > patch.x1 || patch.y0 < 0 || patch.y1 >= ny || patch.y0 > patch.y1) {
    hemo::fatal("(thrombus_example) The injury patch must lie on the bottom wall, xMin < xMax, yMin < yMax.");
  }
  const T thrombinFlux = injury["thrombinFlux"].read<T>(); // [mol/(m^2 s)]
  hlog << "(thrombus_example) Injury patch: nodes x " << patch.x0 << " to " << patch.x1 << ", y " << patch.y0 << " to "
       << patch.y1 << " of the bottom wall; thrombin flux " << thrombinFlux << " mol/(m^2 s)" << endl;
  hemocell.cellfields->populateBindingSites(&patch);
  hemocell.scalars().addWallFlux(hemocell.scalars().species("thrombin"), patch, thrombinFlux);

  if (!cfg->checkpointed) {
    hemocell.loadParticles();
    hemocell.writeOutput();
  } else {
    hemocell.loadCheckPoint();
  }

  const plint tmax = (*cfg)["sim"]["tmax"].read<plint>();
  const plint tmeas = (*cfg)["sim"]["tmeas"].read<plint>();
  const plint tcheckpoint = (*cfg)["sim"]["tcheckpoint"].read<plint>();
  // Mean velocity of the channel without deposits, the reference of the log.
  const Box3D interior(0, nx - 1, 0, ny - 1, 1, nz - 2);
  const T emptyMeanVelocity = topVelocity * (T(nz) - 2.) / (2. * height);

  hlog << "(thrombus_example) Starting simulation..." << endl;
  while (hemocell.iter < tmax) {
    hemocell.iterate();

    if (hemocell.iter % tmeas == 0) {
      hlog << "(thrombus_example) Iteration " << hemocell.iter << " (" << hemocell.iter * param::dt * 1e3
           << " ms): " << CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, "PLT")
           << " free platelets, flow rate " << meanVelocity(hemocell, interior) / emptyMeanVelocity
           << " of the channel without deposits" << endl;
      hemocell.writeOutput();
    }
    if (hemocell.iter % tcheckpoint == 0) { hemocell.saveCheckPoint(); }
  }
  hemo::global.statistics.outputStatistics();
  hlog << "(thrombus_example) Simulation finished" << endl;
  return 0;
}
