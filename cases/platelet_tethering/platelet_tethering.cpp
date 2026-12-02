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

// Transient binding of platelets in shear flow (README.md): a platelet over
// a binding stripe of the bottom wall is tethered to the anchor nodes next to
// it, slows down and binds once it has been tethered and slow for the arrest
// time; a platelet over the bare wall moves on. The binding settings of
// PLT.xml are illustrative, not calibrated.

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
  hlog << "(platelet_tethering) Couette flow, shear rate " << shearRate << " 1/s, top wall at "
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

  // Creates the porous medium of config.xml, which receives the bound platelet.
  hemocell.initializeCellfield();

  const int particleEvery = (*cfg)["ibm"]["stepParticleEvery"].read<int>();
  hemocell.addCellType<PltSimpleModel>("PLT", ELLIPSOID_FROM_SPHERE);
  hemocell.setMaterialTimeScaleSeparation("PLT", (*cfg)["ibm"]["stepMaterialEvery"].read<int>());
  hemocell.setParticleVelocityUpdateTimeScaleSeparation(particleEvery);
  hemocell.enableSolidifyMechanics("PLT"); // binding settings of PLT.xml: mode tethered
  // Transient binding needs wall repulsion; the adhesion is applied at its updates.
  hemocell.enableBoundaryParticles((*cfg)["domain"]["kRep"].read<T>(), (*cfg)["domain"]["BRepCutoff"].read<T>(),
                                   particleEvery);

  hemocell.setOutputs(
      "PLT", {OUTPUT_POSITION, OUTPUT_TRIANGLES, OUTPUT_VELOCITY, OUTPUT_FORCE_REPULSION, OUTPUT_ARREST_COUNT});
  hemocell.setFluidOutputs({OUTPUT_VELOCITY, OUTPUT_BOUNDARY, OUTPUT_BINDING_SITES, OUTPUT_SOLID_FRACTION});

  // The binding sites: the nodes of the bottom wall in a stripe along x.
  XMLElement stripe = (*cfg)["stripe"];
  Box3D sites(0, nx - 1, nodeAtOrAfter(stripe["yMin"].read<T>()), nodeAtOrAfter(stripe["yMax"].read<T>()) - 1, 0, 0);
  if (sites.y0 < 0 || sites.y1 >= ny || sites.y0 > sites.y1) {
    hemo::fatal("(platelet_tethering) The stripe must lie within the domain, yMin < yMax.");
  }
  hlog << "(platelet_tethering) Binding stripe: nodes y " << sites.y0 << " to " << sites.y1 << " of the bottom wall"
       << endl;
  hemocell.cellfields->populateBindingSites(&sites);

  if (!cfg->checkpointed) {
    hemocell.loadParticles();
    hemocell.writeOutput();
  } else {
    hemocell.loadCheckPoint();
  }

  const plint tmax = (*cfg)["sim"]["tmax"].read<plint>();
  const plint tmeas = (*cfg)["sim"]["tmeas"].read<plint>();
  const plint tcheckpoint = (*cfg)["sim"]["tcheckpoint"].read<plint>();

  hlog << "(platelet_tethering) Starting simulation..." << endl;
  while (hemocell.iter < tmax) {
    hemocell.iterate();

    if (hemocell.iter % tmeas == 0) {
      hlog << "(platelet_tethering) Iteration " << hemocell.iter << " (" << hemocell.iter * param::dt * 1e3
           << " ms): " << CellInformationFunctionals::getNumberOfCellsFromType(&hemocell, "PLT") << " free platelets"
           << endl;
      // Positions and velocities of the platelets go to csv/, the tethered
      // and bound platelets to the log and csv/bound_cells.csv.
      hemocell.writeOutput();
    }
    if (hemocell.iter % tcheckpoint == 0) { hemocell.saveCheckPoint(); }
  }
  hemo::global.statistics.outputStatistics();
  hlog << "(platelet_tethering) Simulation finished" << endl;
  return 0;
}
