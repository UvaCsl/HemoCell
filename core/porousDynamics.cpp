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
#include "porousDynamics.h"
#include "config.h"
#include "constantConversion.h"
#include "error.h"
#include "logfile.h"
// Generic Palabos templates, instantiated here for DESCRIPTOR.
#include "palabos3D.h"
#include "palabos3D.hh"

#include <stdexcept>

namespace hemo {

bool porousMediumEnabled(const Config & cfg) {
  try {
    (void)cfg["porousMedium"];
    return true;
  } catch (const std::invalid_argument &) { return false; }
}

plb::Dynamics<T, DESCRIPTOR> * newFluidDynamics(const Config & cfg) {
  if (!(param::tau > 0)) {
    fatal("(HemoCell) Compute the lattice parameters (param::lbm_*_parameters()) before creating the fluid dynamics.");
  }
  if (porousMediumEnabled(cfg)) {
    hlog << "(HemoCell) (Fluid) <porousMedium> present: BGK dynamics with Guo forcing and implicit Darcy drag."
         << std::endl;
    return new GuoDarcyBGKdynamics<T, DESCRIPTOR>(1.0 / param::tau);
  }
  return new plb::GuoExternalForceBGKdynamics<T, DESCRIPTOR>(1.0 / param::tau);
}

} // namespace hemo
