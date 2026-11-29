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
#include "shearRate.h"
#include "constantConversion.h"
#include "core/dynamics.h"
#include "latticeBoltzmann/geometricOperationTemplates.h"
// Generic Palabos templates, instantiated here for DESCRIPTOR.
#include "palabos3D.h"
#include "palabos3D.hh"

#include <cmath>

namespace hemo {

T shearRateLattice(const plb::Cell<T, DESCRIPTOR> & cell) {
  const plb::Dynamics<T, DESCRIPTOR> & dynamics = cell.getDynamics();
  if (dynamics.isBoundary()) { return 0; }

  typedef plb::SymmetricTensorImpl<T, 3> Tensor;
  T rhoBar;
  plb::Array<T, 3> j, u;
  plb::Array<T, Tensor::n> piNeq;
  dynamics.computeRhoBarJPiNeq(cell, rhoBar, j, piNeq);
  dynamics.computeVelocity(cell, u);

  const T rho = DESCRIPTOR<T>::fullRho(rhoBar);
  const T invRho = DESCRIPTOR<T>::invRho(rhoBar);
  plb::Array<T, 3> a;
  for (int d = 0; d < 3; d++) { a[d] = (T)2 * (u[d] - j[d] * invRho); }

  const T factor = -dynamics.getOmega() * DESCRIPTOR<T>::invCs2 / ((T)2 * rho);
  const T s_xx = factor * (piNeq[Tensor::xx] + rho * a[0] * a[0] / (T)4);
  const T s_yy = factor * (piNeq[Tensor::yy] + rho * a[1] * a[1] / (T)4);
  const T s_zz = factor * (piNeq[Tensor::zz] + rho * a[2] * a[2] / (T)4);
  const T s_xy = factor * (piNeq[Tensor::xy] + rho * a[0] * a[1] / (T)4);
  const T s_xz = factor * (piNeq[Tensor::xz] + rho * a[0] * a[2] / (T)4);
  const T s_yz = factor * (piNeq[Tensor::yz] + rho * a[1] * a[2] / (T)4);
  const T sSquared = s_xx * s_xx + s_yy * s_yy + s_zz * s_zz + (T)2 * (s_xy * s_xy + s_xz * s_xz + s_yz * s_yz);
  return std::sqrt((T)2 * sSquared);
}

T shearRate(const plb::Cell<T, DESCRIPTOR> & cell) {
  return shearRateLattice(cell) / param::dt;
}

} // namespace hemo
