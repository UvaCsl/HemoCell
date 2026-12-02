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
#ifndef HEMOCELL_POROUS_DYNAMICS_HH
#define HEMOCELL_POROUS_DYNAMICS_HH

#include "porousDynamics.h"
#include "basicDynamics/externalForceDynamics.hh"
#include "core/dynamicsIdentifiers.h"
#include "core/latticeStatistics.h"
#include "latticeBoltzmann/dynamicsTemplates.h"
#include "latticeBoltzmann/externalForceTemplates.h"
#include "latticeBoltzmann/momentTemplates.h"

namespace hemo {

template <typename T, template <typename U> class Descriptor>
int GuoDarcyBGKdynamics<T, Descriptor>::id =
    plb::meta::registerGeneralDynamics<T, Descriptor, GuoDarcyBGKdynamics<T, Descriptor>>("BGK_ExternalForce_GuoDarcy");

template <typename T, template <typename U> class Descriptor>
GuoDarcyBGKdynamics<T, Descriptor>::GuoDarcyBGKdynamics(T omega_) : plb::ExternalForceDynamics<T, Descriptor>(omega_) {}

template <typename T, template <typename U> class Descriptor>
GuoDarcyBGKdynamics<T, Descriptor>::GuoDarcyBGKdynamics(plb::HierarchicUnserializer & unserializer)
    : plb::ExternalForceDynamics<T, Descriptor>(T()) {
  this->unserialize(unserializer);
}

template <typename T, template <typename U> class Descriptor>
GuoDarcyBGKdynamics<T, Descriptor> * GuoDarcyBGKdynamics<T, Descriptor>::clone() const {
  return new GuoDarcyBGKdynamics<T, Descriptor>(*this);
}

template <typename T, template <typename U> class Descriptor>
int GuoDarcyBGKdynamics<T, Descriptor>::getId() const {
  return id;
}

// The expressions follow GuoExternalForceBGKdynamics and
// ExternalForceDynamics::computeVelocity() term by term, so that alpha = 0
// (a factor 1 and a subtraction of 0) gives the same numbers (bit for bit
// unless the compiler contracts the two code paths differently into FMAs).
template <typename T, template <typename U> class Descriptor>
inline void GuoDarcyBGKdynamics<T, Descriptor>::darcyVelocity(plb::Cell<T, Descriptor> const & cell, T rhoBar,
                                                              plb::Array<T, Descriptor<T>::d> const & j,
                                                              plb::Array<T, Descriptor<T>::d> & u) {
  typedef typename Descriptor<T>::ExternalField External;
  const T * force = cell.getExternal(External::forceBeginsAt);
  const T alpha = *cell.getExternal(External::resistanceBeginsAt);
  const T invRho = Descriptor<T>::invRho(rhoBar);
  const T damping = (T)1 / ((T)1 + alpha / (T)2);
  for (plb::plint iD = 0; iD < Descriptor<T>::d; ++iD) { u[iD] = (j[iD] * invRho + force[iD] / (T)2) * damping; }
}

template <typename T, template <typename U> class Descriptor>
inline void GuoDarcyBGKdynamics<T, Descriptor>::addDarcyGuoForce(plb::Cell<T, Descriptor> & cell,
                                                                 plb::Array<T, Descriptor<T>::d> const & u) const {
  typedef typename Descriptor<T>::ExternalField External;
  const T * force = cell.getExternal(External::forceBeginsAt);
  const T alpha = *cell.getExternal(External::resistanceBeginsAt);
  // The Guo force templates read the force from an array of all external
  // scalars at forceBeginsAt; only the force is read.
  T total[External::numScalars] = {};
  for (plb::plint iD = 0; iD < Descriptor<T>::d; ++iD) {
    total[External::forceBeginsAt + iD] = force[iD] - alpha * u[iD];
  }
  plb::externalForceTemplatesImpl<T, Descriptor<T>>::addGuoForce(cell.getRawPopulations(), total, u, this->getOmega(),
                                                                 (T)1);
}

template <typename T, template <typename U> class Descriptor>
void GuoDarcyBGKdynamics<T, Descriptor>::computeVelocity(plb::Cell<T, Descriptor> const & cell,
                                                         plb::Array<T, Descriptor<T>::d> & u) const {
  T rhoBar;
  plb::Array<T, Descriptor<T>::d> j;
  plb::momentTemplates<T, Descriptor>::get_rhoBar_j(cell, rhoBar, j);
  darcyVelocity(cell, rhoBar, j, u);
}

template <typename T, template <typename U> class Descriptor>
void GuoDarcyBGKdynamics<T, Descriptor>::computeVelocityExternal(plb::Cell<T, Descriptor> const & cell, T rhoBar,
                                                                 plb::Array<T, Descriptor<T>::d> const & j,
                                                                 plb::Array<T, Descriptor<T>::d> & u) const {
  darcyVelocity(cell, rhoBar, j, u);
}

template <typename T, template <typename U> class Descriptor>
void GuoDarcyBGKdynamics<T, Descriptor>::collide(plb::Cell<T, Descriptor> & cell, plb::BlockStatistics & statistics) {
  // As GuoExternalForceBGKdynamics::collide(): rhoBar from computeRhoBar(),
  // u from the populations' rhoBar and j.
  T rhoBar = this->computeRhoBar(cell);
  plb::Array<T, Descriptor<T>::d> u, j;
  {
    T rhoBarJ;
    plb::Array<T, Descriptor<T>::d> jPopulations;
    plb::momentTemplates<T, Descriptor>::get_rhoBar_j(cell, rhoBarJ, jPopulations);
    darcyVelocity(cell, rhoBarJ, jPopulations, u);
  }
  T rho = Descriptor<T>::fullRho(rhoBar);
  for (plb::plint iD = 0; iD < Descriptor<T>::d; ++iD) { j[iD] = rho * u[iD]; }

  T uSqr = plb::dynamicsTemplates<T, Descriptor>::bgk_ma2_collision(cell, rhoBar, j, this->getOmega());
  addDarcyGuoForce(cell, u);

  if (cell.takesStatistics()) { plb::gatherStatistics(statistics, rhoBar, uSqr); }
}

template <typename T, template <typename U> class Descriptor>
void GuoDarcyBGKdynamics<T, Descriptor>::collideExternal(plb::Cell<T, Descriptor> & cell, T rhoBar,
                                                         plb::Array<T, Descriptor<T>::d> const & j, T thetaBar,
                                                         plb::BlockStatistics & statistics) {
  plb::Array<T, Descriptor<T>::d> u;
  darcyVelocity(cell, rhoBar, j, u);
  T rho = Descriptor<T>::fullRho(rhoBar);
  plb::Array<T, Descriptor<T>::d> newJ;
  for (plb::plint iD = 0; iD < Descriptor<T>::d; ++iD) { newJ[iD] = rho * u[iD]; }

  T uSqr = plb::dynamicsTemplates<T, Descriptor>::bgk_ma2_collision(cell, rhoBar, newJ, this->getOmega());
  addDarcyGuoForce(cell, u);

  if (cell.takesStatistics()) { plb::gatherStatistics(statistics, rhoBar, uSqr); }
}

template <typename T, template <typename U> class Descriptor>
T GuoDarcyBGKdynamics<T, Descriptor>::computeEquilibrium(plb::plint iPop, T rhoBar,
                                                         plb::Array<T, Descriptor<T>::d> const & j, T jSqr,
                                                         T thetaBar) const {
  T invRho = Descriptor<T>::invRho(rhoBar);
  return plb::dynamicsTemplates<T, Descriptor>::bgk_ma2_equilibrium(iPop, rhoBar, invRho, j, jSqr);
}

} // namespace hemo

#endif
