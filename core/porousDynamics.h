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
#ifndef HEMOCELL_POROUS_DYNAMICS_H
#define HEMOCELL_POROUS_DYNAMICS_H

#include "constant_defaults.h"
#include "basicDynamics/externalForceDynamics.h"
#include "core/dynamics.h"

namespace hemo {
class Config;

/**
 * @brief BGK collision with Guo forcing and an implicit Darcy drag (Brinkman equation).
 *
 * In a porous node the momentum equation gets the drag -(mu / K) u. In lattice
 * units (external force as an acceleration, as in Palabos) the drag is
 * F_D = -alpha u with the node's resistance alpha = nu_lbm / K_lbm = nu dt / K
 * (dimensionless; nu [m^2/s], dt [s], K [m^2]). With G the acceleration of all
 * other forces (IBM spreading, body force) and j the momentum of the
 * populations, the drag is evaluated implicitly within the node:
 *
 *     u = (j / rho + G / 2) / (1 + alpha / 2),     F = G - alpha u,
 *
 * and the Guo collision (GuoExternalForceBGKdynamics) is done with u and the
 * total force F. Then u = j / rho + F / 2 holds as for any Guo-forced node, the
 * update is stable for every alpha >= 0 (a uniform flow relaxes to G / alpha
 * with the factor (1 - alpha/2) / (1 + alpha/2) per step), and the steady
 * Darcy velocity G / alpha is exact. An explicit drag, F_D = -alpha (j / rho +
 * G / 2), would diverge for alpha > 2. For alpha = 0 every operation reduces
 * exactly to GuoExternalForceBGKdynamics (a factor 1 and a subtraction of 0).
 * Exact as written; compilers that contract multiply-adds into FMA
 * instructions (GCC's default for C++, -ffp-contract=fast) may round the two
 * code paths differently at round-off level. Built with -ffp-contract=off,
 * pipeflow runs with both dynamics are identical bit for bit.
 *
 * This is the treatment of Guo and Zhao (Phys. Rev. E 66, 036304, 2002)
 * without the porosity in the equilibrium and without the Forchheimer term.
 *
 * G is read from the external scalars at forceBeginsAt and alpha from the one
 * at resistanceBeginsAt of the descriptor (hemo::descriptors::ForcedPorousD3Q19Descriptor);
 * neither is changed. computeVelocity() returns the true velocity u, so
 * interpolation, output and statistics see the Darcy velocity in porous
 * nodes. alpha must be finite and >= 0: an infinite alpha gives NaN (inf * 0).
 */
template <typename T, template <typename U> class Descriptor>
class GuoDarcyBGKdynamics : public plb::ExternalForceDynamics<T, Descriptor> {
public:
  /// @param[in] omega_ relaxation rate 1 / tau
  GuoDarcyBGKdynamics(T omega_);
  /// Restores the dynamics from a checkpoint (registered with Palabos' dynamics registry).
  GuoDarcyBGKdynamics(plb::HierarchicUnserializer & unserializer);

  GuoDarcyBGKdynamics<T, Descriptor> * clone() const override;
  int getId() const override;

  /// The velocity u = (j / rho + G / 2) / (1 + alpha / 2) of the node, lattice units.
  void computeVelocity(plb::Cell<T, Descriptor> const & cell, plb::Array<T, Descriptor<T>::d> & u) const override;
  /// As computeVelocity(), with the given rhoBar and population momentum j.
  void computeVelocityExternal(plb::Cell<T, Descriptor> const & cell, T rhoBar,
                               plb::Array<T, Descriptor<T>::d> const & j,
                               plb::Array<T, Descriptor<T>::d> & u) const override;

  /// BGK collision with the Guo force term of the total force G - alpha u.
  void collide(plb::Cell<T, Descriptor> & cell, plb::BlockStatistics & statistics) override;
  /// As collide(), with the given rhoBar and population momentum j (boundary conditions).
  void collideExternal(plb::Cell<T, Descriptor> & cell, T rhoBar, plb::Array<T, Descriptor<T>::d> const & j, T thetaBar,
                       plb::BlockStatistics & statistics) override;

  /// Second-order BGK equilibrium, as GuoExternalForceBGKdynamics.
  T computeEquilibrium(plb::plint iPop, T rhoBar, plb::Array<T, Descriptor<T>::d> const & j, T jSqr,
                       T thetaBar = T()) const override;

private:
  /// u from rhoBar and the population momentum j (the implicit drag).
  static void darcyVelocity(plb::Cell<T, Descriptor> const & cell, T rhoBar, plb::Array<T, Descriptor<T>::d> const & j,
                            plb::Array<T, Descriptor<T>::d> & u);
  /// Guo force term of the total force G - alpha u, added to the post-collision populations.
  void addDarcyGuoForce(plb::Cell<T, Descriptor> & cell, plb::Array<T, Descriptor<T>::d> const & u) const;

  static int id;
};

/**
 * @brief Whether the configuration enables the porous medium (a
 * `<porousMedium>` section in the main XML file).
 */
bool porousMediumEnabled(const Config & cfg);

/**
 * @brief The fluid dynamics for a lattice of this configuration.
 *
 * BGK with Guo forcing and relaxation time param::tau (compute the lattice
 * parameters first): GuoDarcyBGKdynamics if porousMediumEnabled(), otherwise
 * plb::GuoExternalForceBGKdynamics. HemoCell::initializeLattice() and
 * initializeLatticeFromFlagMatrix() use it; drivers that create the lattice
 * themselves pass it as the background dynamics.
 * @return a new object; the caller owns it (a lattice constructor takes ownership)
 */
plb::Dynamics<T, DESCRIPTOR> * newFluidDynamics(const Config & cfg);

} // namespace hemo

#include "porousDynamics.hh"

#endif
