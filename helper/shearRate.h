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
#ifndef HEMOCELL_SHEAR_RATE_H
#define HEMOCELL_SHEAR_RATE_H

#include "constant_defaults.h"
#include "core/cell.h"

namespace hemo {

/**
 * @brief Shear rate gamma_dot = sqrt(2 S:S) of a lattice node, in lattice
 * units [1 / iteration].
 *
 * S is the strain-rate tensor. It is computed from the node alone, from the
 * non-equilibrium stress of its populations with the correction for Guo
 * forcing (Chapman-Enskog result, e.g. Krueger et al., The Lattice Boltzmann
 * Method, 2017, sec. 6.3):
 *
 *     S = -(omega / (2 rho c_s^2)) (PiNeq + rho a a / 4),
 *
 * with PiNeq = sum_i c_i c_i f_i - rho c_s^2 I - j j / rho (j the momentum of
 * the populations, as Dynamics::computeRhoBarJPiNeq() returns it) and
 * a = 2 (u - j / rho) the acceleration that the node's dynamics apply, u being
 * the velocity of Dynamics::computeVelocity(): the external force for Guo
 * forcing, the total force including the drag for GuoDarcyBGKdynamics. The
 * force term is of second order in the force and small in free fluid. For
 * simple shear gamma_dot equals |du_x / dy|; S:S sums over all nine
 * components.
 *
 * Wall nodes (Dynamics::isBoundary()) give 0. omega is the node's
 * relaxation rate (Dynamics::getOmega()), so nodes with another viscosity
 * (interior viscosity) are handled; the formula assumes BGK collision. The
 * result refers to the populations and the external force as they are when
 * it is called (between iterations: the populations after streaming and the
 * body force set by the case). Inside dense porous nodes the value is not a
 * meaningful shear rate of the flow around them.
 * Not collective; no allocation.
 */
T shearRateLattice(const plb::Cell<T, DESCRIPTOR> & cell);

/**
 * @brief Shear rate of a lattice node in 1/s: shearRateLattice(@p cell) / param::dt.
 * The lattice parameters (param::lbm_*_parameters()) must be set.
 */
T shearRate(const plb::Cell<T, DESCRIPTOR> & cell);

} // namespace hemo

#endif
