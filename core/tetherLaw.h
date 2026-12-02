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
#ifndef HEMOCELL_TETHER_LAW_H
#define HEMOCELL_TETHER_LAW_H

#include "constant_defaults.h"
#include "helper/array.h"

#include <cmath>

namespace hemo {

/**
 * @name Tether law of transient binding (binding mode `tethered`)
 *
 * A vertex of a tethering cell type is attracted towards every active anchor
 * node within the tether range r_t, and, with friction, slowed in proportion
 * to how close it is to the nearest of them (see doc/user_guide/concepts/binding.rst
 * and HemoCellParticleField::applyAdhesionForce()). The functions are the
 * pair law of one vertex and one anchor; the units are those of the
 * arguments (lattice units in HemoCell). Not collective; no allocation.
 * @{
 */

/**
 * @brief Magnitude of the attraction of a vertex at distance @p distance from an anchor:
 *
 *     F(d) = k_t * 4 (d / r_t) (1 - d / r_t)   for 0 <= d < r_t, else 0.
 *
 * It is 0 at the anchor and at the range, so the force has no jump, and
 * reaches @p maxForce at d = r_t / 2. The work to pull a vertex out of the
 * well from the anchor is 2/3 k_t r_t.
 * @param[in] distance d >= 0
 * @param[in] maxForce k_t >= 0
 * @param[in] range r_t > 0
 * @return the magnitude (towards the anchor), in the unit of @p maxForce
 */
inline T tetherAttraction(T distance, T maxForce, T range) {
  if (!(distance >= 0 && distance < range)) { return 0; }
  const T s = distance / range;
  return maxForce * 4 * s * (1 - s);
}

/**
 * @brief Friction weight of a vertex at distance @p distance from an anchor:
 * 1 - d / r_t for 0 <= d < r_t, else 0 (1 at the anchor, 0 at the range).
 * The friction of a vertex is -gamma_t w v with w the largest weight over the
 * active anchors in range.
 * @param[in] distance d >= 0
 * @param[in] range r_t > 0
 */
inline T tetherFrictionWeight(T distance, T range) {
  if (!(distance >= 0 && distance < range)) { return 0; }
  return 1 - distance / range;
}

/**
 * @brief Add the attraction of the anchor at @p offset (anchor position
 * minus vertex position) to @p force and return the friction weight of
 * this pair (0 if the anchor is not in range, in which case @p force is
 * unchanged).
 * @param[in] offset anchor minus vertex position
 * @param[in] maxForce k_t >= 0
 * @param[in] range r_t > 0
 * @param[in,out] force the force on the vertex
 */
inline T addTetherAttraction(const hemo::Array<T, 3> & offset, T maxForce, T range, hemo::Array<T, 3> & force) {
  const T distance = std::sqrt(offset[0] * offset[0] + offset[1] * offset[1] + offset[2] * offset[2]);
  if (!(distance < range)) { return 0; }
  // At the anchor the attraction is 0 and its direction undefined.
  if (distance > 0) {
    const T scale = tetherAttraction(distance, maxForce, range) / distance;
    force[0] += scale * offset[0];
    force[1] += scale * offset[1];
    force[2] += scale * offset[2];
  }
  return tetherFrictionWeight(distance, range);
}

/** @} */

} // namespace hemo

#endif
