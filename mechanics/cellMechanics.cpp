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
#include "cellMechanics.h"
#include "octree.h"
#include "mollerTrumbore.h"

#include <cmath>
#include <limits>

namespace hemo {

void CellMechanics::bindingMechanics(const std::vector<int> & cell, std::vector<HemoCellParticle> & particles,
                                     std::vector<plb::Dot3D> & nodes) {
  nodes.clear();
  T low[3], high[3];
  for (int d = 0; d < 3; d++) {
    low[d] = std::numeric_limits<T>::infinity();
    high[d] = -std::numeric_limits<T>::infinity();
  }
  for (int index : cell) {
    const hemo::Array<T, 3> & p = particles[index].sv.position;
    for (int d = 0; d < 3; d++) {
      low[d] = std::min(low[d], p[d]);
      high[d] = std::max(high[d], p[d]);
    }
  }
  hemo::OctreeStructCell octree(3, 1, 30, cellConstants.triangle_list, particles, cell);
  std::vector<hemo::Array<plint, 3>> triangles;
  // floor/ceil, not a cast: periodic images and envelope copies have negative coordinates.
  for (plint x = plint(std::ceil(low[0])); x <= plint(std::floor(high[0])); x++) {
    for (plint y = plint(std::ceil(low[1])); y <= plint(std::floor(high[1])); y++) {
      for (plint z = plint(std::ceil(low[2])); z <= plint(std::floor(high[2])); z++) {
        hemo::Array<plint, 3> site = {x, y, z};
        triangles.clear();
        octree.findCrossings(site, triangles);
        int crossed = 0;
        for (const hemo::Array<plint, 3> & triangle : triangles) {
          crossed +=
              hemo::MollerTrumbore(particles[cell[triangle[0]]].sv.position, particles[cell[triangle[1]]].sv.position,
                                   particles[cell[triangle[2]]].sv.position, site);
        }
        if (crossed % 2) { nodes.push_back(plb::Dot3D(x, y, z)); }
      }
    }
  }
}

} // namespace hemo
