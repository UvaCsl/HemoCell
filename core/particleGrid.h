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
#ifndef HEMO_PARTICLEGRID_H
#define HEMO_PARTICLEGRID_H

#include "hemoCellParticle.h"

#include <cmath>
#include <vector>

namespace hemo {

/**
 * @brief The lattice node nearest to a coordinate [lattice units].
 *
 * Rounds half up, also for negative coordinates (e.g. -0.7 -> -1, -2.7 -> -3);
 * `plint(x + 0.5)` truncates towards zero and gives the node one too high for
 * x < -0.5. Use it for absolute and block-local coordinates alike.
 */
inline plint nearestNode(T x) {
  return plint(std::floor(x + 0.5));
}

/**
 * @brief Cell list that bins the particles of one atomic block onto its
 * lattice nodes.
 *
 * Used for short-range neighbour searches (particle-particle repulsion,
 * particle-wall repulsion, binding). Each particle is assigned to the
 * nearest node, nearestNode(position - location), per axis. The grid covers
 * the block-local nodes `[-margin, n + margin)` per axis (`margin` layers
 * around the block); particles whose node falls outside are not binned.
 * Node coordinates are block-local throughout, so they may be negative.
 *
 * Storage is compressed (CSR-like): `nodeStart` holds one offset per grid
 * node plus one into `particleIndices`, so the particles of node `n` are
 * `particleIndices[nodeStart[n] .. nodeStart[n+1])`. Unlike the previous
 * fixed-capacity grid there is no limit on the number of particles per node,
 * and no capacity checks are needed while filling it. Within a node, particle
 * indices are stored in ascending order.
 *
 * The stored indices refer to the particle vector passed to build(). Any
 * insertion, removal or reordering of that vector, and any change of particle
 * positions, invalidates the grid; the owner must rebuild it before use.
 *
 * Not thread safe; one instance per atomic block.
 */
class ParticleGrid {
public:
  /**
   * @brief (Re)build the grid.
   * @param[in] particles  Particles of the atomic block (absolute lattice coordinates).
   * @param[in] location   Absolute lattice position of node (0,0,0) of the block.
   * @param[in] nx,ny,nz   Number of lattice nodes of the block along each axis.
   * @param[in] margin     Layers of nodes around the block that the grid covers as well (>= 0).
   *
   * Cost: O(grid nodes + particles.size()). Buffers are reused between builds.
   */
  void build(const std::vector<HemoCellParticle> & particles, const plb::Dot3D & location, plint nx, plint ny, plint nz,
             plint margin = 0);

  /// Linear index of block-local node (x,y,z); the caller guarantees it is inside the grid
  /// (`-margin <= x < nx + margin`, likewise y and z).
  inline unsigned int index(plint x, plint y, plint z) const {
    return (z + margin) + gz * ((y + margin) + gy * (x + margin));
  }
  /// First particle index of node @p node (see class description).
  inline const unsigned int * begin(unsigned int node) const { return particleIndices.data() + nodeStart[node]; }
  /// One past the last particle index of node @p node.
  inline const unsigned int * end(unsigned int node) const { return particleIndices.data() + nodeStart[node + 1]; }
  /// Number of particles binned in node @p node.
  inline unsigned int count(unsigned int node) const { return nodeStart[node + 1] - nodeStart[node]; }
  /// Nodes of the block along each axis (without the margin).
  inline plint getNx() const { return nx; }
  inline plint getNy() const { return ny; }
  inline plint getNz() const { return nz; }
  /// Layers of nodes the grid covers around the block.
  inline plint getMargin() const { return margin; }

private:
  plint nx = 0, ny = 0, nz = 0, margin = 0;
  plint gx = 0, gy = 0, gz = 0;              ///< nodes of the grid per axis, margin included
  std::vector<unsigned int> nodeStart;       ///< gx*gy*gz+1 offsets into particleIndices
  std::vector<unsigned int> particleIndices; ///< particle indices, grouped per node
  std::vector<unsigned int> nodeOfParticle;  ///< scratch: node of each particle (or sentinel)
};

/**
 * @brief Accumulate the pairwise inter-cell repulsion force into
 * `sv.force_repulsion` of all binned particles.
 *
 * For every pair of particles of *different* cells that lie in the same or in
 * neighbouring grid nodes and are closer than @p r_cutoff, a force of
 * magnitude `r_const * r_cutoff / distance` is applied along the connecting
 * line, with equal and opposite contributions to both particles (each pair is
 * visited exactly once). Pairs further apart than one grid node are not found,
 * so @p r_cutoff should not exceed one lattice spacing.
 *
 * Every node of the grid, its margin included, is visited, so a particle in
 * a node of the block gets the force of every partner within one node of it
 * when the grid has a margin of at least 1 (partners outside the grid are
 * not seen). Pairs are visited in the order of their first node (x, then y,
 * then z ascending).
 *
 * The caller resets `force_repulsion` beforehand. Coincident particles
 * (distance 0) yield a non-finite force; this is not checked.
 *
 * @param[in,out] particles  Particle vector the grid was built from.
 * @param[in] grid           Grid built from @p particles.
 * @param[in] r_const        Force constant [lattice force units].
 * @param[in] r_cutoff       Cut-off distance [lattice units].
 */
void computePairRepulsion(std::vector<HemoCellParticle> & particles, const ParticleGrid & grid, T r_const, T r_cutoff);

}
#endif // HEMO_PARTICLEGRID_H
