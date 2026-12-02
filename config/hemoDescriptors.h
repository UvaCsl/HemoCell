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
#ifndef HEMOCELL_DESCRIPTORS_H
#define HEMOCELL_DESCRIPTORS_H

// externalForceTemplates.h needs the descriptors of its 2D and 3D
// specialisations and dynamicsTemplates.h to be declared first.
#include "latticeBoltzmann/nearestNeighborLattices2D.h"
#include "latticeBoltzmann/nearestNeighborLattices3D.h"
#include "latticeBoltzmann/dynamicsTemplates.h"
#include "latticeBoltzmann/externalForceTemplates.h"
// latticeTemplates.h uses ImplicitGrid3D (atomicBlock/blockLattice3D.h, from
// the HemoCell patch of Palabos) before it includes its declaration.
namespace plb {
template <typename T, template <typename U> class Descriptor>
struct ImplicitGrid3D;
}
#include "latticeBoltzmann/latticeTemplates.h"

namespace hemo {
namespace descriptors {

/**
 * @brief External scalars of every fluid node: the force and the porous resistance.
 *
 * - force (3 scalars from forceBeginsAt): the acceleration of all forces on the
 *   fluid except the porous drag (IBM spreading, body force), in lattice
 *   units, as with Palabos' Force3dDescriptor; iterate() resets it.
 * - resistance (1 scalar at resistanceBeginsAt): the dimensionless drag rate
 *   alpha = nu dt / K of a porous medium (nu kinematic viscosity [m^2/s], dt
 *   time step [s], K permeability [m^2]); 0 in free fluid. Only
 *   hemo::GuoDarcyBGKdynamics reads it; the force reset leaves it unchanged.
 */
struct ForcePorous3dDescriptor {
  static const int numScalars = 4;
  static const int numSpecies = 2;
  static const int forceBeginsAt = 0;
  static const int sizeOfForce = 3;
  static const int resistanceBeginsAt = 3;
  static const int sizeOfResistance = 1;
};

struct ForcePorous3dDescriptorBase {
  typedef ForcePorous3dDescriptor ExternalField;
};

/**
 * @brief The fluid descriptor of HemoCell (DESCRIPTOR): D3Q19 with a force and
 * a porous resistance per node (ForcePorous3dDescriptor).
 *
 * It keeps Palabos' D3Q19 base, so the D3Q19 specialisations of the moment and
 * collision templates apply, and the Guo force term and the streaming use the
 * specialisations of ForcedD3Q19Descriptor (below), so a lattice of this
 * descriptor does the same arithmetic as a ForcedD3Q19Descriptor lattice:
 * built with -ffp-contract=off the results are the same bit for bit; with the
 * multiply-add contraction GCC applies to C++ by default they can differ at
 * round-off level between the two builds. One node costs one double (8
 * bytes) more than with ForcedD3Q19Descriptor.
 */
template <typename T>
struct ForcedPorousD3Q19Descriptor : public plb::descriptors::D3Q19DescriptorBase<T>,
                                     public ForcePorous3dDescriptorBase {
  static const char name[];
};

template <typename T>
const char ForcedPorousD3Q19Descriptor<T>::name[] = "ForcedPorousD3Q19";

} // namespace descriptors
} // namespace hemo

namespace plb {
/*
 * Palabos specialises the external-force templates (Guo force term and
 * others) for exactly ForcedD3Q19Descriptor; any other descriptor gets the
 * generic loops, which are slower and round differently. These functions work
 * on the raw populations and external scalars and read the force from
 * forceBeginsAt, which both descriptors place at 0, so the specialisation is
 * reused as it is.
 */
template <typename T>
struct externalForceTemplatesImpl<T, hemo::descriptors::ForcedPorousD3Q19Descriptor<T>>
    : public externalForceTemplatesImpl<T, descriptors::ForcedD3Q19Descriptor<T>> {
  static_assert(hemo::descriptors::ForcedPorousD3Q19Descriptor<T>::ExternalField::forceBeginsAt ==
                    descriptors::ForcedD3Q19Descriptor<T>::ExternalField::forceBeginsAt,
                "the reused force templates read the force at the same offset");
};

/*
 * Streaming (swap and stream) of the in-place collide-and-stream loop:
 * Palabos unrolls it for D3Q19Descriptor and ForcedD3Q19Descriptor only and
 * loops over the velocity set otherwise. The same unrolled form, for the
 * same D3Q19 velocity set (populations iPop and iPop + 9 are opposite). It
 * only moves populations, so it does not change any result.
 */
template <typename T>
struct latticeTemplates<T, hemo::descriptors::ForcedPorousD3Q19Descriptor> {
  static void swapAndStreamCell(ImplicitGrid3D<T, hemo::descriptors::ForcedPorousD3Q19Descriptor> & grid, plint iX,
                                plint iY, plint iZ, plint nX, plint nY, plint nZ, plint iPop, T & fTmp) {
    fTmp = grid(iX, iY, iZ)[iPop];
    grid(iX, iY, iZ)[iPop] = grid(iX, iY, iZ)[iPop + 9];
    grid(iX, iY, iZ)[iPop + 9] = grid(nX, nY, nZ)[iPop];
    grid(nX, nY, nZ)[iPop] = fTmp;
  }

  static void swapAndStream3D(ImplicitGrid3D<T, hemo::descriptors::ForcedPorousD3Q19Descriptor> & grid, plint iX,
                              plint iY, plint iZ) {
    T fTmp;
    swapAndStreamCell(grid, iX, iY, iZ, iX - 1, iY, iZ, 1, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX, iY - 1, iZ, 2, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX, iY, iZ - 1, 3, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX - 1, iY - 1, iZ, 4, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX - 1, iY + 1, iZ, 5, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX - 1, iY, iZ - 1, 6, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX - 1, iY, iZ + 1, 7, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX, iY - 1, iZ - 1, 8, fTmp);
    swapAndStreamCell(grid, iX, iY, iZ, iX, iY - 1, iZ + 1, 9, fTmp);
  }
};
} // namespace plb

#endif
