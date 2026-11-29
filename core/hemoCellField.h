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
#ifndef HEMOCELLFIELD_H
#define HEMOCELLFIELD_H

namespace hemo {
class HemoCellField;
class PorousMedium;
}
#include "config.h"
#include "constant_defaults.h"
#include "cellMechanics.h"
#include "meshMetrics.h"
#include "hemoCellFields.h"
#include "hemoCellParticle.h"

#include "multiBlock/multiBlockLattice3D.hh"
#include "particles/multiParticleField3D.hh"

namespace hemo {
/*contains information about one particular cellfield, structlike*/
class HemoCellField {
  static std::vector<int> default_output;

public:
  HemoCellField(HemoCellFields & cellFields_, std::string & name_, unsigned int ctype_, int contructType);
  ~HemoCellField();
  T getVolumeFraction();
  //ShellModel3D<T> * model;
  plb::TriangularSurfaceMesh<T> & getMesh();
  std::string name;
  HemoCellFields & cellFields;
  std::vector<int> desiredOutputVariables;
  plb::TriangularSurfaceMesh<T> * meshElement = 0;
  plb::TriangleBoundary3D<T> * boundaryElement = 0;
  Config * materialCfg = 0;
  unsigned char ctype;

  int numVertex = 0;
  T volume = 0;
  T volumeFractionOfLspPerNode = 0;
  T restingCellVolume = 0;
  unsigned int timescale = 1;
  /// Minimum initial distance of cell vertices from solid nodes [micrometre], see HemoCell::setInitialMinimumDistanceFromSolid()
  T minimumDistanceFromSolid = 0;
  /// Number of cells listed in `<name>.pos` (set by loadParticles()).
  plint cellsInPositionFile = 0;
  /// Cells of `<name>.pos` centred in the domain that cross a periodic
  /// boundary and were not placed because image placement is off (see
  /// HemoCell::setPlaceCellsAcrossPeriodicBoundaries()); set by loadParticles()
  /// on the main rank.
  plint cellsCrossingPeriodicBoundary = 0;
  bool outputTriangles = false;
  std::vector<hemo::Array<plint, 3>> triangle_list;
  void (*kernelMethod)(plb::BlockLattice3D<T, DESCRIPTOR> &, HemoCellParticle &);
  plb::MultiParticleField3D<HemoCellParticleField> * getParticleField3D();
  plb::MultiBlockLattice3D<T, DESCRIPTOR> * getFluidField3D();
  /// Total number of cells of this type in the simulation. Collective: all
  /// ranks must call it (it synchronises the particle envelopes).
  int getNumberOfCells_Global();
  /// Name used for the output files and datasets of this cell type: the
  /// name without a leading directory (e.g. "RBC" for "cells/RBC").
  std::string getIdentifier();
  plb::MultiParticleField3D<HemoCellParticleField> * getParticleArg();
  void setOutputVariables(const std::vector<int> &);
  CellMechanics * mechanics = 0;
  void statistics();
  /* position is in micrometers, so we still have to convert it*/
  void addSingleCell(hemo::Array<T, 3> position, plint cellId);
  hemo::Array<T, 6> getOriginalBoundingBox();
  plb::MeshMetrics<T> * meshmetric = 0;
  bool doSolidifyMechanics = false;
  /// Binding of this cell type to binding nodes (HemoCell::enableSolidifyMechanics()).
  struct Binding {
    /// `<bindingDistance>` [lattice units]: a vertex within it of a binding node can bind.
    T distance = 0;
    /// `<shearThreshold>`, `<shearMax>` [1/s]: the shear-rate window at the vertex' node.
    T shearMin = 0, shearMax = 0;
    /// `<boundSolidFraction>`: solid fraction added to every node the bound cell deposits.
    T solidFraction = 1;
    /// Porous component (`<boundComponent>`, default "platelet") that receives the deposit.
    int component = -1;
  } binding;
  /**
   * @brief Read the binding settings of `<MaterialModel>` of this type's XML
   * file and convert them to lattice units: `<bindingDistance>` [micrometre]
   * (or the former `<distanceThreshold>` [lattice units], with a deprecation
   * warning), at most the lattice envelope width; optional `<shearThreshold>`
   * (default 0) and `<shearMax>` (default infinite) [1/s]; optional
   * `<boundSolidFraction>` (0, 1] (default 1) and `<boundComponent>`. Fatal
   * error for missing or invalid values. Not collective.
   */
  void readBindingSettings(PorousMedium & porous);
  bool doInteriorViscosity = false;
  T interiorViscosityTau = 1.0;
  plb::Dynamics<T, DESCRIPTOR> * innerViscosityDynamics = 0;
};
}

#endif /* HEMOCELLFIELD_H */
