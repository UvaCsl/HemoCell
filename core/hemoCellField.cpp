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
#include "hemoCellField.h"
#include "immersedBoundaryMethod.h"
#include "config.h"
#include "logfile.h"
#include "hemoCellParticleField.h"
#include "readPositionsBloodCells.h"
#include "meshMetrics.h"
#include "meshGeneratingFunctions.h"
#include "cellInfo.h"
#include "porousMedium.h"
#include "xmlChecks.h"
#include "hemocell.h"

#include <climits>
#include <limits>

using namespace std;
using namespace plb;

using namespace hemo;

//HemoCellField
HemoCellField::HemoCellField(HemoCellFields & cellFields_, string & name_, unsigned int ctype_, int constructType)
    : name(name_), cellFields(cellFields_), desiredOutputVariables(default_output), ctype(ctype_) {
  if (ctype_ > UCHAR_MAX) { fatal("(AddCellType) At most ", UCHAR_MAX + 1, " cell types are supported."); }

  string materialXML = name + ".xml";
  materialCfg = new Config(materialXML.c_str());

  T aspectRatio = 0.3;
  if (constructType == ELLIPSOID_FROM_SPHERE) {
    aspectRatio = (*materialCfg)["MaterialModel"]["aspectRatio"].read<T>();
  }

  if (constructType == STRING_FROM_VERTEXES) {
    fatal("(AddCellType) STRING_FROM_VERTEXES is not supported anymore.");
  } else {
    try {
      boundaryElement = new TriangleBoundary3D<T>(constructMeshElement(
          constructType, (*materialCfg)["MaterialModel"]["radius"].read<T>() / param::dx, 0, param::dx,
          (*materialCfg)["MaterialModel"]["StlFile"].read<string>(), plb::Array<T, 3>(0., 0., 0.), aspectRatio));
    } catch (std::invalid_argument & exeption) {
      boundaryElement = new TriangleBoundary3D<T>(
          constructMeshElement(constructType, (*materialCfg)["MaterialModel"]["radius"].read<T>() / param::dx,
                               (*materialCfg)["MaterialModel"]["minNumTriangles"].read<T>(), param::dx, string(""),
                               plb::Array<T, 3>(0., 0., 0.), aspectRatio));
    }
    meshElement = new TriangularSurfaceMesh<T>(boundaryElement->getMesh());
  }


  numVertex = meshElement->getNumVertices();
  std::vector<int>::iterator it =
      std::find(desiredOutputVariables.begin(), desiredOutputVariables.end(), OUTPUT_TRIANGLES);
  if (it != desiredOutputVariables.end()) {
    desiredOutputVariables.erase(it);
    outputTriangles = true;
  }

  for (plint iTriangle = 0; iTriangle < meshElement->getNumTriangles(); iTriangle++) {
    triangle_list.push_back({meshElement->getVertexId(iTriangle, 0), meshElement->getVertexId(iTriangle, 1),
                             meshElement->getVertexId(iTriangle, 2)});
  }
  meshmetric = new MeshMetrics<T>(*meshElement);

  kernelMethod = interpolationCoefficientsPhi2;

  try {
    string materialXML = name + ".xml";
    hemo::Config materialCfg(materialXML.c_str());
    try {
      volume = materialCfg["MaterialModel"]["Volume"].read<T>();
      volumeFractionOfLspPerNode = (volume / numVertex) / pow(param::dx * 1e6, 3);
    } catch (std::invalid_argument & exeption) {
      hlog << "(HemoCell) (WARNING) (AddCellType) Volume of celltype " << name << " not present, volume set to zero"
           << endl;
    }
    try {
      interiorViscosityTau = materialCfg["MaterialModel"]["viscosityRatio"].read<T>() * (param::tau - 0.5) + 0.5;
    } catch (std::invalid_argument & e) {}
    try {
      doInteriorViscosity = materialCfg["MaterialModel"]["enableInteriorViscosity"].read<bool>();
      if (doInteriorViscosity) {
#ifdef INTERIOR_VISCOSITY
        hlog << "(HemoCell) (AddCellType) (" << name << ") Enabling interior viscosity" << endl;
        double omegaInt = 1.0 / interiorViscosityTau;
        innerViscosityDynamics = cellFields.lattice->getBackgroundDynamics().clone();
        innerViscosityDynamics->setOmega(omegaInt);
        global.enableInteriorViscosity = true;
#else
        fatal("(AddCellType) (", name,
              ") enableInteriorViscosity needs a library built with INTERIOR_VISCOSITY (hemocell_interior_viscosity).");
#endif
      }
    } catch (std::invalid_argument & e) {}
  } catch (std::invalid_argument & e) {}
}
HemoCellField::~HemoCellField() {
  if (innerViscosityDynamics) { delete innerViscosityDynamics; }
  if (mechanics) { delete mechanics; }
  if (meshmetric) { delete meshmetric; }
  if (meshElement) { delete meshElement; }
  if (boundaryElement) { delete boundaryElement; }
  if (materialCfg) { delete materialCfg; }
}
void HemoCellField::setOutputVariables(const vector<int> & outputs) {
  desiredOutputVariables = outputs;
  std::vector<int>::iterator it =
      std::find(desiredOutputVariables.begin(), desiredOutputVariables.end(), OUTPUT_TRIANGLES);
  if (it != desiredOutputVariables.end()) {
    desiredOutputVariables.erase(it);
    outputTriangles = true;
  } else {
    outputTriangles = false;
  }
}

hemo::Array<T, 6> HemoCellField::getOriginalBoundingBox() {
  hemo::Array<T, 6> bb;
  bb[0] = bb[1] = meshElement->getVertex(0)[0];
  bb[2] = bb[3] = meshElement->getVertex(0)[1];
  bb[4] = bb[5] = meshElement->getVertex(0)[2];

  for (long int i = 0; i < meshElement->getNumVertices(); i++) {
    const hemo::Array<T, 3> vertex(meshElement->getVertex(i));
    if (bb[0] > vertex[0]) { bb[0] = vertex[0]; }
    if (bb[1] < vertex[0]) { bb[1] = vertex[0]; }
    if (bb[2] > vertex[1]) { bb[2] = vertex[1]; }
    if (bb[3] < vertex[1]) { bb[3] = vertex[1]; }
    if (bb[4] > vertex[2]) { bb[4] = vertex[2]; }
    if (bb[5] < vertex[2]) { bb[5] = vertex[2]; }
  }
  return bb;
}

// position is in micrometers, so we still have to convert it
void HemoCellField::addSingleCell(hemo::Array<T, 3> position, plint cellId) {
  fatal("HemoCellField::addSingleCell() is not implemented.");
}

void HemoCellField::statistics() {
  hlog << "Cellfield  (+ material model) of " << name << std::endl;
  hlog << "  Volume :" << volume << " µm³ VolumeFraction of lsp per fluid node: " << volumeFractionOfLspPerNode << " %"
       << endl;
  hlog << "  Nvertex: " << numVertex << endl;
  mechanics->statistics();
}

plb::MultiParticleField3D<HemoCellParticleField> * HemoCellField::getParticleArg() {
  return cellFields.immersedParticles;
}
int HemoCellField::getNumberOfCells_Global() {
  // Collective: counts cells of this type whose centre lies on each rank.
  return CellInformationFunctionals::getNumberOfCellsFromType(&cellFields.hemocell, name);
}
std::string HemoCellField::getIdentifier() {
  // The name may include the directory of the <name>.xml and .pos files.
  const std::string::size_type slash = name.find_last_of('/');
  return slash == std::string::npos ? name : name.substr(slash + 1);
}
vector<int> HemoCellField::default_output({OUTPUT_POSITION});
plb::MultiParticleField3D<HemoCellParticleField> * HemoCellField::getParticleField3D() {
  return cellFields.immersedParticles;
}
plb::MultiBlockLattice3D<T, DESCRIPTOR> * HemoCellField::getFluidField3D() {
  return cellFields.lattice;
}
plb::TriangularSurfaceMesh<T> & HemoCellField::getMesh() {
  return *meshElement;
}

namespace hemo {
void HemoCellField::readBindingSettings(PorousMedium & porous) {
  XMLElement material = mechanics->cfg["MaterialModel"];
  auto has = [&material](const char * name) { return material.getOrig()->FirstChildElement(name) != nullptr; };
  auto read = [&material, this](const char * name) {
    try {
      return material[name].read<T>();
    } catch (const std::invalid_argument & e) { fatal("(Binding) ", name, " of ", this->name, ": ", e.what()); }
  };
  const std::string who = "(Binding) " + name + ":";
  binding.mode = Binding::Direct;
  if (has("Binding")) {
    XMLElement block = material["Binding"];
    xmlChecks::checkChildren(block,
                             {"mode", "tetherForce", "tetherRange", "tetherFriction", "tetherShearMin",
                              "tetherShearMax", "minTetheredVertices", "arrestSpeed", "arrestTime"},
                             who.c_str());
    const std::string mode = xmlChecks::readOptional<std::string>(block, "mode", "direct", who.c_str());
    if (mode == "tethered") {
      binding.mode = Binding::Tethered;
    } else if (mode != "direct") {
      fatal(who, " <Binding><mode> must be direct or tethered, not ", mode, ".");
    }
    if (binding.mode == Binding::Tethered) {
      readTetherSettings(block);
    } else {
      for (tinyxml2::XMLElement * child = block.getOrig()->FirstChildElement(); child;
           child = child->NextSiblingElement()) {
        if (std::string(child->Name()) != "mode") {
          hlog << "(Binding) WARNING: " << name << ": <Binding><" << child->Name()
               << "> is used only in the mode tethered." << std::endl;
        }
      }
    }
  }

  if (binding.mode == Binding::Direct) {
    if (has("bindingDistance")) {
      binding.distance = read("bindingDistance") * 1e-6 / param::dx;
    } else if (has("distanceThreshold")) {
      binding.distance = read("distanceThreshold");
      hlog << "(Binding) WARNING: " << name << ": <distanceThreshold> (lattice units) is deprecated; use "
           << "<bindingDistance> in micrometres (" << binding.distance * param::dx * 1e6 << ")." << std::endl;
    } else {
      fatal("(Binding) ", name, ": <MaterialModel> needs <bindingDistance> [micrometre] to bind.");
    }
    const T envelope = cellFields.hemocell.domain_lattice->getMultiBlockManagement().getEnvelopeWidth();
    if (!(binding.distance > 0) || binding.distance > envelope) {
      fatal("(Binding) ", name, ": the binding distance (", binding.distance * param::dx * 1e6,
            " um) must be positive and at most the fluid envelope (", envelope, " lattice spacings, ",
            envelope * param::dx * 1e6, " um), within which a block sees the binding nodes of its neighbours.");
    }
    binding.shearMin = has("shearThreshold") ? read("shearThreshold") : 0;
    binding.shearMax = has("shearMax") ? read("shearMax") : std::numeric_limits<T>::infinity();
    if (!(binding.shearMin >= 0) || !(binding.shearMax >= binding.shearMin)) {
      fatal("(Binding) ", name, ": need 0 <= <shearThreshold> <= <shearMax> [1/s], not ", binding.shearMin, " and ",
            binding.shearMax, ".");
    }
  } else {
    for (const char * unused : {"bindingDistance", "distanceThreshold", "shearThreshold", "shearMax"}) {
      if (has(unused)) {
        hlog << "(Binding) WARNING: " << name << ": <" << unused
             << "> is not used in the binding mode tethered (the arrest criterion decides)." << std::endl;
      }
    }
  }
  binding.solidFraction = has("boundSolidFraction") ? read("boundSolidFraction") : 1;
  if (!(binding.solidFraction > 0 && binding.solidFraction <= 1)) {
    fatal("(Binding) ", name, ": <boundSolidFraction> must be in (0, 1], not ", binding.solidFraction, ".");
  }
  std::string component = "platelet";
  if (has("boundComponent")) {
    try {
      component = material["boundComponent"].read<std::string>();
    } catch (const std::invalid_argument & e) { fatal("(Binding) ", name, ": ", e.what()); }
  }
  binding.component = porous.component(component);
  if (has("solidifyThreshold")) {
    hlog << "(Binding) WARNING: " << name << ": <solidifyThreshold> is not used." << std::endl;
  }
  if (binding.mode == Binding::Direct) {
    hlog << "(Binding) " << name << " binds within " << binding.distance * param::dx * 1e6 << " um ("
         << binding.distance << " lattice spacings) of binding nodes at shear rates from " << binding.shearMin << " to "
         << binding.shearMax << " 1/s, depositing solid fraction " << binding.solidFraction << " of " << component
         << " in the nodes it covers." << std::endl;
  } else {
    hlog << "(Binding) " << name << " is tethered to anchor nodes (next to binding nodes) and binds once arrested, "
         << "depositing solid fraction " << binding.solidFraction << " of " << component << " in the nodes it covers."
         << std::endl;
  }
}

void HemoCellField::readTetherSettings(XMLElement & block) {
  const std::string who = "(Binding) " + name + ":";
  const char * w = who.c_str();
  if (!(param::dx > 0) || !(param::dt > 0) || !(param::df > 0) || !(param::dm > 0)) {
    fatal(who, " compute the lattice parameters (param::lbm_*_parameters()) before enabling binding.");
  }
  const T force = xmlChecks::readRequired<T>(block, "tetherForce", w);
  const T range = xmlChecks::readRequired<T>(block, "tetherRange", w);
  const T friction = xmlChecks::readOptional<T>(block, "tetherFriction", 0, w);
  const T shearMin = xmlChecks::readOptional<T>(block, "tetherShearMin", 0, w);
  const T shearMax = xmlChecks::readOptional<T>(block, "tetherShearMax", std::numeric_limits<T>::infinity(), w);
  const plint minimum = xmlChecks::readOptional<plint>(block, "minTetheredVertices", 3, w);
  const T speed = xmlChecks::readRequired<T>(block, "arrestSpeed", w);
  const T time = xmlChecks::readRequired<T>(block, "arrestTime", w);
  if (!(force >= 0)) { fatal(who, " <tetherForce> [pN] must be >= 0, not ", force, "."); }
  // The neighbour search visits the 3 x 3 x 3 nodes around an anchor.
  const T dxMicrometre = param::dx * 1e6;
  if (!(range > 0) || range > dxMicrometre * (1 + 1e-12)) {
    fatal(who, " <tetherRange> [um] must be positive and at most dx (", dxMicrometre, " um), not ", range, ".");
  }
  if (!(friction >= 0)) { fatal(who, " <tetherFriction> [pN s/um] must be >= 0, not ", friction, "."); }
  if (!(shearMin >= 0) || !(shearMax >= shearMin)) {
    fatal(who, " need 0 <= <tetherShearMin> <= <tetherShearMax> [1/s], not ", shearMin, " and ", shearMax, ".");
  }
  if (minimum < 1 || minimum > numVertex) {
    fatal(who, " <minTetheredVertices> must be between 1 and the number of vertices of a cell (", numVertex, "), not ",
          minimum, ".");
  }
  if (!(speed >= 0)) { fatal(who, " <arrestSpeed> [m/s] must be >= 0, not ", speed, "."); }
  if (!(time >= 0)) { fatal(who, " <arrestTime> [s] must be >= 0, not ", time, "."); }
  binding.tetherForce = force * 1e-12 / param::df;
  binding.tetherRange = range * 1e-6 / param::dx;
  // pN s/um = 1e-6 kg/s; a force per velocity in lattice units is kg/s * dt / dm.
  binding.tetherFriction = friction * 1e-6 * param::dt / param::dm;
  binding.tetherShearMin = shearMin;
  binding.tetherShearMax = shearMax;
  binding.minTetheredVertices = minimum;
  binding.arrestSpeed = speed * param::dt / param::dx;
  binding.arrestTime = time;
}
} // namespace hemo
