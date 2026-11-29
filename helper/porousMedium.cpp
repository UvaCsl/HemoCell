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
#include "porousMedium.h"
#include "hemocell.h"
#include "porousDynamics.h"
#include "palabos3D.h"
#include "palabos3D.hh"

#include <cctype>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>

namespace hemo {

const T PorousMedium::maximumResistance = 1e9;
const T PorousMedium::defaultWallResistance = 1e3;
// Established by tests/validation/porous/test_porous_validation.cpp (V9).
const T PorousMedium::validatedWallResistance = 1e4;

namespace {
const T infinity = std::numeric_limits<T>::infinity();
const int resistanceAt = DESCRIPTOR<T>::ExternalField::resistanceBeginsAt;

std::string trimmed(const std::string & text) {
  const std::string::size_type first = text.find_first_not_of(" \t\n\r");
  if (first == std::string::npos) { return ""; }
  return text.substr(first, text.find_last_not_of(" \t\n\r") - first + 1);
}

void requirePositive(T value, const std::string & where) {
  if (!(value > 0) || !std::isfinite(value)) { fatal("(PorousMedium) ", where, " must be positive, not ", value, "."); }
}

void requireFraction(T value, const std::string & where) {
  if (!(value > 0 && value <= 1)) { fatal("(PorousMedium) ", where, " must be in (0, 1], not ", value, "."); }
}

template <typename V>
V readRequired(XMLElement & element, const char * name) {
  try {
    return element[name].read<V>();
  } catch (const std::invalid_argument & error) { fatal("(PorousMedium) ", error.what()); }
}

template <typename V>
V readOptional(XMLElement & element, const char * name, V fallback) {
  if (!element.getOrig()->FirstChildElement(name)) { return fallback; }
  return readRequired<V>(element, name);
}

// Fatal error for a child of `element` that is not in `allowed`: a misspelt
// setting would otherwise be ignored without notice.
void checkChildren(XMLElement & element, const std::set<std::string> & allowed) {
  for (tinyxml2::XMLElement * child = element.getOrig()->FirstChildElement(); child;
       child = child->NextSiblingElement()) {
    if (!allowed.count(child->Name())) {
      std::ostringstream names;
      for (const std::string & name : allowed) { names << " <" << name << ">"; }
      fatal("(PorousMedium) ", element.path(), " has an unknown element <", child->Name(), ">; known:", names.str(),
            ".");
    }
  }
}

std::string text(T value) {
  std::ostringstream stream;
  stream << value;
  return stream.str();
}
} // namespace

// ---------------------------------------------------------------- laws

LinearPermeability::LinearPermeability(T referencePermeability_, T referenceSolidFraction_)
    : referencePermeability(referencePermeability_), referenceSolidFraction(referenceSolidFraction_) {
  requirePositive(referencePermeability, "linear permeability law: the reference permeability");
  requireFraction(referenceSolidFraction, "linear permeability law: the reference solid fraction");
}

T LinearPermeability::inversePermeability(T phi) const {
  return (phi / referenceSolidFraction) / referencePermeability;
}

std::string LinearPermeability::description() const {
  return "linear, K = " + text(referencePermeability) + " m^2 at solid fraction " + text(referenceSolidFraction);
}

KozenyCarmanPermeability::KozenyCarmanPermeability(T diameter_, T sphericity_, T constant_)
    : diameter(diameter_), sphericity(sphericity_), constant(constant_) {
  requirePositive(diameter, "Kozeny-Carman permeability law: the diameter");
  requireFraction(sphericity, "Kozeny-Carman permeability law: the sphericity");
  requirePositive(constant, "Kozeny-Carman permeability law: the constant");
}

T KozenyCarmanPermeability::inversePermeability(T phi) const {
  if (phi <= 0) { return 0; }
  if (phi >= 1) { return infinity; }
  const T porosity = 1 - phi;
  return constant * phi * phi / (sphericity * sphericity * diameter * diameter * porosity * porosity * porosity);
}

std::string KozenyCarmanPermeability::description() const {
  return "Kozeny-Carman, K = Psi^2 d^2 (1 - phi)^3 / (C phi^2), d = " + text(diameter) +
         " m, Psi = " + text(sphericity) + ", C = " + text(constant);
}

DaviesPermeability::DaviesPermeability(T fibreRadius_) : fibreRadius(fibreRadius_) {
  requirePositive(fibreRadius, "Davies permeability law: the fibre radius");
}

T DaviesPermeability::inversePermeability(T phi) const {
  if (phi <= 0) { return 0; }
  return 16 * phi * std::sqrt(phi) * (1 + 56 * phi * phi * phi) / (fibreRadius * fibreRadius);
}

std::string DaviesPermeability::description() const {
  return "Davies, K = a^2 / (16 phi^1.5 (1 + 56 phi^3)), a = " + text(fibreRadius) + " m";
}

ImpermeableLaw::ImpermeableLaw(T referenceSolidFraction_) : referenceSolidFraction(referenceSolidFraction_) {
  requireFraction(referenceSolidFraction, "impermeable law: the solid fraction");
}

T ImpermeableLaw::inversePermeability(T phi) const {
  return phi >= referenceSolidFraction ? infinity : 0;
}

std::string ImpermeableLaw::description() const {
  return "impermeable from solid fraction " + text(referenceSolidFraction);
}

std::unique_ptr<PermeabilityLaw> permeabilityLawFromXML(XMLElement & component) {
  const std::string law = readRequired<std::string>(component, "permeabilityLaw");
  const std::string where = component.path();
  std::set<std::string> allowed = {"name", "permeabilityLaw", "bindsPlatelets"};
  std::unique_ptr<PermeabilityLaw> result;
  if (law == "linear") {
    allowed.insert({"referencePermeability", "referenceSolidFraction"});
    const T permeability = readRequired<T>(component, "referencePermeability");
    const T fraction = readRequired<T>(component, "referenceSolidFraction");
    requirePositive(permeability, where + "/referencePermeability");
    requireFraction(fraction, where + "/referenceSolidFraction");
    result.reset(new LinearPermeability(permeability, fraction));
  } else if (law == "kozenyCarman") {
    allowed.insert({"diameter", "sphericity", "kozenyConstant"});
    const T diameter = readRequired<T>(component, "diameter");
    const T sphericity = readOptional<T>(component, "sphericity", 1);
    const T constant = readOptional<T>(component, "kozenyConstant", 180);
    requirePositive(diameter, where + "/diameter");
    requireFraction(sphericity, where + "/sphericity");
    requirePositive(constant, where + "/kozenyConstant");
    result.reset(new KozenyCarmanPermeability(diameter, sphericity, constant));
  } else if (law == "davies") {
    allowed.insert("fibreRadius");
    const T radius = readRequired<T>(component, "fibreRadius");
    requirePositive(radius, where + "/fibreRadius");
    result.reset(new DaviesPermeability(radius));
  } else if (law == "impermeable") {
    allowed.insert("referenceSolidFraction");
    const T fraction = readRequired<T>(component, "referenceSolidFraction");
    requireFraction(fraction, where + "/referenceSolidFraction");
    result.reset(new ImpermeableLaw(fraction));
  } else {
    fatal("(PorousMedium) ", where, "/permeabilityLaw: unknown law \"", law,
          "\" (linear, kozenyCarman, davies, impermeable).");
  }
  checkChildren(component, allowed);
  return result;
}

// ---------------------------------------------------------------- PorousMedium

PorousMedium::PorousMedium(HemoCellFields & fields_, Config & cfg) : fields(fields_) {
  HemoCell & hemocell = fields.hemocell;
  if (!hemocell.domain_lattice) { fatal("(PorousMedium) Create the lattice before the porous medium."); }
  if (global.enableInteriorViscosity) {
    fatal("(PorousMedium) The porous medium cannot be combined with interior viscosity yet: interior viscosity "
          "resets the dynamics of nodes inside cells, which could turn clot walls back into fluid.");
  }
  const int guoDarcy = GuoDarcyBGKdynamics<T, DESCRIPTOR>(1.).getId();
  if (hemocell.domain_lattice->getBackgroundDynamics().getId() != guoDarcy) {
    fatal("(PorousMedium) The lattice dynamics are not hemo::GuoDarcyBGKdynamics, so the porous medium would have "
          "no effect. Create the lattice with HemoCell::initializeLattice() or initializeLatticeFromFlagMatrix(), "
          "or pass hemo::newFluidDynamics(*cfg) as its background dynamics.");
  }
  if (!(param::dt > 0) || !(param::nu_p > 0)) {
    fatal("(PorousMedium) Compute the lattice parameters (param::lbm_*_parameters()) first.");
  }
  nuDt = param::nu_p * param::dt;

  XMLElement section = cfg["porousMedium"];
  checkChildren(section, {"wallResistance", "wallUpdateEvery", "protectCells", "component"});
  alphaWall = readOptional<T>(section, "wallResistance", defaultWallResistance);
  if (!(alphaWall > 0) || alphaWall > validatedWallResistance) {
    fatal("(PorousMedium) ", section.path(), "/wallResistance must be positive and at most ", validatedWallResistance,
          " (the largest resistance for which the drag scheme is validated), not ", alphaWall, ".");
  }
  const plint every = readOptional<plint>(section, "wallUpdateEvery", 0);
  if (section.getOrig()->FirstChildElement("wallUpdateEvery")) {
    if (every < 1) {
      fatal("(PorousMedium) ", section.path(), "/wallUpdateEvery must be at least 1, not ", every, ".");
    }
    updateEvery = every;
  }
  protect = readOptional<bool>(section, "protectCells", true);

  clotWalls.reset(newField<int>(0));
  // The fields and the lattice must have the same blocks with the same
  // local coordinates (same management, same envelope width).
  for (plint bid : clotWalls->getLocalInfo().getBlocks()) {
    const plb::ScalarField3D<int> & field = clotWalls->getComponent(bid);
    const plb::BlockLattice3D<T, DESCRIPTOR> & block = hemocell.domain_lattice->getComponent(bid);
    if (field.getNx() != block.getNx() || field.getNy() != block.getNy() || field.getNz() != block.getNz() ||
        !(field.getLocation() == block.getLocation())) {
      fatal("(PorousMedium) The porous fields do not match the lattice blocks.");
    }
  }

  for (tinyxml2::XMLElement * child = section.getOrig()->FirstChildElement("component"); child;
       child = child->NextSiblingElement("component")) {
    XMLElement component(child);
    const std::string name = readRequired<std::string>(component, "name");
    std::unique_ptr<PermeabilityLaw> law = permeabilityLawFromXML(component);
    const bool binds = readOptional<bool>(component, "bindsPlatelets", false);
    addComponent(name, law.release(), binds);
  }
  logSettings();
}

PorousMedium::~PorousMedium() {}

template <typename V>
plb::MultiScalarField3D<V> * PorousMedium::newField(V initial) {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  const plb::MultiBlockManagement3D & management = lattice.getMultiBlockManagement();
  // A management of its own with the lattice's allocated envelope width: the
  // lattice's own communicates one layer only (changeEnvelopeWidth()).
  plb::MultiScalarField3D<V> * field = new plb::MultiScalarField3D<V>(
      plb::MultiBlockManagement3D(lattice.getSparseBlockStructure(), management.getThreadAttribution().clone(),
                                  management.getEnvelopeWidth(), management.getRefinementLevel()),
      plb::defaultMultiBlockPolicy3D().getBlockCommunicator(), plb::defaultMultiBlockPolicy3D().getCombinedStatistics(),
      plb::defaultMultiBlockPolicy3D().getMultiScalarAccess<V>(), initial);
  for (int axis = 0; axis < 3; axis++) { field->periodicity().toggle(axis, lattice.periodicity().get(axis)); }
  field->initialize();
  return field;
}

int PorousMedium::addComponent(const std::string & name, PermeabilityLaw * law, bool binds) {
  std::unique_ptr<PermeabilityLaw> owned(law);
  if (!owned) { fatal("(PorousMedium) Component ", name, " has no permeability law."); }
  if (name.empty() || name == "none") { fatal("(PorousMedium) A component needs a name (not \"", name, "\")."); }
  for (char c : name) {
    if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_')) {
      fatal("(PorousMedium) Component name \"", name,
            "\": use letters, digits and '_' only (it names files and datasets).");
    }
  }
  for (const Component & existing : components) {
    if (existing.name == name) { fatal("(PorousMedium) There is already a component named ", name, "."); }
  }
  Component added;
  added.name = name;
  added.law = std::move(owned);
  added.bindsPlatelets = binds;
  added.phi.reset(newField<T>(0));
  components.push_back(std::move(added));
  hlog << "(PorousMedium) Component " << name << ": " << components.back().law->description()
       << (binds ? ", binds platelets" : "") << ". " << std::endl;
  return int(components.size()) - 1;
}

int PorousMedium::component(const std::string & name) const {
  for (size_t i = 0; i < components.size(); i++) {
    if (components[i].name == name) { return int(i); }
  }
  fatal("(PorousMedium) There is no component named ", name, ".");
}

namespace {
void checkIndex(int component, int size) {
  if (component < 0 || component >= size) { fatal("(PorousMedium) There is no component ", component, "."); }
}
} // namespace

const std::string & PorousMedium::componentName(int c) const {
  checkIndex(c, numberOfComponents());
  return components[c].name;
}

const PermeabilityLaw & PorousMedium::permeabilityLaw(int c) const {
  checkIndex(c, numberOfComponents());
  return *components[c].law;
}

bool PorousMedium::bindsPlatelets(int c) const {
  checkIndex(c, numberOfComponents());
  return components[c].bindsPlatelets;
}

plb::MultiScalarField3D<T> & PorousMedium::solidFraction(int c) {
  checkIndex(c, numberOfComponents());
  return *components[c].phi;
}

void PorousMedium::setSolidFraction(int c, const plb::Box3D & domain, T value) {
  checkIndex(c, numberOfComponents());
  if (!(value >= 0 && value <= 1)) { fatal("(PorousMedium) A solid fraction must be in [0, 1], not ", value, "."); }
  plb::MultiScalarField3D<T> & field = *components[c].phi;
  for (plint bid : field.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(field.getMultiBlockManagement(), bid);
    plb::Box3D inside;
    if (!plb::intersect(bulk.getBulk(), domain, inside)) { continue; }
    const plb::Box3D local = bulk.toLocal(inside);
    plb::ScalarField3D<T> & block = field.getComponent(bid);
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) { block.get(x, y, z) = value; }
      }
    }
  }
  exchangeEnvelopes();
  refreshResistance();
}

void PorousMedium::setSolidFraction(int c, const std::function<T(plint, plint, plint)> & value) {
  checkIndex(c, numberOfComponents());
  plb::MultiScalarField3D<T> & field = *components[c].phi;
  for (plint bid : field.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(field.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    plb::ScalarField3D<T> & block = field.getComponent(bid);
    const plb::Dot3D location = block.getLocation();
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          const T phi = value(x + location.x, y + location.y, z + location.z);
          if (!(phi >= 0 && phi <= 1)) {
            fatal("(PorousMedium) A solid fraction must be in [0, 1], not ", phi, " (node ", x + location.x, " ",
                  y + location.y, " ", z + location.z, ").");
          }
          block.get(x, y, z) = phi;
        }
      }
    }
  }
  exchangeEnvelopes();
  refreshResistance();
}

void PorousMedium::exchangeEnvelopes() {
  for (Component & c : components) { c.phi->duplicateOverlaps(plb::modif::staticVariables); }
  clotWalls->duplicateOverlaps(plb::modif::staticVariables);
}

T PorousMedium::resistance(const T * phi) const {
  T inverse = 0;
  for (size_t c = 0; c < components.size(); c++) {
    if (phi[c] > 0) { inverse += components[c].law->inversePermeability(phi[c]); }
  }
  return nuDt * inverse;
}

void PorousMedium::refreshResistance() {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  const size_t n = components.size();
  std::vector<plb::ScalarField3D<T> *> phi(n);
  std::vector<const PermeabilityLaw *> laws(n);
  for (size_t c = 0; c < n; c++) { laws[c] = components[c].law.get(); }
  for (plint bid : clotWalls->getLocalInfo().getBlocks()) {
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    for (size_t c = 0; c < n; c++) { phi[c] = &components[c].phi->getComponent(bid); }
    for (plint x = 0; x < block.getNx(); x++) {
      for (plint y = 0; y < block.getNy(); y++) {
        for (plint z = 0; z < block.getNz(); z++) {
          plb::Cell<T, DESCRIPTOR> & cell = block.get(x, y, z);
          T alpha = 0;
          if (!cell.getDynamics().isBoundary()) {
            T inverse = 0;
            for (size_t c = 0; c < n; c++) {
              const T value = phi[c]->get(x, y, z);
              if (value > 0) { inverse += laws[c]->inversePermeability(value); }
            }
            alpha = nuDt * inverse;
            // Also catches +infinity (impermeable laws): alpha * u must stay finite.
            if (!(alpha < maximumResistance)) { alpha = maximumResistance; }
          }
          *cell.getExternal(resistanceAt) = alpha;
        }
      }
    }
  }
}

void PorousMedium::captureGeometryWalls() {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  geometryWalls.clear();
  for (plint bid : clotWalls->getLocalInfo().getBlocks()) {
    const plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    std::vector<char> walls(block.getNx() * block.getNy() * block.getNz());
    size_t i = 0;
    for (plint x = 0; x < block.getNx(); x++) {
      for (plint y = 0; y < block.getNy(); y++) {
        for (plint z = 0; z < block.getNz(); z++) { walls[i++] = block.get(x, y, z).getDynamics().isBoundary(); }
      }
    }
    geometryWalls.push_back(walls);
  }
  geometryCaptured = true;
}

std::vector<bool> PorousMedium::applyClotWalls() {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  const std::vector<plint> & blocks = clotWalls->getLocalInfo().getBlocks();
  std::vector<bool> changed(blocks.size(), false);
  for (size_t i = 0; i < blocks.size(); i++) {
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(blocks[i]);
    const plb::ScalarField3D<int> & walls = clotWalls->getComponent(blocks[i]);
    for (plint x = 0; x < block.getNx(); x++) {
      for (plint y = 0; y < block.getNy(); y++) {
        for (plint z = 0; z < block.getNz(); z++) {
          if (!walls.get(x, y, z) || block.get(x, y, z).getDynamics().isBoundary()) { continue; }
          // One object per node, as defineDynamics() of a domain does.
          plb::defineDynamics(block, x, y, z, new plb::BounceBack<T, DESCRIPTOR>(1.));
          *block.get(x, y, z).getExternal(resistanceAt) = 0;
          changed[i] = true;
        }
      }
    }
  }
  return changed;
}

void PorousMedium::rebuildCaches(const std::vector<bool> & changed) {
  // The wall-repulsion node list is the only cache of wall nodes HemoCell
  // keeps (IBM kernels, particle deletion and output test isBoundary()).
  if (!fields.hemocell.boundaryRepulsionEnabled) { return; }
  const std::vector<plint> & blocks = clotWalls->getLocalInfo().getBlocks();
  for (size_t i = 0; i < blocks.size(); i++) {
    if (changed[i]) { fields.domain_immersedParticles->getComponent(blocks[i]).rebuildBoundaryParticles(); }
  }
}

void PorousMedium::updateWalls() {
  if (!geometryCaptured) { captureGeometryWalls(); }
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  plint pendingHere = 0, flaggedHere = 0;
  for (plint bid : clotWalls->getLocalInfo().getBlocks()) {
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    plb::ScalarField3D<int> & walls = clotWalls->getComponent(bid);
    HemoCellParticleField & particles = fields.domain_immersedParticles->getComponent(bid);
    plb::SmartBulk3D bulk(clotWalls->getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    // Decided by the owner (bulk nodes only); the envelopes follow below.
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          plb::Cell<T, DESCRIPTOR> & cell = block.get(x, y, z);
          if (walls.get(x, y, z) || cell.getDynamics().isBoundary()) { continue; }
          if (*cell.getExternal(resistanceAt) < alphaWall) { continue; }
          if (protect && particles.particlesAtNode(x, y, z) > 0) {
            pendingHere++;
            continue;
          }
          walls.get(x, y, z) = 1;
          flaggedHere++;
        }
      }
    }
  }
  clotWalls->duplicateOverlaps(plb::modif::staticVariables);
  rebuildCaches(applyClotWalls());

  plb::global::mpi().reduceAndBcast(flaggedHere, MPI_SUM);
  plb::global::mpi().reduceAndBcast(pendingHere, MPI_SUM);
  converted += flaggedHere;
  pending = pendingHere;
}

T PorousMedium::totalSolidVolume(int c) {
  checkIndex(c, numberOfComponents());
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  plb::MultiScalarField3D<T> & field = *components[c].phi;
  double sum = 0;
  for (plint bid : field.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(field.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    const plb::ScalarField3D<T> & phi = field.getComponent(bid);
    const plb::ScalarField3D<int> & walls = clotWalls->getComponent(bid);
    const plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          // Geometry walls are walls that are not clot walls.
          if (block.get(x, y, z).getDynamics().isBoundary() && !walls.get(x, y, z)) { continue; }
          sum += phi.get(x, y, z);
        }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(sum, MPI_SUM);
  return T(sum) * param::dx * param::dx * param::dx;
}

void PorousMedium::setWallUpdateEvery(plint iterations) {
  if (iterations < 1) { fatal("(PorousMedium) The wall update interval must be at least 1, not ", iterations, "."); }
  updateEvery = iterations;
}

void PorousMedium::setPeriodicity(int axis, bool periodic) {
  for (Component & c : components) { c.phi->periodicity().toggle(axis, periodic); }
  clotWalls->periodicity().toggle(axis, periodic);
}

std::string PorousMedium::componentRecord() const {
  if (components.empty()) { return "none"; }
  std::string record;
  for (size_t c = 0; c < components.size(); c++) {
    record += (c ? "," : "") + components[c].name + ":" + components[c].law->name();
  }
  return record;
}

void PorousMedium::checkpoint() {
  const std::string & directory = global.checkpointDirectory;
  mkpath(directory.c_str(), 0777);
  std::vector<std::string> names;
  for (const Component & c : components) { names.push_back("porous_" + c.name); }
  names.push_back("clotWall");
  if (plb::global::mpi().isMainProcessor()) {
    for (const std::string & name : names) {
      renameFileToDotOld(directory + name + ".dat");
      renameFileToDotOld(directory + name + ".plb");
    }
  }
  for (Component & c : components) { plb::parallelIO::save(*c.phi, directory + "porous_" + c.name, true); }
  plb::parallelIO::save(*clotWalls, directory + "clotWall", true);
}

void PorousMedium::restore(plb::XMLreader & checkpointXML) {
  std::string record;
  T checkpointWallResistance = alphaWall;
  try {
    checkpointXML["Checkpoint"]["General"]["PorousMedium"]["Components"].read(record);
    checkpointXML["Checkpoint"]["General"]["PorousMedium"]["WallResistance"].read(checkpointWallResistance);
  } catch (plb::PlbIOException & e) {
    fatal("(PorousMedium) The checkpoint has no porous medium (it was written without <porousMedium>).");
  }
  record = trimmed(record);
  if (record != componentRecord()) {
    fatal("(PorousMedium) The checkpoint has the components \"", record, "\" (name:law), this run \"",
          componentRecord(), "\".");
  }
  if (std::fabs(checkpointWallResistance - alphaWall) > 1e-12 * alphaWall) {
    hlog << "(PorousMedium) WARNING: the checkpoint was written with the wall resistance " << checkpointWallResistance
         << ", this run has " << alphaWall << "; existing clot walls stay." << std::endl;
  }
  if (!geometryCaptured) {
    fatal("(PorousMedium) captureGeometryWalls() must be called before the checkpoint's lattice is loaded.");
  }
  const std::string & directory = global.checkpointDirectory;
  std::vector<std::string> names;
  for (const Component & c : components) { names.push_back("porous_" + c.name); }
  names.push_back("clotWall");
  for (const std::string & name : names) {
    if (!(file_exists(directory + name + ".dat") && file_exists(directory + name + ".plb"))) {
      fatal("(PorousMedium) The checkpoint has no file ", directory, name, ".{dat,plb}.");
    }
  }
  for (Component & c : components) { plb::parallelIO::load(directory + "porous_" + c.name, *c.phi, true); }
  plb::parallelIO::load(directory + "clotWall", *clotWalls, true);
  exchangeEnvelopes();
  rebuildCaches(applyClotWalls());

  // The lattice must have walls exactly at the geometry walls of the case and
  // at the clot walls of the checkpoint (bulk nodes; envelopes follow them).
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  const std::vector<plint> & blocks = clotWalls->getLocalInfo().getBlocks();
  plint mismatches = 0;
  for (size_t i = 0; i < blocks.size(); i++) {
    const plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(blocks[i]);
    const plb::ScalarField3D<int> & walls = clotWalls->getComponent(blocks[i]);
    plb::SmartBulk3D bulk(clotWalls->getMultiBlockManagement(), blocks[i]);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          const bool geometry = geometryWalls[i][(x * block.getNy() + y) * block.getNz() + z];
          if (block.get(x, y, z).getDynamics().isBoundary() != (geometry || walls.get(x, y, z))) { mismatches++; }
        }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(mismatches, MPI_SUM);
  if (mismatches) {
    fatal("(PorousMedium) After the restart ", mismatches,
          " lattice nodes are walls where neither the geometry of the case nor the checkpoint's clot walls have "
          "one, or fluid where they do; restart with the geometry of the original run.");
  }
  refreshResistance();
}

void PorousMedium::logStatus() {
  const T dx3 = param::dx * param::dx * param::dx;
  hlog << "(PorousMedium) Clot walls: " << converted << " nodes converted (" << converted * dx3 << " m^3), "
       << converted - convertedAtLastLog << " since the last output; " << pending
       << " nodes pending (at the wall resistance, holding a cell vertex)." << std::endl;
  convertedAtLastLog = converted;
}

void PorousMedium::logSettings() {
  hlog << "(PorousMedium) Wall resistance alpha_wall = " << alphaWall << ": nodes with a permeability below nu dt / "
       << "alpha_wall = " << nuDt / alphaWall << " m^2 become bounce-back walls at the next wall update"
       << (protect ? " (not while a cell vertex is in them)" : "") << "." << std::endl;
  for (const Component & c : components) {
    // The solid fraction at which this component alone reaches alpha_wall
    // (1/K is non-decreasing in phi): bisection.
    const T target = alphaWall / nuDt;
    if (c.law->inversePermeability(1) < target) {
      hlog << "(PorousMedium)   " << c.name
           << " alone does not reach it (solid fraction 1: alpha = " << nuDt * c.law->inversePermeability(1) << ")."
           << std::endl;
      continue;
    }
    T low = 0, high = 1;
    for (int i = 0; i < 60; i++) {
      const T middle = 0.5 * (low + high);
      (c.law->inversePermeability(middle) < target ? low : high) = middle;
    }
    hlog << "(PorousMedium)   " << c.name << " alone reaches it at solid fraction " << high << "." << std::endl;
  }
}

} // namespace hemo
