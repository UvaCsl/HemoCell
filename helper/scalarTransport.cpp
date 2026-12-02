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
#include "scalarTransport.h"
#include "hemocell.h"
#include "porousMedium.h"
#include "xmlChecks.h"
#include "palabos3D.h"
#include "palabos3D.hh"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>

namespace hemo {

const T ScalarTransport::defaultCflMax = 0.3;

namespace {
const char * const who = "(Scalars)";
const char * const faceNames[6] = {"xNeg", "xPos", "yNeg", "yPos", "zNeg", "zPos"};

// Limiter functions psi(r) of the ratio r of successive gradients (Sweby 1984).
struct Upwind {
  static T psi(T) { return 0; }
};
struct Minmod {
  static T psi(T r) { return std::max(T(0), std::min(T(1), r)); }
};
struct VanLeer {
  static T psi(T r) {
    const T a = std::fabs(r);
    return (r + a) / (1 + a);
  }
};
// Monotonized central (van Leer 1977): the central difference, limited to
// twice the one-sided ones.
struct MonotonizedCentral {
  static T psi(T r) { return std::max(T(0), std::min(std::min(2 * r, T(0.5) * (1 + r)), T(2))); }
};
struct Superbee {
  static T psi(T r) { return std::max(T(0), std::max(std::min(2 * r, T(1)), std::min(r, T(2)))); }
};

bool validName(const std::string & name) {
  if (name.empty()) { return false; }
  for (char ch : name) {
    if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '_')) { return false; }
  }
  return true;
}

FluxLimiter limiterFromName(const std::string & name, const std::string & where) {
  if (name == "upwind") { return FluxLimiter::upwind; }
  if (name == "minmod") { return FluxLimiter::minmod; }
  if (name == "vanLeer") { return FluxLimiter::vanLeer; }
  if (name == "monotonizedCentral") { return FluxLimiter::monotonizedCentral; }
  if (name == "superbee") { return FluxLimiter::superbee; }
  fatal(who, " ", where, ": unknown limiter \"", name, "\" (upwind, minmod, vanLeer, monotonizedCentral, superbee).");
}

/// "type [value]" of a face element of <boundary>.
void parseBoundary(XMLElement & element, ScalarBoundary & type, T & value) {
  const std::string text = xmlChecks::trimmed(element.getOrig()->GetText() ? element.getOrig()->GetText() : "");
  std::istringstream words(text);
  std::string name;
  words >> name;
  value = 0;
  if (name == "dirichlet") {
    type = ScalarBoundary::dirichlet;
    if (!(words >> value)) { fatal(who, " ", element.path(), ": \"dirichlet\" needs a value, e.g. \"dirichlet 0\"."); }
  } else if (name == "zeroGradient") {
    type = ScalarBoundary::zeroGradient;
  } else if (name == "noFlux") {
    type = ScalarBoundary::noFlux;
  } else if (name == "periodic") {
    type = ScalarBoundary::periodic;
  } else {
    fatal(who, " ", element.path(), ": unknown condition \"", text,
          "\" (periodic, dirichlet <value>, zeroGradient, noFlux).");
  }
  std::string rest;
  if (words >> rest) { fatal(who, " ", element.path(), ": unexpected \"", rest, "\" after \"", name, "\"."); }
}

bool contains(const plb::Box3D & box, plint x, plint y, plint z) {
  return x >= box.x0 && x <= box.x1 && y >= box.y0 && y <= box.y1 && z >= box.z0 && z <= box.z1;
}
} // namespace

bool scalarsEnabled(const Config & cfg) {
  try {
    (void)cfg["scalars"];
    return true;
  } catch (const std::invalid_argument &) { return false; }
}

template <typename V>
plb::MultiScalarField3D<V> * ScalarTransport::newField(V initial) {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  const plb::MultiBlockManagement3D & management = lattice.getMultiBlockManagement();
  // A management of its own with the lattice's allocated envelope width (as
  // the porous medium): the lattice's own communicates one layer only.
  plb::MultiScalarField3D<V> * field = new plb::MultiScalarField3D<V>(
      plb::MultiBlockManagement3D(lattice.getSparseBlockStructure(), management.getThreadAttribution().clone(),
                                  management.getEnvelopeWidth(), management.getRefinementLevel()),
      plb::defaultMultiBlockPolicy3D().getBlockCommunicator(), plb::defaultMultiBlockPolicy3D().getCombinedStatistics(),
      plb::defaultMultiBlockPolicy3D().getMultiScalarAccess<V>(), initial);
  for (int axis = 0; axis < 3; axis++) { field->periodicity().toggle(axis, lattice.periodicity().get(axis)); }
  field->initialize();
  return field;
}

ScalarTransport::ScalarTransport(HemoCellFields & fields_, Config & cfg) : fields(fields_), cfl(defaultCflMax) {
  HemoCell & hemocell = fields.hemocell;
  if (!hemocell.domain_lattice) { fatal(who, " Create the lattice before the scalars."); }
  if (hemocell.domain_lattice->getMultiBlockManagement().getEnvelopeWidth() < 2) {
    fatal(who, " The advection stencil needs two envelope layers: set <domain><fluidEnvelope> to 2.");
  }
  if (!(param::dt > 0) || !(param::dx > 0)) {
    fatal(who, " Compute the lattice parameters (param::lbm_*_parameters()) first.");
  }

  XMLElement section = cfg["scalars"];
  xmlChecks::checkChildren(section, {"stepEvery", "limiter", "cflMax", "species"}, who);
  every = xmlChecks::readOptional<plint>(section, "stepEvery", 1, who);
  if (every < 1) { fatal(who, " ", section.path(), "/stepEvery must be at least 1, not ", every, "."); }
  fluxLimiter = limiterFromName(xmlChecks::readOptional<std::string>(section, "limiter", "monotonizedCentral", who),
                                section.path() + "/limiter");
  cfl = xmlChecks::readOptional<T>(section, "cflMax", defaultCflMax, who);
  if (!(cfl > 0 && cfl <= 1)) { fatal(who, " ", section.path(), "/cflMax must be in (0, 1], not ", cfl, "."); }

  scratch.reset(newField<T>(0));
  mask.reset(newField<int>(1)); // 1 stays outside the domain on non-periodic faces
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *hemocell.domain_lattice;
  const plb::MultiBlockManagement3D & management = lattice.getMultiBlockManagement();
  velocityField.reset(new plb::MultiTensorField3D<T, 3>(
      plb::MultiBlockManagement3D(lattice.getSparseBlockStructure(), management.getThreadAttribution().clone(),
                                  management.getEnvelopeWidth(), management.getRefinementLevel()),
      plb::defaultMultiBlockPolicy3D().getBlockCommunicator(), plb::defaultMultiBlockPolicy3D().getCombinedStatistics(),
      plb::defaultMultiBlockPolicy3D().getMultiTensorAccess<T, 3>(), plb::Array<T, 3>(0., 0., 0.)));
  for (int axis = 0; axis < 3; axis++) { velocityField->periodicity().toggle(axis, lattice.periodicity().get(axis)); }
  velocityField->initialize();
  // The fields and the lattice must have the same blocks with the same local coordinates.
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    const plb::ScalarField3D<int> & field = mask->getComponent(bid);
    const plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    if (field.getNx() != block.getNx() || field.getNy() != block.getNy() || field.getNz() != block.getNz() ||
        !(field.getLocation() == block.getLocation())) {
      fatal(who, " The scalar fields do not match the lattice blocks.");
    }
  }

  for (tinyxml2::XMLElement * child = section.getOrig()->FirstChildElement("species"); child;
       child = child->NextSiblingElement("species")) {
    XMLElement element(child);
    xmlChecks::checkChildren(element, {"name", "diffusivity", "clotWallDiffusivityFactor", "initial", "boundary"}, who);
    const std::string name = xmlChecks::readRequired<std::string>(element, "name", who);
    const T diffusivity = xmlChecks::readRequired<T>(element, "diffusivity", who);
    const T factor = xmlChecks::readOptional<T>(element, "clotWallDiffusivityFactor", 1, who);
    const T initial = xmlChecks::readOptional<T>(element, "initial", 0, who);
    const int s = addSpecies(name, diffusivity, initial, factor);
    if (child->FirstChildElement("boundary")) {
      XMLElement boundaries = element["boundary"];
      xmlChecks::checkChildren(boundaries, std::set<std::string>(faceNames, faceNames + 6), who);
      for (int face = 0; face < 6; face++) {
        if (!boundaries.getOrig()->FirstChildElement(faceNames[face])) { continue; }
        XMLElement faceElement = boundaries[faceNames[face]];
        ScalarBoundary type;
        T value;
        parseBoundary(faceElement, type, value);
        setBoundary(s, face, type, value);
      }
    }
  }
  logSettings();
}

ScalarTransport::~ScalarTransport() {}

void ScalarTransport::checkIndex(int s) const {
  if (s < 0 || s >= numberOfSpecies()) {
    fatal(who, " Species index ", s, " out of range (", numberOfSpecies(), " species).");
  }
}

void ScalarTransport::checkDiffusion(const Species & s) const {
  // Explicit central diffusion in 3D is stable for D dt / dx^2 <= 1/6 per step.
  const T d = s.diffusivity * param::dt / (param::dx * param::dx) * std::max(T(1), s.clotWallFactor) * T(every);
  if (d > T(1) / 6) {
    fatal(who, " ", s.name, ": D dt/dx^2 * max(1, clotWallDiffusivityFactor) * stepEvery = ", d,
          " exceeds the stability limit 1/6 of the explicit diffusion (D = ", s.diffusivity, " m^2/s, stepEvery ",
          every, "): lower <stepEvery> or the diffusivity.");
  }
}

int ScalarTransport::addSpecies(const std::string & name, T diffusivity, T initialValue, T clotWallFactor) {
  if (!validName(name)) { fatal(who, " Species name \"", name, "\": use letters, digits and '_'."); }
  for (const std::unique_ptr<Species> & s : all) {
    if (s->name == name) { fatal(who, " There already is a species named ", name, "."); }
  }
  if (!(diffusivity > 0) || !std::isfinite(diffusivity)) {
    fatal(who, " ", name, ": the diffusivity must be positive, not ", diffusivity, ".");
  }
  if (!(clotWallFactor >= 0) || !std::isfinite(clotWallFactor)) {
    fatal(who, " ", name, ": the clot-wall diffusivity factor must be at least 0, not ", clotWallFactor, ".");
  }
  if (!std::isfinite(initialValue)) { fatal(who, " ", name, ": the initial value must be finite."); }
  std::unique_ptr<Species> s(new Species());
  s->name = name;
  s->diffusivity = diffusivity;
  s->clotWallFactor = clotWallFactor;
  for (int face = 0; face < 6; face++) {
    s->face[face] = ScalarBoundary::noFlux;
    s->faceValue[face] = 0;
    s->faceSet[face] = false;
  }
  checkDiffusion(*s);
  s->c.reset(newField<T>(initialValue));
  all.push_back(std::move(s));
  boundariesChecked = false;
  return int(all.size()) - 1;
}

int ScalarTransport::species(const std::string & name) const {
  for (size_t i = 0; i < all.size(); i++) {
    if (all[i]->name == name) { return int(i); }
  }
  fatal(who, " There is no species named ", name, ".");
}

const std::string & ScalarTransport::speciesName(int s) const {
  checkIndex(s);
  return all[s]->name;
}

T ScalarTransport::diffusivity(int s) const {
  checkIndex(s);
  return all[s]->diffusivity;
}

T ScalarTransport::clotWallFactor(int s) const {
  checkIndex(s);
  return all[s]->clotWallFactor;
}

const char * ScalarTransport::faceName(int face) {
  if (face < 0 || face > 5) { fatal(who, " Face ", face, " out of range (0 to 5)."); }
  return faceNames[face];
}

const char * ScalarTransport::limiterName(FluxLimiter limiter) {
  switch (limiter) {
    case FluxLimiter::upwind:
      return "upwind";
    case FluxLimiter::minmod:
      return "minmod";
    case FluxLimiter::vanLeer:
      return "vanLeer";
    case FluxLimiter::monotonizedCentral:
      return "monotonizedCentral";
    case FluxLimiter::superbee:
      return "superbee";
  }
  return "?";
}

void ScalarTransport::setBoundary(int s, int face, ScalarBoundary type, T value) {
  checkIndex(s);
  faceName(face);
  if (!std::isfinite(value)) { fatal(who, " ", all[s]->name, ": the boundary value must be finite."); }
  all[s]->face[face] = type;
  all[s]->faceValue[face] = value;
  all[s]->faceSet[face] = true;
  boundariesChecked = false;
}

ScalarBoundary ScalarTransport::boundary(int s, int face) const {
  checkIndex(s);
  faceName(face);
  return all[s]->face[face];
}

void ScalarTransport::checkBoundaries() {
  const plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  for (std::unique_ptr<Species> & s : all) {
    for (int face = 0; face < 6; face++) {
      const bool periodic = lattice.periodicity().get(face / 2);
      if (!s->faceSet[face]) {
        s->face[face] = periodic ? ScalarBoundary::periodic : ScalarBoundary::noFlux;
      } else if ((s->face[face] == ScalarBoundary::periodic) != periodic) {
        fatal(who, " ", s->name, ", face ", faceNames[face],
              ": the condition must be periodic exactly where the lattice is periodic (axis ", face / 2, " is ",
              periodic ? "" : "not ", "periodic).");
      }
    }
  }
  boundariesChecked = true;
}

void ScalarTransport::addWallFlux(int s, const plb::Box3D & region, T flux, bool bindingSitesOnly) {
  checkIndex(s);
  if (!std::isfinite(flux)) { fatal(who, " ", all[s]->name, ": the wall flux must be finite."); }
  if (bindingSitesOnly && !fields.porousMedium) {
    fatal(who, " ", all[s]->name, ": a flux from binding sites needs a porous medium (its binding sites).");
  }
  all[s]->wallFluxes.push_back(Region{region, flux, bindingSitesOnly});
}

void ScalarTransport::addSource(int s, const plb::Box3D & region, T rate) {
  checkIndex(s);
  if (!std::isfinite(rate)) { fatal(who, " ", all[s]->name, ": the source rate must be finite."); }
  all[s]->sources.push_back(Region{region, rate, false});
}

void ScalarTransport::addFixedRegion(int s, const plb::Box3D & region, T value) {
  checkIndex(s);
  if (!std::isfinite(value)) { fatal(who, " ", all[s]->name, ": the fixed value must be finite."); }
  all[s]->fixed.push_back(Region{region, value, false});
}

plb::MultiScalarField3D<T> & ScalarTransport::concentration(int s) {
  checkIndex(s);
  return *all[s]->c;
}

void ScalarTransport::exchangeEnvelopes(int s) {
  checkIndex(s);
  all[s]->c->duplicateOverlaps(plb::modif::staticVariables);
}

void ScalarTransport::setConcentration(int s, const plb::Box3D & domain, T value) {
  checkIndex(s);
  plb::MultiScalarField3D<T> & c = *all[s]->c;
  for (plint bid : c.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(c.getMultiBlockManagement(), bid);
    plb::Box3D inside;
    if (!plb::intersect(bulk.getBulk(), domain, inside)) { continue; }
    const plb::Box3D local = bulk.toLocal(inside);
    plb::ScalarField3D<T> & block = c.getComponent(bid);
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) { block.get(x, y, z) = value; }
      }
    }
  }
  exchangeEnvelopes(s);
}

void ScalarTransport::setConcentration(int s, const std::function<T(plint, plint, plint)> & value) {
  checkIndex(s);
  plb::MultiScalarField3D<T> & c = *all[s]->c;
  for (plint bid : c.getLocalInfo().getBlocks()) {
    plb::SmartBulk3D bulk(c.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    plb::ScalarField3D<T> & block = c.getComponent(bid);
    const plb::Dot3D at = block.getLocation();
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) { block.get(x, y, z) = value(x + at.x, y + at.y, z + at.z); }
      }
    }
  }
  exchangeEnvelopes(s);
}

void ScalarTransport::setStepEvery(plint iterations) {
  if (iterations < 1) { fatal(who, " The scalar step interval must be at least 1, not ", iterations, "."); }
  every = iterations;
  for (const std::unique_ptr<Species> & s : all) { checkDiffusion(*s); }
}

void ScalarTransport::refreshMask() {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  PorousMedium * porous = fields.porousMedium;
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    const plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    plb::ScalarField3D<int> & m = mask->getComponent(bid);
    const plb::ScalarField3D<int> * clot = porous ? &porous->clotWall().getComponent(bid) : nullptr;
    plb::SmartBulk3D bulk(mask->getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          int value = 0;
          if (block.get(x, y, z).getDynamics().isBoundary()) { value = clot && clot->get(x, y, z) ? 2 : 1; }
          m.get(x, y, z) = value;
        }
      }
    }
  }
  // Envelope nodes outside the domain on non-periodic faces keep their 1.
  mask->duplicateOverlaps(plb::modif::staticVariables);
  maskBuilt = true;
}

void ScalarTransport::fillVelocity() {
  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  double largest = 0;
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    plb::TensorField3D<T, 3> & u = velocityField->getComponent(bid);
    const plb::ScalarField3D<int> & m = mask->getComponent(bid);
    plb::SmartBulk3D bulk(mask->getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    plb::Array<T, 3> velocity;
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          plb::Array<T, 3> & target = u.get(x, y, z);
          if (m.get(x, y, z) != 0) {
            target.resetToZero();
            continue;
          }
          block.get(x, y, z).computeVelocity(velocity);
          target = velocity;
          largest = std::max(largest, double(std::fabs(velocity[0]) + std::fabs(velocity[1]) + std::fabs(velocity[2])));
        }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(largest, MPI_MAX);
  if (largest * double(every) > double(cfl)) {
    fatal(who, " CFL bound exceeded at iteration ", fields.hemocell.iter,
          ": (|u_x| + |u_y| + |u_z|)_max * stepEvery = ", largest * double(every), " > cflMax = ", cfl,
          " (largest |u_x| + |u_y| + |u_z| = ", largest, " lattice units): lower <stepEvery> or the flow velocity.");
  }
  velocityField->duplicateOverlaps(plb::modif::staticVariables);
}

template <class Limiter>
void ScalarTransport::update(Species & s) {
  const T ns = T(every);
  // Diffusion number per scalar step in fluid nodes; node weights 1 (fluid),
  // clotWallFactor (clot wall), 0 (geometry wall); faces take their harmonic mean.
  const T d = s.diffusivity * param::dt / (param::dx * param::dx) * ns;
  const T clot = s.clotWallFactor;
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    const plb::ScalarField3D<T> & c = s.c->getComponent(bid);
    plb::ScalarField3D<T> & out = scratch->getComponent(bid);
    const plb::TensorField3D<T, 3> & u = velocityField->getComponent(bid);
    const plb::ScalarField3D<int> & m = mask->getComponent(bid);
    plb::SmartBulk3D bulk(mask->getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());

    // Advective and diffusive change of node n through the face between the
    // lower node L and the upper node R = L + e_axis, computed the same way
    // from both sides (and on both blocks at a block boundary).
    auto face = [&](plint xL, plint yL, plint zL, int axis, bool nIsLower, T cn) -> T {
      const plint ox = axis == 0, oy = axis == 1, oz = axis == 2;
      const plint xR = xL + ox, yR = yL + oy, zR = zL + oz;
      const int mL = m.get(xL, yL, zL), mR = m.get(xR, yR, zR);
      if (mL == 1 || mR == 1) { return 0; } // walls and outside the domain: no flux
      const T cL = c.get(xL, yL, zL), cR = c.get(xR, yR, zR);
      const T wL = mL == 0 ? T(1) : clot, wR = mR == 0 ? T(1) : clot;
      const T w = wL == wR ? wL : (wL + wR > 0 ? 2 * wL * wR / (wL + wR) : T(0));
      T change = d * w * ((nIsLower ? cR : cL) - cn);
      if (mL != 0 || mR != 0) { return change; } // clot walls: diffusion only
      const T uf = T(0.5) * (u.get(xL, yL, zL)[axis] + u.get(xR, yR, zR)[axis]);
      if (uf == 0) { return change; }
      T cf;
      if (uf > 0) {
        const T jump = cR - cL;
        T psi = 0;
        if (jump != 0 && m.get(xL - ox, yL - oy, zL - oz) != 1) {
          psi = Limiter::psi((cL - c.get(xL - ox, yL - oy, zL - oz)) / jump);
        }
        cf = cL + T(0.5) * psi * (1 - uf * ns) * jump;
      } else {
        const T jump = cL - cR;
        T psi = 0;
        if (jump != 0 && m.get(xR + ox, yR + oy, zR + oz) != 1) {
          psi = Limiter::psi((cR - c.get(xR + ox, yR + oy, zR + oz)) / jump);
        }
        cf = cR + T(0.5) * psi * (1 + uf * ns) * jump;
      }
      // Outward velocity of n: +uf through its upper face, -uf through its lower one.
      const T outward = nIsLower ? uf : -uf;
      change -= ns * outward * (cf - cn);
      return change;
    };

    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          const T cn = c.get(x, y, z);
          if (m.get(x, y, z) == 1) {
            out.get(x, y, z) = cn;
            continue;
          }
          T change = face(x - 1, y, z, 0, false, cn) + face(x, y, z, 0, true, cn);
          change += face(x, y - 1, z, 1, false, cn) + face(x, y, z, 1, true, cn);
          change += face(x, y, z - 1, 2, false, cn) + face(x, y, z, 2, true, cn);
          out.get(x, y, z) = cn + change;
        }
      }
    }
    // Back into the field (bulk only; the envelope follows by exchange).
    plb::ScalarField3D<T> & target = s.c->getComponent(bid);
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) { target.get(x, y, z) = out.get(x, y, z); }
      }
    }
  }
}

void ScalarTransport::applySources(Species & s) {
  const T dts = T(every) * param::dt;
  const plb::Box3D domain = fields.hemocell.domain_lattice->getBoundingBox();
  PorousMedium * porous = fields.porousMedium;
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    plb::ScalarField3D<T> & c = s.c->getComponent(bid);
    const plb::ScalarField3D<int> & m = mask->getComponent(bid);
    plb::SmartBulk3D bulk(mask->getMultiBlockManagement(), bid);
    const plb::Box3D owned = bulk.toLocal(bulk.getBulk());
    const plb::ScalarField3D<int> * sites = nullptr;

    // Wall fluxes: through the faces between wall nodes of the region and
    // nodes of this block's bulk; each bulk node is written by its owner only.
    for (const Region & r : s.wallFluxes) {
      plb::Box3D near, inside;
      if (!plb::intersect(bulk.getBulk().enlarge(1), r.box, near) || !plb::intersect(near, domain, inside)) {
        continue;
      }
      if (r.bindingSitesOnly) { sites = &porous->bindingNodes().getComponent(bid); }
      const plb::Box3D local = bulk.toLocal(inside);
      const T increment = r.value * dts / param::dx;
      for (plint x = local.x0; x <= local.x1; x++) {
        for (plint y = local.y0; y <= local.y1; y++) {
          for (plint z = local.z0; z <= local.z1; z++) {
            if (m.get(x, y, z) != 1 || (r.bindingSitesOnly && !sites->get(x, y, z))) { continue; }
            const plint neighbours[6][3] = {{x - 1, y, z}, {x + 1, y, z}, {x, y - 1, z},
                                            {x, y + 1, z}, {x, y, z - 1}, {x, y, z + 1}};
            for (const plint * n : neighbours) {
              if (contains(owned, n[0], n[1], n[2]) && m.get(n[0], n[1], n[2]) != 1) {
                c.get(n[0], n[1], n[2]) += increment;
              }
            }
          }
        }
      }
    }
    for (const Region & r : s.sources) {
      plb::Box3D inside;
      if (!plb::intersect(bulk.getBulk(), r.box, inside)) { continue; }
      const plb::Box3D local = bulk.toLocal(inside);
      const T increment = r.value * dts;
      for (plint x = local.x0; x <= local.x1; x++) {
        for (plint y = local.y0; y <= local.y1; y++) {
          for (plint z = local.z0; z <= local.z1; z++) {
            if (m.get(x, y, z) != 1) { c.get(x, y, z) += increment; }
          }
        }
      }
    }
  }
}

void ScalarTransport::applyHeldValues(Species & s) {
  const plb::Box3D domain = fields.hemocell.domain_lattice->getBoundingBox();
  // Fixed regions, then the Dirichlet faces of the domain (no allocation per block).
  std::vector<std::pair<plb::Box3D, T>> held;
  for (const Region & r : s.fixed) { held.push_back(std::make_pair(r.box, r.value)); }
  for (int face = 0; face < 6; face++) {
    if (s.face[face] != ScalarBoundary::dirichlet) { continue; }
    plb::Box3D layer = domain;
    const int axis = face / 2;
    plint & low = axis == 0 ? layer.x0 : axis == 1 ? layer.y0 : layer.z0;
    plint & high = axis == 0 ? layer.x1 : axis == 1 ? layer.y1 : layer.z1;
    if (face % 2 == 0) {
      high = low;
    } else {
      low = high;
    }
    held.push_back(std::make_pair(layer, s.faceValue[face]));
  }
  if (held.empty()) { return; }
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    plb::ScalarField3D<T> & c = s.c->getComponent(bid);
    const plb::ScalarField3D<int> & m = mask->getComponent(bid);
    plb::SmartBulk3D bulk(mask->getMultiBlockManagement(), bid);
    for (const std::pair<plb::Box3D, T> & h : held) {
      plb::Box3D inside;
      if (!plb::intersect(bulk.getBulk(), h.first, inside)) { continue; }
      const plb::Box3D local = bulk.toLocal(inside);
      for (plint x = local.x0; x <= local.x1; x++) {
        for (plint y = local.y0; y <= local.y1; y++) {
          for (plint z = local.z0; z <= local.z1; z++) {
            if (m.get(x, y, z) != 1) { c.get(x, y, z) = h.second; }
          }
        }
      }
    }
  }
}

void ScalarTransport::prepare() {
  if (!boundariesChecked) { checkBoundaries(); }
  if (!maskBuilt) {
    refreshMask();
    for (std::unique_ptr<Species> & s : all) {
      applyHeldValues(*s); // from the start
      s->c->duplicateOverlaps(plb::modif::staticVariables);
    }
  }
}

void ScalarTransport::concentrationChanged(int s) {
  checkIndex(s);
  prepare();
  applyHeldValues(*all[s]);
  all[s]->c->duplicateOverlaps(plb::modif::staticVariables);
}

void ScalarTransport::step() {
  prepare();
  fillVelocity();
  for (std::unique_ptr<Species> & s : all) {
    switch (fluxLimiter) {
      case FluxLimiter::upwind:
        update<Upwind>(*s);
        break;
      case FluxLimiter::minmod:
        update<Minmod>(*s);
        break;
      case FluxLimiter::vanLeer:
        update<VanLeer>(*s);
        break;
      case FluxLimiter::monotonizedCentral:
        update<MonotonizedCentral>(*s);
        break;
      case FluxLimiter::superbee:
        update<Superbee>(*s);
        break;
    }
    applySources(*s);
    applyHeldValues(*s);
    s->c->duplicateOverlaps(plb::modif::staticVariables);
  }
}

T ScalarTransport::totalAmount(int s) {
  checkIndex(s);
  if (!maskBuilt) { refreshMask(); }
  double sum = 0;
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    const plb::ScalarField3D<T> & c = all[s]->c->getComponent(bid);
    const plb::ScalarField3D<int> & m = mask->getComponent(bid);
    plb::SmartBulk3D bulk(mask->getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          if (m.get(x, y, z) != 1) { sum += c.get(x, y, z); }
        }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(sum, MPI_SUM);
  return T(sum) * param::dx * param::dx * param::dx;
}

void ScalarTransport::range(int s, T & minimum, T & maximum) {
  checkIndex(s);
  if (!maskBuilt) { refreshMask(); }
  double low = std::numeric_limits<double>::infinity(), high = -std::numeric_limits<double>::infinity();
  for (plint bid : mask->getLocalInfo().getBlocks()) {
    const plb::ScalarField3D<T> & c = all[s]->c->getComponent(bid);
    const plb::ScalarField3D<int> & m = mask->getComponent(bid);
    plb::SmartBulk3D bulk(mask->getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          if (m.get(x, y, z) == 1) { continue; }
          low = std::min(low, double(c.get(x, y, z)));
          high = std::max(high, double(c.get(x, y, z)));
        }
      }
    }
  }
  plb::global::mpi().reduceAndBcast(low, MPI_MIN);
  plb::global::mpi().reduceAndBcast(high, MPI_MAX);
  minimum = T(low);
  maximum = T(high);
}

void ScalarTransport::logStatus() {
  for (int s = 0; s < numberOfSpecies(); s++) {
    T low, high;
    range(s, low, high);
    const T amount = totalAmount(s);
    hlog << "(Scalars) " << all[s]->name << ": total " << amount << " (concentration unit times m^3), range " << low
         << " to " << high << "." << std::endl;
  }
}

void ScalarTransport::logSettings() {
  hlog << "(Scalars) Every " << every << " fluid steps (dts = " << every * param::dt << " s), limiter "
       << limiterName(fluxLimiter) << ", cflMax " << cfl << ": (|u_x| + |u_y| + |u_z|)_max must stay below "
       << cfl / T(every) << " lattice units (" << cfl / T(every) * param::dx / param::dt << " m/s)." << std::endl;
  for (const std::unique_ptr<Species> & s : all) {
    const T d = s->diffusivity * param::dt / (param::dx * param::dx);
    hlog << "(Scalars) Species " << s->name << ": D = " << s->diffusivity << " m^2/s, D dt/dx^2 = " << d
         << " per fluid step, clot-wall factor " << s->clotWallFactor;
    if (param::u_lbm_max > 0) { hlog << ", grid Peclet number u dx/D = " << param::u_lbm_max / d << " at u_lbm_max"; }
    hlog << "." << std::endl;
  }
}

void ScalarTransport::setPeriodicity(int axis, bool periodic) {
  for (std::unique_ptr<Species> & s : all) { s->c->periodicity().toggle(axis, periodic); }
  scratch->periodicity().toggle(axis, periodic);
  mask->periodicity().toggle(axis, periodic);
  velocityField->periodicity().toggle(axis, periodic);
  boundariesChecked = false;
  maskBuilt = false;
}

std::string ScalarTransport::speciesRecord() const {
  if (all.empty()) { return "none"; }
  std::ostringstream record;
  record.precision(17);
  for (size_t i = 0; i < all.size(); i++) { record << (i ? "," : "") << all[i]->name << ":" << all[i]->diffusivity; }
  return record.str();
}

void ScalarTransport::checkpoint() {
  const std::string & directory = global.checkpointDirectory;
  mkpath(directory.c_str(), 0777);
  if (plb::global::mpi().isMainProcessor()) {
    for (const std::unique_ptr<Species> & s : all) {
      renameFileToDotOld(directory + "scalar_" + s->name + ".dat");
      renameFileToDotOld(directory + "scalar_" + s->name + ".plb");
    }
  }
  for (const std::unique_ptr<Species> & s : all) {
    plb::parallelIO::save(*s->c, directory + "scalar_" + s->name, true);
  }
}

void ScalarTransport::restore(plb::XMLreader & checkpointXML) {
  std::string record;
  try {
    checkpointXML["Checkpoint"]["General"]["Scalars"]["Species"].read(record);
  } catch (plb::PlbIOException & e) {
    fatal(who, " The checkpoint has no scalars (it was written without <scalars>).");
  }
  record = xmlChecks::trimmed(record);
  // The names must agree; another diffusivity is allowed (with a warning).
  std::vector<std::string> names;
  std::istringstream entries(record);
  std::string entry;
  while (std::getline(entries, entry, ',')) {
    if (entry == "none") { continue; }
    names.push_back(entry.substr(0, entry.rfind(':')));
  }
  bool same = names.size() == all.size();
  for (size_t i = 0; same && i < names.size(); i++) { same = names[i] == all[i]->name; }
  if (!same) {
    fatal(who, " The checkpoint has the species \"", record, "\" (name:diffusivity), this run \"", speciesRecord(),
          "\".");
  }
  if (record != speciesRecord()) {
    hlog << "(Scalars) WARNING: the checkpoint's species \"" << record
         << "\" have other diffusivities than this run's \"" << speciesRecord() << "\"." << std::endl;
  }
  const std::string & directory = global.checkpointDirectory;
  for (std::unique_ptr<Species> & s : all) {
    const std::string name = directory + "scalar_" + s->name;
    if (!(file_exists(name + ".dat") && file_exists(name + ".plb"))) {
      fatal(who, " The checkpoint has no file ", name, ".{dat,plb}.");
    }
    plb::parallelIO::load(name, *s->c, true);
    s->c->duplicateOverlaps(plb::modif::staticVariables);
  }
  maskBuilt = false; // the walls of the restored lattice
}

} // namespace hemo
