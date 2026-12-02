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
#include "reactionRules.h"
#include "hemocell.h"
#include "porousMedium.h"
#include "scalarTransport.h"
#include "shearRate.h"
#include "xmlChecks.h"
#include "palabos3D.h"
#include "palabos3D.hh"

#include <cmath>
#include <functional>
#include <limits>
#include <set>
#include <sstream>

namespace hemo {

const T ReactionSystem::defaultMaximumSolidFraction = 1;

namespace {
const char * const who = "(Reactions)";
const T infinity = std::numeric_limits<T>::infinity();

void requirePositive(T value, const std::string & what) {
  if (!(value > 0) || !std::isfinite(value)) { fatal(who, " ", what, " must be positive, not ", value, "."); }
}

void requireNonNegative(T value, const std::string & what) {
  if (!(value >= 0) || !std::isfinite(value)) { fatal(who, " ", what, " must be at least 0, not ", value, "."); }
}

std::string text(T value) {
  std::ostringstream stream;
  stream << value;
  return stream.str();
}
} // namespace

// ---------------------------------------------------------------- rules

std::string ReactionRule::description(const ReactionSystem &) const {
  return name();
}

ReactionGate::ReactionGate() : kind(one), gated(-1), threshold(0), exponent(1), halfPower(0) {}

ReactionGate ReactionGate::stepAt(int species, T threshold) {
  if (species < 0) { fatal(who, " A step gate needs a species."); }
  requireNonNegative(threshold, "The threshold of a step gate");
  ReactionGate gate;
  gate.kind = step;
  gate.gated = species;
  gate.threshold = threshold;
  return gate;
}

ReactionGate ReactionGate::hillOf(int species, T half, T exponent) {
  if (species < 0) { fatal(who, " A Hill gate needs a species."); }
  requirePositive(half, "The half-saturation concentration of a Hill gate");
  requirePositive(exponent, "The exponent of a Hill gate");
  ReactionGate gate;
  gate.kind = hill;
  gate.gated = species;
  gate.threshold = half;
  gate.exponent = exponent;
  gate.halfPower = std::pow(half, exponent);
  return gate;
}

T ReactionGate::operator()(const T * c) const {
  switch (kind) {
    case one:
      return 1;
    case step:
      return c[gated] >= threshold ? 1 : 0;
    case hill: {
      const T value = c[gated];
      if (!(value > 0)) { return 0; }
      if (exponent == 1) { return value / (value + threshold); }
      const T power = std::pow(value, exponent);
      return power / (power + halfPower);
    }
  }
  return 0;
}

std::string ReactionGate::description(const ReactionSystem & system) const {
  switch (kind) {
    case one:
      return "1";
    case step:
      return "step(" + system.speciesName(gated) + " >= " + text(threshold) + ")";
    case hill:
      return "hill(" + system.speciesName(gated) + ", c_half " + text(threshold) + ", n " + text(exponent) + ")";
  }
  return "?";
}

ShearWindow::ShearWindow() : lowest(0), highest(infinity) {}

ShearWindow::ShearWindow(T minimum, T maximum) : lowest(minimum), highest(maximum) {
  if (!(minimum >= 0)) { fatal(who, " The lower end of a shear-rate window must be at least 0, not ", minimum, "."); }
  if (!(maximum >= minimum)) {
    fatal(who, " The upper end of a shear-rate window (", maximum, ") is below its lower end (", minimum, ").");
  }
}

std::string ShearWindow::description() const {
  if (!restricts()) { return ""; }
  return " * [shear rate in " + text(lowest) + " to " + text(highest) + " 1/s]";
}

DepositionRule::DepositionRule(int component_, T rate_, T phiMax_, const ReactionGate & gate_,
                               const ShearWindow & window_, int consumedSpecies, T consumption_)
    : component(component_), rate(rate_), phiMax(phiMax_), gate(gate_), window(window_), consumed(consumedSpecies),
      consumption(consumption_) {
  if (component < 0) { fatal(who, " deposition: no component."); }
  requirePositive(rate, "deposition: the rate");
  if (!(phiMax > 0 && phiMax <= 1)) { fatal(who, " deposition: phiMax must be in (0, 1], not ", phiMax, "."); }
  requireNonNegative(consumption, "deposition: the consumption");
  if (consumption > 0 && consumed < 0) { fatal(who, " deposition: a consumption needs the consumed species."); }
}

void DepositionRule::evaluate(const ReactionState & in, ReactionRates & out) const {
  if (!window.open(in.shearRate)) { return; }
  const T g = gate(in.c);
  if (g == 0) { return; }
  const T room = phiMax - in.phi[component];
  if (!(room > 0)) { return; }
  const T formed = rate * g * room;
  out.dphidt[component] += formed;
  if (consumption > 0) { out.dcdt[consumed] -= consumption * formed; }
}

std::string DepositionRule::description(const ReactionSystem & system) const {
  std::string d = "deposition of " + system.componentName(component) + ": dphi/dt = " + text(rate) + " 1/s";
  if (gate.type() != ReactionGate::one) { d += " * " + gate.description(system); }
  d += window.description() + " * (" + text(phiMax) + " - phi)";
  if (consumption > 0) {
    d += ", consuming " + text(consumption) + " " + system.speciesName(consumed) + " per unit of solid fraction";
  }
  return d;
}

ReleaseRule::ReleaseRule(int species_, int component_, T rate_, const ShearWindow & window_)
    : species(species_), component(component_), rate(rate_), window(window_) {
  if (species < 0 || component < 0) { fatal(who, " release: needs a species and a component."); }
  requirePositive(rate, "release: the rate");
}

void ReleaseRule::evaluate(const ReactionState & in, ReactionRates & out) const {
  const T phi = in.phi[component];
  if (phi > 0 && window.open(in.shearRate)) { out.dcdt[species] += rate * phi; }
}

std::string ReleaseRule::description(const ReactionSystem & system) const {
  return "release of " + system.speciesName(species) + " by " + system.componentName(component) +
         ": dc/dt = " + text(rate) + " unit/(m^3 s) * phi" + window.description();
}

DecayRule::DecayRule(int species_, T rate_) : species(species_), rate(rate_) {
  if (species < 0) { fatal(who, " decay: no species."); }
  requirePositive(rate, "decay: the rate");
}

void DecayRule::evaluate(const ReactionState & in, ReactionRates & out) const {
  out.dcdt[species] -= rate * in.c[species];
}

std::string DecayRule::description(const ReactionSystem & system) const {
  return "decay of " + system.speciesName(species) + ": dc/dt = -" + text(rate) + " 1/s * c";
}

ConversionRule::ConversionRule(int from_, int to_, T rate_, T yield_, const ReactionGate & gate_)
    : from(from_), to(to_), rate(rate_), yield(yield_), gate(gate_) {
  if (from < 0 || to < 0) { fatal(who, " conversion: needs the species it converts and the one it forms."); }
  if (from == to) { fatal(who, " conversion: a species cannot be converted into itself."); }
  requirePositive(rate, "conversion: the rate");
  requireNonNegative(yield, "conversion: the yield");
}

void ConversionRule::evaluate(const ReactionState & in, ReactionRates & out) const {
  const T g = gate(in.c);
  if (g == 0) { return; }
  const T converted = rate * g * in.c[from];
  out.dcdt[from] -= converted;
  out.dcdt[to] += yield * converted;
}

std::string ConversionRule::description(const ReactionSystem & system) const {
  std::string d =
      "conversion of " + system.speciesName(from) + " into " + system.speciesName(to) + ": rate " + text(rate) + " 1/s";
  if (gate.type() != ReactionGate::one) { d += " * " + gate.description(system); }
  return d + ", yield " + text(yield);
}

int ConversionRule::largestSpecies() const {
  return std::max(std::max(from, to), gate.species());
}

// ---------------------------------------------------------------- XML

namespace {

int indexOf(const std::string & name, int count, const std::function<const std::string &(int)> & nameOf) {
  for (int i = 0; i < count; i++) {
    if (nameOf(i) == name) { return i; }
  }
  return -1;
}

class RuleReader {
public:
  RuleReader(XMLElement & element_, const ScalarTransport * scalars_, const PorousMedium * porous_)
      : element(element_), where(element_.path()), scalars(scalars_), porous(porous_) {}

  template <typename V>
  V required(const char * name) {
    return xmlChecks::readRequired<V>(element, name, who);
  }
  template <typename V>
  V optional(const char * name, V fallback) {
    return xmlChecks::readOptional<V>(element, name, fallback, who);
  }
  bool has(const char * name) const { return element.getOrig()->FirstChildElement(name) != nullptr; }
  std::string path(const char * name) const { return where + "/" + name; }

  int species(const char * tag) {
    if (!scalars) { fatal(who, " ", path(tag), ": rules on species need a <scalars> section."); }
    const std::string name = required<std::string>(tag);
    const int s = indexOf(name, scalars->numberOfSpecies(),
                          [this](int i) -> const std::string & { return scalars->speciesName(i); });
    if (s < 0) {
      fatal(who, " ", path(tag), ": there is no species \"", name,
            "\" in <scalars> (a rule in the XML can only name species of the configuration; add rules on species "
            "added in C++ with ReactionSystem::addRule()).");
    }
    return s;
  }

  int component(const char * tag) {
    if (!porous) { fatal(who, " ", path(tag), ": rules on solid components need a <porousMedium> section."); }
    const std::string name = required<std::string>(tag);
    const int m = indexOf(name, porous->numberOfComponents(),
                          [this](int i) -> const std::string & { return porous->componentName(i); });
    if (m < 0) {
      fatal(who, " ", path(tag), ": there is no component \"", name,
            "\" in <porousMedium> (a rule in the XML can only name components of the configuration; add rules on "
            "components added in C++ with ReactionSystem::addRule()).");
    }
    return m;
  }

  T positive(const char * tag) {
    const T value = required<T>(tag);
    requirePositive(value, path(tag));
    return value;
  }

  T nonNegative(const char * tag, T fallback) {
    const T value = optional<T>(tag, fallback);
    requireNonNegative(value, path(tag));
    return value;
  }

  /// `<gate>` (one, step, hill) with its species `<species>` and parameters; adds the elements it reads to @p allowed.
  ReactionGate gate(std::set<std::string> & allowed) {
    allowed.insert("gate");
    const std::string type = optional<std::string>("gate", "one");
    if (type == "one") { return ReactionGate(); }
    allowed.insert("species");
    if (type == "step") {
      allowed.insert("threshold");
      const int s = species("species");
      const T threshold = required<T>("threshold");
      requireNonNegative(threshold, path("threshold"));
      return ReactionGate::stepAt(s, threshold);
    }
    if (type == "hill") {
      allowed.insert({"halfSaturation", "hillExponent"});
      const int s = species("species");
      const T half = positive("halfSaturation");
      const T exponent = optional<T>("hillExponent", 1);
      requirePositive(exponent, path("hillExponent"));
      return ReactionGate::hillOf(s, half, exponent);
    }
    fatal(who, " ", path("gate"), ": unknown gate \"", type, "\" (one, step, hill).");
  }

  /// `<shearMin>`, `<shearMax>` [1/s].
  ShearWindow window(std::set<std::string> & allowed) {
    allowed.insert({"shearMin", "shearMax"});
    const T minimum = nonNegative("shearMin", 0);
    const T maximum = optional<T>("shearMax", infinity);
    if (!(maximum >= minimum)) {
      fatal(who, " ", path("shearMax"), " (", maximum, ") must be at least ", path("shearMin"), " (", minimum, ").");
    }
    return ShearWindow(minimum, maximum);
  }

  void checkChildren(const std::set<std::string> & allowed) { xmlChecks::checkChildren(element, allowed, who); }

private:
  XMLElement & element;
  const std::string where;
  const ScalarTransport * scalars;
  const PorousMedium * porous;
};

} // namespace

std::unique_ptr<ReactionRule> reactionRuleFromXML(XMLElement & element, const ScalarTransport * scalars,
                                                  const PorousMedium * porous) {
  RuleReader read(element, scalars, porous);
  const std::string type = read.required<std::string>("type");
  std::set<std::string> allowed = {"type", "rate"};
  std::unique_ptr<ReactionRule> rule;
  if (type == "deposition") {
    allowed.insert({"component", "phiMax", "consumption"});
    const int m = read.component("component");
    const T rate = read.positive("rate");
    const T phiMax = read.optional<T>("phiMax", 1);
    if (!(phiMax > 0 && phiMax <= 1)) { fatal(who, " ", read.path("phiMax"), " must be in (0, 1], not ", phiMax, "."); }
    const ReactionGate gate = read.gate(allowed);
    const ShearWindow window = read.window(allowed);
    const T consumption = read.nonNegative("consumption", 0);
    int consumed = -1;
    if (consumption > 0) {
      // The species of the gate, or with gate "one" the one named by <species>.
      allowed.insert("species");
      consumed = read.species("species");
    }
    rule.reset(new DepositionRule(m, rate, phiMax, gate, window, consumed, consumption));
  } else if (type == "release") {
    allowed.insert({"species", "component"});
    const int s = read.species("species");
    const int m = read.component("component");
    const T rate = read.positive("rate");
    rule.reset(new ReleaseRule(s, m, rate, read.window(allowed)));
  } else if (type == "decay") {
    allowed.insert("species");
    const int s = read.species("species");
    rule.reset(new DecayRule(s, read.positive("rate")));
  } else if (type == "conversion") {
    allowed.insert({"from", "to", "yield"});
    const int from = read.species("from");
    const int to = read.species("to");
    if (from == to) { fatal(who, " ", read.path("to"), ": a species cannot be converted into itself."); }
    const T rate = read.positive("rate");
    const T yield = read.nonNegative("yield", 1);
    rule.reset(new ConversionRule(from, to, rate, yield, read.gate(allowed)));
  } else {
    fatal(who, " ", read.path("type"), ": unknown rule \"", type, "\" (deposition, release, decay, conversion).");
  }
  read.checkChildren(allowed);
  return rule;
}

bool reactionsEnabled(const Config & cfg) {
  try {
    (void)cfg["reactions"];
    return true;
  } catch (const std::invalid_argument &) { return false; }
}

// ---------------------------------------------------------------- ReactionSystem

ReactionSystem::ReactionSystem(HemoCellFields & fields_, Config & cfg)
    : fields(fields_), phiMax(defaultMaximumSolidFraction) {
  if (!fields.hemocell.domain_lattice) { fatal(who, " Create the lattice before the reactions."); }
  if (!fields.scalars && !fields.porousMedium) {
    fatal(who, " <reactions> needs a <scalars> or a <porousMedium> section: the rules change concentrations of "
               "species and solid fractions of components.");
  }
  if (!(param::dt > 0)) { fatal(who, " Compute the lattice parameters (param::lbm_*_parameters()) first."); }
  XMLElement section = cfg["reactions"];
  xmlChecks::checkChildren(section, {"stepEvery", "maximumSolidFraction", "rule"}, who);
  if (section.getOrig()->FirstChildElement("stepEvery")) {
    every = xmlChecks::readRequired<plint>(section, "stepEvery", who);
    if (every < 1) { fatal(who, " ", section.path(), "/stepEvery must be at least 1, not ", every, "."); }
  }
  phiMax = xmlChecks::readOptional<T>(section, "maximumSolidFraction", defaultMaximumSolidFraction, who);
  if (!(phiMax > 0 && phiMax <= 1)) {
    fatal(who, " ", section.path(), "/maximumSolidFraction must be in (0, 1], not ", phiMax, ".");
  }
  hlog << who << " Explicit Euler steps "
       << (every > 1    ? "every " + std::to_string(every) + " fluid steps"
           : every == 1 ? std::string("at every fluid step")
                        : std::string("at the scalars' interval (every fluid step without scalars)"))
       << ", the solid fractions of a node summing to at most " << phiMax << "." << std::endl;
  for (tinyxml2::XMLElement * child = section.getOrig()->FirstChildElement("rule"); child;
       child = child->NextSiblingElement("rule")) {
    XMLElement element(child);
    addRule(reactionRuleFromXML(element, fields.scalars, fields.porousMedium).release());
  }
}

ReactionSystem::~ReactionSystem() {}

int ReactionSystem::numberOfSpecies() const {
  return fields.scalars ? fields.scalars->numberOfSpecies() : 0;
}

int ReactionSystem::numberOfComponents() const {
  return fields.porousMedium ? fields.porousMedium->numberOfComponents() : 0;
}

const std::string & ReactionSystem::speciesName(int s) const {
  if (s < 0 || s >= numberOfSpecies()) { fatal(who, " There is no species ", s, "."); }
  return fields.scalars->speciesName(s);
}

const std::string & ReactionSystem::componentName(int m) const {
  if (m < 0 || m >= numberOfComponents()) { fatal(who, " There is no component ", m, "."); }
  return fields.porousMedium->componentName(m);
}

int ReactionSystem::addRule(ReactionRule * added) {
  std::unique_ptr<ReactionRule> owned(added);
  if (!owned) { fatal(who, " addRule() needs a rule."); }
  if (owned->largestSpecies() >= numberOfSpecies()) {
    fatal(who, " The rule ", owned->name(), " uses species ", owned->largestSpecies(), ", but there are ",
          numberOfSpecies(), ".");
  }
  if (owned->largestComponent() >= numberOfComponents()) {
    fatal(who, " The rule ", owned->name(), " uses component ", owned->largestComponent(), ", but there are ",
          numberOfComponents(), ".");
  }
  if (every > 0 && owned->maximumRate() * T(every) * param::dt > 1) {
    fatal(who, " The rule ", owned->description(*this), " has a rate constant times the reaction step of ",
          owned->maximumRate() * T(every) * param::dt, " (more than 1: the explicit Euler step overshoots).");
  }
  shearNeeded = shearNeeded || owned->needsShearRate();
  hlog << who << " Rule " << rules.size() << ": " << owned->description(*this) << "." << std::endl;
  rules.push_back(std::move(owned));
  return int(rules.size()) - 1;
}

const ReactionRule & ReactionSystem::rule(int index) const {
  if (index < 0 || index >= numberOfRules()) { fatal(who, " There is no rule ", index, "."); }
  return *rules[index];
}

void ReactionSystem::setStepEvery(plint iterations) {
  if (iterations < 1) { fatal(who, " The reaction step interval must be at least 1, not ", iterations, "."); }
  every = iterations;
  checkTimeStep();
}

void ReactionSystem::checkTimeStep() {
  ScalarTransport * scalars = fields.scalars;
  if (every == 0) {
    every = scalars ? scalars->stepEvery() : 1;
    hlog << who << " Reaction steps every " << every << " fluid steps (dtr = " << T(every) * param::dt << " s)."
         << std::endl;
  }
  const T dtr = T(every) * param::dt;
  for (const std::unique_ptr<ReactionRule> & r : rules) {
    if (r->maximumRate() * dtr > 1) {
      fatal(who, " The rule ", r->description(*this), " has a rate constant times the reaction step (",
            r->maximumRate(), " 1/s * ", dtr, " s) of ", r->maximumRate() * dtr,
            ", more than 1: the explicit Euler step overshoots. Lower <reactions><stepEvery> or the rate.");
    }
  }
  if (scalars && every % scalars->stepEvery() != 0) {
    hlog << who << " WARNING: the reaction interval (" << every << ") is not a multiple of the scalars' ("
         << scalars->stepEvery() << "): some reaction steps see concentrations that were not transported since the "
         << "last one." << std::endl;
  }
}

void ReactionSystem::step() {
  if (every == 0) { checkTimeStep(); }
  ScalarTransport * scalars = fields.scalars;
  PorousMedium * porous = fields.porousMedium;
  const int nS = numberOfSpecies(), nC = numberOfComponents();
  c.assign(nS, 0);
  dcdt.assign(nS, 0);
  phi.assign(nC, 0);
  dphidt.assign(nC, 0);
  newPhi.assign(nC, 0);
  std::vector<plint> changed(nS + nC, 0);
  std::vector<plb::ScalarField3D<T> *> cField(nS), phiField(nC);
  const T dtr = T(every) * param::dt;

  ReactionState state;
  state.c = c.data();
  state.phi = phi.data();
  state.dt = dtr;
  ReactionRates rates;
  rates.dcdt = dcdt.data();
  rates.dphidt = dphidt.data();

  plb::MultiBlockLattice3D<T, DESCRIPTOR> & lattice = *fields.hemocell.domain_lattice;
  for (plint bid : lattice.getLocalInfo().getBlocks()) {
    plb::BlockLattice3D<T, DESCRIPTOR> & block = lattice.getComponent(bid);
    const plb::ScalarField3D<int> * clot = porous ? &porous->clotWall().getComponent(bid) : nullptr;
    for (int s = 0; s < nS; s++) { cField[s] = &scalars->concentration(s).getComponent(bid); }
    for (int m = 0; m < nC; m++) { phiField[m] = &porous->solidFraction(m).getComponent(bid); }
    plb::SmartBulk3D bulk(lattice.getMultiBlockManagement(), bid);
    const plb::Box3D local = bulk.toLocal(bulk.getBulk());
    for (plint x = local.x0; x <= local.x1; x++) {
      for (plint y = local.y0; y <= local.y1; y++) {
        for (plint z = local.z0; z <= local.z1; z++) {
          const plb::Cell<T, DESCRIPTOR> & cell = block.get(x, y, z);
          state.clotWall = clot && clot->get(x, y, z);
          // Geometry walls are not part of the reacting domain.
          if (!state.clotWall && cell.getDynamics().isBoundary()) { continue; }
          for (int s = 0; s < nS; s++) {
            c[s] = cField[s]->get(x, y, z);
            dcdt[s] = 0;
          }
          for (int m = 0; m < nC; m++) {
            phi[m] = phiField[m]->get(x, y, z);
            dphidt[m] = 0;
          }
          state.shearRate = shearNeeded && !state.clotWall ? shearRate(cell) : 0;
          for (const std::unique_ptr<ReactionRule> & r : rules) { r->evaluate(state, rates); }

          for (int s = 0; s < nS; s++) {
            if (dcdt[s] == 0) { continue; }
            T value = c[s] + dtr * dcdt[s];
            if (value < 0) {
              value = 0;
              localClampsC++;
            }
            cField[s]->get(x, y, z) = value;
            changed[s] = 1;
          }
          bool anyPhi = false, clamped = false;
          T sum = 0, increase = 0;
          for (int m = 0; m < nC; m++) {
            newPhi[m] = phi[m];
            if (dphidt[m] != 0) {
              anyPhi = true;
              newPhi[m] = phi[m] + dtr * dphidt[m];
              if (newPhi[m] < 0) {
                newPhi[m] = 0;
                clamped = true;
              }
            }
            sum += newPhi[m];
            if (newPhi[m] > phi[m]) { increase += newPhi[m] - phi[m]; }
          }
          if (!anyPhi) { continue; }
          if (sum > phiMax && increase > 0) {
            // Take the excess back from this step's increases, in proportion
            // (all of them if the node was above the bound already).
            const T keep = 1 - std::min(sum - phiMax, increase) / increase;
            for (int m = 0; m < nC; m++) {
              if (newPhi[m] > phi[m]) { newPhi[m] = phi[m] + (newPhi[m] - phi[m]) * keep; }
            }
            clamped = true;
          }
          if (clamped) { localClampsPhi++; }
          for (int m = 0; m < nC; m++) {
            if (dphidt[m] == 0) { continue; }
            phiField[m]->get(x, y, z) = newPhi[m];
            changed[nS + m] = 1;
          }
        }
      }
    }
  }

  // The same decisions on every rank: which fields need their envelopes and caches.
  if (!changed.empty()) { plb::global::mpi().allReduceVect(changed, MPI_MAX); }
  for (int s = 0; s < nS; s++) {
    if (changed[s]) { scalars->concentrationChanged(s); }
  }
  bool phiChanged = false;
  for (int m = 0; m < nC; m++) { phiChanged = phiChanged || changed[nS + m]; }
  if (phiChanged) {
    porous->exchangeEnvelopes();
    porous->refreshResistance();
  }
}

plint ReactionSystem::clampedConcentrations() {
  plint total = localClampsC;
  plb::global::mpi().reduceAndBcast(total, MPI_SUM);
  return total;
}

plint ReactionSystem::clampedSolidFractions() {
  plint total = localClampsPhi;
  plb::global::mpi().reduceAndBcast(total, MPI_SUM);
  return total;
}

void ReactionSystem::logStatus() {
  const plint totalC = clampedConcentrations(), totalPhi = clampedSolidFractions();
  hlog << who << " Clamped since the last output: " << totalC - loggedClampsC
       << " negative concentrations (set to 0) and the solid fractions of " << totalPhi - loggedClampsPhi
       << " nodes (below 0, or summing to more than " << phiMax << "); " << totalC << " and " << totalPhi
       << " since the start." << std::endl;
  loggedClampsC = totalC;
  loggedClampsPhi = totalPhi;
}

} // namespace hemo
