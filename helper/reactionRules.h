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
#ifndef HEMOCELL_REACTION_RULES_H
#define HEMOCELL_REACTION_RULES_H

#include "constant_defaults.h"

#include <algorithm>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace hemo {
class Config;
class XMLElement;
class HemoCellFields;
class ScalarTransport;
class PorousMedium;
class ReactionSystem;

/**
 * @brief What a reaction rule sees of one lattice node (SI units).
 *
 * Valid for the duration of one ReactionRule::evaluate() call.
 */
struct ReactionState {
  /// Concentrations [unit/m^3], one per species of the scalars (ReactionSystem::numberOfSpecies()).
  const T * c;
  /// Solid fractions (0 to 1), one per component of the porous medium (ReactionSystem::numberOfComponents()).
  const T * phi;
  /// Shear rate [1/s] of the node (hemo::shearRate()); 0 in clot walls, and 0 unless a rule needsShearRate().
  T shearRate;
  /// Time step of the reaction step [s] (ReactionSystem::stepEvery() fluid steps).
  T dt;
  /// Whether the node is a clot wall of the porous medium (else a fluid node, porous or not).
  bool clotWall;
};

/// The rates a rule adds to (ReactionRule::evaluate()); zero before the first rule of a node.
struct ReactionRates {
  /// dc/dt [unit/(m^3 s)], one per species.
  T * dcdt;
  /// dphi/dt [1/s], one per component.
  T * dphidt;
};

/**
 * @brief A local reaction rule: rates of change of the concentrations and
 * solid fractions of a node, from that node's state (plan, section 3.3).
 *
 * ReactionSystem::step() calls evaluate() for every fluid and clot-wall node
 * (geometry walls are skipped) and every rule, sums the rates and takes an
 * explicit Euler step. Rules resolve species and component indices once
 * (constructor); evaluate() is called per node and must not allocate, log,
 * look up names or keep state that depends on the order of the nodes (it is
 * const; the result must depend on the node's state only, so that every
 * decomposition gives the same fields).
 */
class ReactionRule {
public:
  virtual ~ReactionRule() {}
  /// Add this rule's rates for the node @p in to @p out.
  virtual void evaluate(const ReactionState & in, ReactionRates & out) const = 0;
  /// Kind of rule, without spaces (e.g. "deposition", as `<type>` in the XML).
  virtual std::string name() const = 0;
  /// The rule with its parameters, for the log; @p system gives the names of species and components.
  virtual std::string description(const ReactionSystem & system) const;
  /// Whether evaluate() reads ReactionState::shearRate (computing it costs a pass over the populations).
  virtual bool needsShearRate() const { return false; }
  /**
   * Largest first-order rate constant k [1/s] of the rule (a term
   * proportional to the quantity it changes, as -k c): the reaction step
   * must have k dt <= 1, or the explicit Euler step would overshoot
   * (ReactionSystem::checkTimeStep()). 0 if the rule has none.
   */
  virtual T maximumRate() const { return 0; }
  /// Largest species and component index the rule reads or writes (-1: none); checked by ReactionSystem::addRule().
  virtual int largestSpecies() const { return -1; }
  virtual int largestComponent() const { return -1; }
};

/**
 * @brief Gate g(c) of a rule on the concentration of one species:
 * `one` (g = 1), `step` (g = 1 if c >= threshold, else 0) or `hill`
 * (g = c^n / (c^n + c_half^n), 0 for c <= 0).
 */
class ReactionGate {
public:
  enum Type { one, step, hill };
  /// g = 1.
  ReactionGate();
  /// g = 1 where the concentration of @p species reaches @p threshold [unit/m^3].
  static ReactionGate stepAt(int species, T threshold);
  /// Hill function of @p species with half-saturation @p half [unit/m^3] (> 0) and exponent @p exponent (> 0).
  static ReactionGate hillOf(int species, T half, T exponent = 1);
  T operator()(const T * c) const;
  Type type() const { return kind; }
  /// Species of the gate (-1 for `one`).
  int species() const { return gated; }
  /// For the log, e.g. "step(thrombin >= 1e-06)".
  std::string description(const ReactionSystem & system) const;

private:
  Type kind;
  int gated;
  T threshold, exponent, halfPower;
};

/// Shear-rate window h: 1 for minimum <= shear rate <= maximum [1/s], else 0.
class ShearWindow {
public:
  /// [0, infinity): always open (clot walls, with shear rate 0, included).
  ShearWindow();
  ShearWindow(T minimum, T maximum);
  bool open(T shearRate) const { return shearRate >= lowest && shearRate <= highest; }
  /// Whether the window can close (a rule with it needs the shear rate).
  bool restricts() const { return lowest > 0 || highest < std::numeric_limits<T>::infinity(); }
  T minimum() const { return lowest; }
  T maximum() const { return highest; }
  std::string description() const;

private:
  T lowest, highest;
};

/**
 * `deposition`: solid fraction of a component formed at a rate, e.g. fibrin
 * driven by thrombin:
 *     dphi_m/dt = k g(c_s) h(gamma_dot) max(0, phiMax - phi_m)
 * with an optional consumption of a species (in the XML the gate's),
 * dc_s/dt = -y dphi_m/dt.
 */
class DepositionRule : public ReactionRule {
public:
  /**
   * @param[in] component m, index in the porous medium
   * @param[in] rate k [1/s], > 0
   * @param[in] phiMax solid fraction the deposition approaches, (0, 1]
   * @param[in] gate g on the species s (ReactionGate(): none)
   * @param[in] window h
   * @param[in] consumedSpecies the species consumed (-1: none)
   * @param[in] consumption y [unit/m^3 per unit of solid fraction], >= 0
   */
  DepositionRule(int component, T rate, T phiMax, const ReactionGate & gate = ReactionGate(),
                 const ShearWindow & window = ShearWindow(), int consumedSpecies = -1, T consumption = 0);
  void evaluate(const ReactionState & in, ReactionRates & out) const override;
  std::string name() const override { return "deposition"; }
  std::string description(const ReactionSystem & system) const override;
  bool needsShearRate() const override { return window.restricts(); }
  T maximumRate() const override { return rate; }
  int largestSpecies() const override { return std::max(gate.species(), consumed); }
  int largestComponent() const override { return component; }

private:
  int component;
  T rate, phiMax;
  ReactionGate gate;
  ShearWindow window;
  int consumed;
  T consumption;
};

/**
 * `release`: a species produced by a component, e.g. an agonist released by
 * bound platelets: dc_s/dt = k phi_m h(gamma_dot).
 */
class ReleaseRule : public ReactionRule {
public:
  /**
   * @param[in] species s
   * @param[in] component m
   * @param[in] rate k [unit/(m^3 s)] at solid fraction 1, > 0
   * @param[in] window h
   */
  ReleaseRule(int species, int component, T rate, const ShearWindow & window = ShearWindow());
  void evaluate(const ReactionState & in, ReactionRates & out) const override;
  std::string name() const override { return "release"; }
  std::string description(const ReactionSystem & system) const override;
  bool needsShearRate() const override { return window.restricts(); }
  int largestSpecies() const override { return species; }
  int largestComponent() const override { return component; }

private:
  int species, component;
  T rate;
  ShearWindow window;
};

/// `decay`: first-order loss of a species (inhibition, degradation): dc_s/dt = -k c_s.
class DecayRule : public ReactionRule {
public:
  /**
   * @param[in] species s
   * @param[in] rate k [1/s], > 0
   */
  DecayRule(int species, T rate);
  void evaluate(const ReactionState & in, ReactionRates & out) const override;
  std::string name() const override { return "decay"; }
  std::string description(const ReactionSystem & system) const override;
  T maximumRate() const override { return rate; }
  int largestSpecies() const override { return species; }

private:
  int species;
  T rate;
};

/**
 * `conversion`: species a turns into species b (simple cascades), optionally
 * gated by another species s: dc_a/dt = -k g(c_s) c_a, dc_b/dt = +y k g(c_s) c_a.
 */
class ConversionRule : public ReactionRule {
public:
  /**
   * @param[in] from a
   * @param[in] to b (not a)
   * @param[in] rate k [1/s], > 0
   * @param[in] yield y (b formed per a consumed), >= 0
   * @param[in] gate g on the species s (ReactionGate(): none)
   */
  ConversionRule(int from, int to, T rate, T yield = 1, const ReactionGate & gate = ReactionGate());
  void evaluate(const ReactionState & in, ReactionRates & out) const override;
  std::string name() const override { return "conversion"; }
  std::string description(const ReactionSystem & system) const override;
  T maximumRate() const override { return rate; }
  int largestSpecies() const override;

private:
  int from, to;
  T rate, yield;
  ReactionGate gate;
};

/**
 * @brief The built-in rule of a `<rule>` element of `<reactions>` (see
 * doc/user_guide/concepts/reactions.rst); species and components by name.
 * Fatal error naming the element for an unknown type, unknown names or
 * invalid parameters.
 */
std::unique_ptr<ReactionRule> reactionRuleFromXML(XMLElement & rule, const ScalarTransport * scalars,
                                                  const PorousMedium * porous);

/**
 * @brief Reaction rules acting on the passive scalars and the solid
 * fractions of the porous medium (plan, sections 3.3 and 4.4).
 *
 * Owned by HemoCellFields, created by HemoCell::initializeCellfield() when
 * the configuration has a `<reactions>` section (after the porous medium and
 * the scalars, which it needs at least one of). Every stepEvery() fluid
 * steps, right after the scalar transport, step() visits every fluid and
 * clot-wall node of the domain lattice (bulk; geometry walls are skipped),
 * sums the rates of all rules and takes an explicit Euler step of length
 * `dtr = stepEvery() * dt` (operator splitting: the concentrations change
 * here, not through sources of the scalar transport):
 *
 *     c   += dtr * dc/dt,    c < 0 is set to 0;
 *     phi += dtr * dphi/dt,  phi < 0 is set to 0, and the increases of a node
 *                            are reduced in proportion where
 *                            sum_m phi_m would exceed maximumSolidFraction().
 *
 * Clamped concentrations are counted per value, clamped solid fractions per
 * node (logStatus()). Afterwards
 * the held concentrations of the scalars are set again, the envelopes of the
 * changed fields exchanged and, if solid fractions changed, the resistance,
 * binding nodes and repulsive nodes refreshed. The step never changes the
 * lattice dynamics: nodes it brings to the wall resistance stay pending until
 * the next wall update (PorousMedium::updateWalls()). Rules keep acting in
 * clot walls, with shear rate 0.
 *
 * XML rules may only name species and components of the configuration;
 * rules on those a case adds in C++ are added with addRule().
 */
class ReactionSystem {
public:
  /// Default of `<maximumSolidFraction>`.
  static const T defaultMaximumSolidFraction;

  /**
   * @brief Read `<reactions>` of @p cfg and create its rules. Collective.
   * Fatal error for invalid settings, or without scalars and porous medium.
   */
  ReactionSystem(HemoCellFields & fields, Config & cfg);
  ~ReactionSystem();
  ReactionSystem(const ReactionSystem &) = delete;
  ReactionSystem & operator=(const ReactionSystem &) = delete;

  /**
   * @brief Add a rule (owned by this object afterwards) and log its
   * description. Not collective, but every rank must add the same rules in
   * the same order. Fatal error if it names a species or component that does
   * not exist, or (once the interval is known) if its maximumRate() is too
   * large for it.
   * @return index of the rule
   */
  int addRule(ReactionRule * rule);
  int numberOfRules() const { return int(rules.size()); }
  const ReactionRule & rule(int index) const;

  /// Species of the scalars (0 without scalars).
  int numberOfSpecies() const;
  /// Components of the porous medium (0 without one).
  int numberOfComponents() const;
  const std::string & speciesName(int species) const;
  const std::string & componentName(int component) const;

  /**
   * @brief One reaction step of all rules over all nodes (see the class
   * description). Collective. HemoCell::iterate() calls it every stepEvery()
   * iterations, right after the scalar transport.
   */
  void step();
  /// Iterations between reaction steps; 0 until checkTimeStep() resolves the default (the scalars' interval, else 1).
  plint stepEvery() const { return every; }
  /// Run every @p iterations fluid steps (>= 1), then checkTimeStep().
  void setStepEvery(plint iterations);
  /// `<maximumSolidFraction>`: bound on the sum of the solid fractions of a node, (0, 1].
  T maximumSolidFraction() const { return phiMax; }
  /**
   * @brief Resolve the default interval and check the rules against it:
   * fatal error if a rule's maximumRate() * dtr exceeds 1; a warning if the
   * interval is not a multiple of the scalars' one. HemoCell::sanityCheck()
   * and step() call it. Not collective.
   */
  void checkTimeStep();

  /// Concentration values set to 0 by the clamp since the start (or the restart), all ranks. Collective.
  plint clampedConcentrations();
  /// Nodes whose solid fractions were clamped since the start (or the restart), all ranks. Collective.
  plint clampedSolidFractions();
  /// Log the clamps since the last log. Collective.
  void logStatus();

private:
  HemoCellFields & fields;
  std::vector<std::unique_ptr<ReactionRule>> rules;
  plint every = 0;
  T phiMax;
  bool shearNeeded = false;
  /// Clamps on this rank, and the totals of all ranks at the last log.
  plint localClampsC = 0, localClampsPhi = 0, loggedClampsC = 0, loggedClampsPhi = 0;
  /// Per-node buffers, sized at each step (no allocation in the node loop).
  std::vector<T> c, phi, dcdt, dphidt, newPhi;
};

/// Whether @p cfg has a `<reactions>` section.
bool reactionsEnabled(const Config & cfg);

} // namespace hemo

#endif
