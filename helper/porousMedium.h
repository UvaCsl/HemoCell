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
#ifndef HEMOCELL_POROUS_MEDIUM_H
#define HEMOCELL_POROUS_MEDIUM_H

#include "constant_defaults.h"
#include "multiBlock/multiDataField3D.h"

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace plb {
class XMLreader;
}

namespace hemo {
class Config;
class XMLElement;
class HemoCellFields;

/**
 * @brief Permeability law of one solid component: the inverse permeability
 * 1/K [1/m^2] as a function of its solid fraction phi (volume fraction of the
 * node occupied by the component, 0 to 1).
 *
 * Implementations must give 0 at phi = 0 and be non-decreasing in phi; they
 * may return +infinity (impermeable). inversePermeability() is called per
 * node and must not allocate. Derive from it for a law of a case's own and pass it to
 * PorousMedium::addComponent().
 */
class PermeabilityLaw {
public:
  virtual ~PermeabilityLaw() {}
  /// 1/K [1/m^2] at solid fraction @p phi (0 <= phi <= 1).
  virtual T inversePermeability(T phi) const = 0;
  /// Name of the law as in the XML (`<permeabilityLaw>`), without spaces.
  virtual std::string name() const = 0;
  /// The law with its parameters, for the log.
  virtual std::string description() const = 0;
};

/// `linear`: 1/K = (phi / phiRef) / KRef, i.e. permeability KRef [m^2] at solid fraction phiRef.
class LinearPermeability : public PermeabilityLaw {
public:
  LinearPermeability(T referencePermeability, T referenceSolidFraction);
  T inversePermeability(T phi) const override;
  std::string name() const override { return "linear"; }
  std::string description() const override;

private:
  T referencePermeability, referenceSolidFraction;
};

/**
 * `kozenyCarman`, packed particles (bound platelets):
 * K = Psi^2 d^2 (1 - phi)^3 / (C phi^2), with particle diameter d [m],
 * sphericity Psi (default 1) and constant C (default 180, Carman 1937;
 * Ergun's 150 is also used, e.g. by Wufsus et al., Biophys. J. 104:1812,
 * 2013, eq. 12, with Psi of a disc-shaped platelet). Impermeable at phi = 1.
 */
class KozenyCarmanPermeability : public PermeabilityLaw {
public:
  KozenyCarmanPermeability(T diameter, T sphericity = 1, T constant = 180);
  T inversePermeability(T phi) const override;
  std::string name() const override { return "kozenyCarman"; }
  std::string description() const override;

private:
  T diameter, sphericity, constant;
};

/**
 * `davies`, fibrous media (fibrin): K = a^2 / (16 phi^1.5 (1 + 56 phi^3)),
 * fibre radius a [m] (Davies 1952, as used for fibrin gels by Wufsus et al.,
 * Biophys. J. 104:1812, 2013, eq. 5).
 */
class DaviesPermeability : public PermeabilityLaw {
public:
  explicit DaviesPermeability(T fibreRadius);
  T inversePermeability(T phi) const override;
  std::string name() const override { return "davies"; }
  std::string description() const override;

private:
  T fibreRadius;
};

/// `impermeable`: no resistance below the solid fraction phiRef, impermeable (1/K infinite) from it on.
class ImpermeableLaw : public PermeabilityLaw {
public:
  explicit ImpermeableLaw(T referenceSolidFraction);
  T inversePermeability(T phi) const override;
  std::string name() const override { return "impermeable"; }
  std::string description() const override;

private:
  T referenceSolidFraction;
};

/**
 * @brief The law of a `<component>` element of `<porousMedium>`
 * (`<permeabilityLaw>` and its parameters, see doc/user_guide/xml_files.rst).
 * Fatal error naming the element for an unknown law or invalid parameters.
 */
std::unique_ptr<PermeabilityLaw> permeabilityLawFromXML(XMLElement & component);

/**
 * @brief A porous medium in the fluid: solid components with their solid
 * fractions per lattice node, the resulting Darcy resistance of the nodes,
 * and the conversion of nodes that became too dense into bounce-back walls
 * (clot walls). Section 3.1 of doc/plans/thrombus_porosity_scalars_plan.md.
 *
 * Owned by HemoCellFields, created by HemoCell::initializeCellfield() when
 * the configuration has a `<porousMedium>` section; the lattice must then
 * have GuoDarcyBGKdynamics (HemoCell creates it so). The fields live on the
 * domain lattice's block structure with its envelope width, so block-local
 * coordinates are those of the lattice blocks; with a pre-inlet, its ranks
 * own no blocks of them but take part in every collective call.
 *
 * The resistance of a node (lattice external scalar resistanceBeginsAt) is
 *     alpha = nu dt sum_m 1 / K_m(phi_m)
 * (nu the kinematic viscosity [m^2/s], dt the time step [s]), capped at
 * maximumResistance, and 0 in wall nodes. A non-wall node whose resistance
 * reaches the wall resistance alpha_wall becomes a clot wall at the next
 * wall update (updateWalls()); until then it is pending and keeps the drag.
 * Clot walls stay walls. Solid fractions are not limited to their sum <= 1
 * here; the code that changes them keeps them in [0, 1].
 */
class PorousMedium {
public:
  /// Cap of the resistance written to the lattice (pending nodes, impermeable laws): finite, so that alpha * u is.
  static const T maximumResistance;
  /// Default of `<wallResistance>` (alpha_wall).
  static const T defaultWallResistance;
  /**
   * Largest alpha_wall for which the drag scheme was validated (V9 of the
   * plan: tests/validation/porous, uniform drag, Brinkman channel and step
   * change of the resistance at tau = 1 and 1.82). A larger
   * `<wallResistance>` is a fatal error.
   */
  static const T validatedWallResistance;

  /**
   * @brief Read `<porousMedium>` of @p cfg, create its components and log
   * what the wall resistance means. Collective.
   * Fatal error if the lattice dynamics are not GuoDarcyBGKdynamics, with
   * interior viscosity, or for invalid settings.
   */
  PorousMedium(HemoCellFields & fields, Config & cfg);
  ~PorousMedium();
  PorousMedium(const PorousMedium &) = delete;
  PorousMedium & operator=(const PorousMedium &) = delete;

  /**
   * @brief Add a solid component (all solid fractions 0). Collective.
   * @param[in] name unique, letters, digits and '_' (used in file and dataset names)
   * @param[in] law owned by this object afterwards
   * @param[in] bindsPlatelets whether the component counts towards bindingSolidFraction() (binding nodes)
   * @return index of the component
   */
  int addComponent(const std::string & name, PermeabilityLaw * law, bool bindsPlatelets = false);
  /// Index of the component @p name; fatal error if there is none.
  int component(const std::string & name) const;
  int numberOfComponents() const { return int(components.size()); }
  const std::string & componentName(int component) const;
  const PermeabilityLaw & permeabilityLaw(int component) const;
  bool bindsPlatelets(int component) const;

  /// Solid fraction of @p component per node (bulk and envelope of every block).
  plb::MultiScalarField3D<T> & solidFraction(int component);
  /// 1 in nodes that were converted into clot walls, else 0.
  plb::MultiScalarField3D<int> & clotWall() { return *clotWalls; }

  /**
   * @brief Binding nodes (1), bulk and envelope of every block: the wall
   * binding sites of the case (addWallBindingSites()) and the nodes whose
   * solid fraction, summed over the components that bind platelets, reaches
   * bindingSolidFraction(). Recomputed by refreshResistance().
   */
  plb::MultiScalarField3D<int> & bindingNodes() { return *bindingFlags; }
  /// The binding nodes of the local block @p blockId (block-local coordinates, bulk and envelope).
  const std::vector<plb::Dot3D> & bindingNodeList(plint blockId) const;
  /**
   * @brief Mark the wall nodes inside @p domain (absolute lattice coordinates)
   * that have a non-wall neighbour (of the 26) as binding sites, then
   * refresh the binding nodes. Collective.
   */
  void addWallBindingSites(const plb::Box3D & domain);
  /// `<bindingSolidFraction>`; +infinity if not set (deposited material does not bind).
  T bindingSolidFraction() const { return phiBinding; }
  /// `<repulsionSolidFraction>`; +infinity if not set (only walls repel cells).
  T repulsionSolidFraction() const { return phiRepulsion; }
  /**
   * @brief Per node of the local block @p blockId (index (x Ny + y) Nz + z,
   * bulk and envelope), 1 where the solid fraction of all components reaches
   * repulsionSolidFraction(): such nodes are added to the wall-repulsion list
   * like walls. nullptr if `<repulsionSolidFraction>` is not set.
   */
  const std::vector<char> * repulsiveNodes(plint blockId) const;

  /**
   * @brief Add @p amount to the solid fraction of @p component at the
   * block-local node (x, y, z) of the local block @p blockId, at most up to
   * 1. Not collective; call exchangeEnvelopes() and refreshResistance()
   * afterwards (the binding step does).
   * @return the amount added (less than @p amount where the node fills up)
   */
  T addSolidFraction(int component, plint blockId, plint x, plint y, plint z, T amount);
  /**
   * @brief Accumulate the cells bound in one binding step, per cell type
   * (index of the type), and the solid volume they deposited [m^3]; each
   * rank passes its own counts. Collective (sums over ranks).
   */
  void countBoundCells(std::vector<plint> boundPerType, double depositedVolume);
  /// Cells bound since the start (restored at a restart), per cell type.
  const std::vector<plint> & boundCells() const { return bound; }
  /// Solid volume deposited by bound cells since the start [m^3].
  double depositedSolidVolume() const { return deposited; }
  /// Transient binding: the tethered cells per type at the last binding step
  /// (all ranks; set by HemoCellFields::bindCells(), not checkpointed).
  void setTetheredCells(const std::vector<plint> & perType) { tethered = perType; }
  /// Transient binding: the tethered cells per type at the last binding step (empty before the first).
  const std::vector<plint> & tetheredCells() const { return tethered; }
  /**
   * @brief Append a line to csv/bound_cells.csv in the output directory
   * (iteration, time [s], bound cells per type, deposited volume and solid
   * volume per component [m^3], and with transient binding the tethered
   * cells of each tethering type at the last binding step); writes the
   * header if the file is new. Collective (solid volumes); rank 0 writes.
   */
  void writeBoundCellsCSV(plint iteration);

  /**
   * @brief Set the solid fraction of @p component to @p value in the nodes
   * of @p domain (absolute lattice coordinates), then exchange envelopes and
   * refresh the resistance. Collective.
   * @param[in] value 0 to 1 (fatal error otherwise)
   */
  void setSolidFraction(int component, const plb::Box3D & domain, T value);
  /// As above, for every node, with the value of @p value at absolute lattice coordinates (x, y, z).
  void setSolidFraction(int component, const std::function<T(plint, plint, plint)> & value);

  /// Copy the bulk values of all fields into the envelopes of their neighbours (incl. periodic). Collective.
  void exchangeEnvelopes();
  /**
   * @brief Write the resistance of every node (bulk and envelope of every
   * local block) into the lattice from the solid fractions; 0 in wall nodes.
   * Call after exchangeEnvelopes() whenever solid fractions changed. Does not
   * change lattice dynamics. Collective: with wall repulsion, the ranks agree
   * whether the dense nodes changed and then rebuild the wall-repulsion lists
   * (HemoCellFields::populateBoundaryParticles()).
   */
  void refreshResistance();
  /// Resistance alpha (lattice units, uncapped, may be +infinity) of a node with the solid fractions @p phi [numberOfComponents()].
  T resistance(const T * phi) const;

  /**
   * @brief Convert pending nodes into clot walls (bounce-back), section 3.1.1
   * of the plan. Collective; call when particle envelopes are synchronised
   * (HemoCell::iterate() does every wallUpdateEvery() iterations).
   *
   * Each block decides for its bulk nodes: a non-wall node with resistance >=
   * wallResistance() converts unless (with protectCells()) a cell vertex has
   * it as its nearest node; then the flags are exchanged and every block gives
   * the flagged nodes of its bulk and envelope bounce-back dynamics and
   * resistance 0. Populations are left as they are. The wall-repulsion node
   * list is rebuilt on blocks that changed (if wall repulsion is enabled).
   */
  void updateWalls();
  /// Nodes at or above the wall resistance that the last updateWalls() left pending (all ranks).
  plint pendingNodes() const { return pending; }
  /// Nodes converted into clot walls since the start, all ranks (after a restart: of the original run).
  plint convertedNodes() const { return converted; }
  /// Volume of @p component, sum of phi dx^3 over the bulk nodes that are not geometry walls [m^3]. Collective.
  T totalSolidVolume(int component);

  T wallResistance() const { return alphaWall; }
  /// Iterations between wall updates; 0 until resolved by HemoCell::sanityCheck() (default: the particle velocity update interval).
  plint wallUpdateEvery() const { return updateEvery; }
  void setWallUpdateEvery(plint iterations);
  bool protectCells() const { return protect; }

  /// Set the periodicity of all fields (HemoCell::setSystemPeriodicity()). Collective.
  void setPeriodicity(int axis, bool periodic);
  /**
   * @brief Remember which nodes are walls of the geometry (all nodes of every
   * local block). Called before the first wall update and before a restart
   * loads its lattice; not collective.
   */
  void captureGeometryWalls();

  /// Comma-separated `name:law` of the components, for checkpoint.xml.
  std::string componentRecord() const;
  /// Comma-separated bound cells per cell type, for checkpoint.xml.
  std::string boundCellsRecord() const;
  /// Save the solid fractions and clot walls into the checkpoint directory (previous files renamed to .old). Collective.
  void checkpoint();
  /**
   * @brief Restore the fields from the checkpoint (after its lattice was
   * loaded) and check them against @p checkpointXML (components; a different
   * wall resistance is a warning). Re-applies the clot walls on bulk and
   * envelope, checks that the lattice has walls exactly at geometry and clot
   * walls (fatal error otherwise) and refreshes the resistance. Collective.
   */
  void restore(plb::XMLreader & checkpointXML);
  /// Log converted and pending nodes (rank 0; values of the last update).
  void logStatus();

private:
  struct Component {
    std::string name;
    std::unique_ptr<PermeabilityLaw> law;
    bool bindsPlatelets;
    std::unique_ptr<plb::MultiScalarField3D<T>> phi;
  };

  template <typename V>
  plb::MultiScalarField3D<V> * newField(V initial);
  /// Give the flagged nodes of every local block (bulk and envelope) bounce-back dynamics; true for blocks that changed.
  std::vector<bool> applyClotWalls();
  void rebuildCaches(const std::vector<bool> & changed);
  /// Binding nodes, their lists and the repulsive nodes from the (exchanged) fields; true for blocks whose repulsive nodes changed.
  std::vector<bool> refreshBindingAndRepulsion();
  size_t localIndex(plint blockId) const;
  void logSettings();

  HemoCellFields & fields;
  std::vector<Component> components;
  std::unique_ptr<plb::MultiScalarField3D<int>> clotWalls;
  /// Wall binding sites set by the case (checkpointed).
  std::unique_ptr<plb::MultiScalarField3D<int>> bindingSites;
  /// Binding nodes, derived from bindingSites and the solid fractions.
  std::unique_ptr<plb::MultiScalarField3D<int>> bindingFlags;
  /// Index of a local block in getLocalInfo().getBlocks() of the fields.
  std::map<plint, size_t> blockIndex;
  /// Per local block: binding nodes, and repulsive nodes (empty without `<repulsionSolidFraction>`).
  std::vector<std::vector<plb::Dot3D>> bindingLists;
  std::vector<std::vector<char>> repulsive;
  T phiBinding, phiRepulsion;
  std::vector<plint> bound;
  std::vector<plint> tethered;
  double deposited = 0;
  /// Per local block (order of getLocalInfo().getBlocks()), 1 for geometry walls; valid once geometryCaptured.
  std::vector<std::vector<char>> geometryWalls;
  bool geometryCaptured = false;
  T alphaWall;
  plint updateEvery = 0;
  bool protect = true;
  /// nu dt [m^2], converts 1/K [1/m^2] into the lattice resistance.
  T nuDt;
  plint pending = 0, converted = 0, convertedAtLastLog = 0;
};

} // namespace hemo

#endif
