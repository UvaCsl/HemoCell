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
#ifndef HEMOCELL_SCALAR_TRANSPORT_H
#define HEMOCELL_SCALAR_TRANSPORT_H

#include "constant_defaults.h"
#include "multiBlock/multiDataField3D.h"

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace plb {
class XMLreader;
}

namespace hemo {
class Config;
class HemoCellFields;

/// Condition on a face of the domain for one species (ScalarTransport::setBoundary()).
enum class ScalarBoundary {
  /// The face is periodic (only on axes on which the lattice is periodic, and always there).
  periodic,
  /// The nodes on the face are held at a value [unit/m^3].
  dirichlet,
  /// Zero normal gradient: neither advection nor diffusion changes the nodes
  /// on the face through it; the scalar leaves with outflowing fluid.
  zeroGradient,
  /// No flux through the face. In this scheme (advective form, see
  /// ScalarTransport) the same as zeroGradient; both names are accepted.
  noFlux
};

/// Flux limiter of the advection (ScalarTransport::setLimiter()), from the
/// most diffusive (upwind: first order) to the most compressive (superbee).
enum class FluxLimiter { upwind, minmod, vanLeer, monotonizedCentral, superbee };

/**
 * @brief Passive scalars (species) transported by the fluid: for each species
 * `dc/dt + u . grad c = div(D grad c) + S` on the lattice nodes (plan,
 * section 3.2).
 *
 * Explicit finite volumes with the lattice nodes as cell centres, every
 * stepEvery() fluid steps with the time step `dts = stepEvery() * dt`:
 *
 * - advection with second-order flux-limited (TVD, Sweby) face values,
 *   `c_f = c_up + psi(r) (1 - |nu_f|) (c_down - c_up) / 2`, `nu_f = u_f dts / dx`,
 *   in advective form, `c -= dts / dx * sum_f u_out,f (c_f - c)`, so that a
 *   uniform field stays uniform although the velocity of the fluid with
 *   cells is not discretely divergence-free (the total amount is then
 *   conserved up to that divergence; totalAmount());
 * - face velocity: the mean of the two node velocities of the fluid
 *   (computeVelocity(): the Darcy velocity in porous nodes), 0 on faces that
 *   touch a wall node;
 * - diffusion with central differences and the harmonic mean of the node
 *   diffusivities: D in fluid nodes, `clotWallFactor * D` in clot walls
 *   (diffusion only, decision D9 of the plan), 0 in geometry walls, which are
 *   not part of the scalar domain.
 *
 * Stability: `(|u_x| + |u_y| + |u_z|)_max * stepEvery() <= cflMax()` in
 * lattice units (checked at every step, fatal error with the value), and
 * `D dt / dx^2 * max(1, clotWallFactor) * stepEvery() <= 1/6` (checked when a
 * species is added and when stepEvery() changes).
 *
 * The fields use the blocks and block-local coordinates of the domain lattice
 * (not a pre-inlet) with its allocated envelope (2 layers, the width of the
 * stencil). Geometry walls are read from the lattice at the first step (and
 * at refreshMask()); clot walls of the porous medium from its clotWall()
 * field. Concentrations are opaque numbers to the solver; the documentation
 * uses mol/m^3 ("unit/m^3" below).
 */
class ScalarTransport {
public:
  /// Default of `<cflMax>`.
  static const T defaultCflMax;

  /**
   * @brief Read `<scalars>` of @p cfg and create its species. Collective.
   * Fatal error for invalid or unknown settings, or if the lattice has fewer
   * than two envelope layers.
   */
  ScalarTransport(HemoCellFields & fields, Config & cfg);
  ~ScalarTransport();
  ScalarTransport(const ScalarTransport &) = delete;
  ScalarTransport & operator=(const ScalarTransport &) = delete;

  /**
   * @brief Add a species (concentration @p initialValue everywhere). Collective.
   * @param[in] name unique, letters, digits and '_' (used in file and dataset names)
   * @param[in] diffusivity D [m^2/s], > 0
   * @param[in] initialValue [unit/m^3]
   * @param[in] clotWallFactor factor on D in clot walls, >= 0 (0: impermeable clot walls)
   * @return index of the species
   */
  int addSpecies(const std::string & name, T diffusivity, T initialValue = 0, T clotWallFactor = 1);
  /// Index of the species @p name; fatal error if there is none.
  int species(const std::string & name) const;
  int numberOfSpecies() const { return int(all.size()); }
  const std::string & speciesName(int species) const;
  /// D [m^2/s].
  T diffusivity(int species) const;
  T clotWallFactor(int species) const;

  /// Name of face @p face (0 to 5: xNeg, xPos, yNeg, yPos, zNeg, zPos), as in `<boundary>`.
  static const char * faceName(int face);
  /**
   * @brief Set the condition of face @p face (0 to 5, see faceName()) for a
   * species; @p value [unit/m^3] for dirichlet. Faces without a condition
   * are periodic where the lattice is periodic and noFlux elsewhere; a
   * periodic condition on a non-periodic axis, or another one on a periodic
   * axis, is a fatal error at the first step. Not collective.
   */
  void setBoundary(int species, int face, ScalarBoundary type, T value = 0);
  ScalarBoundary boundary(int species, int face) const;

  /**
   * @brief A flux @p flux [unit/(m^2 s)] into the scalar domain through every
   * face between a geometry-wall node inside @p region (absolute lattice
   * coordinates) and a fluid or clot-wall node; with @p bindingSitesOnly only
   * through faces of the binding sites of the porous medium. Not collective.
   */
  void addWallFlux(int species, const plb::Box3D & region, T flux, bool bindingSitesOnly = false);
  /// A volumetric source @p rate [unit/(m^3 s)] in the fluid and clot-wall nodes of @p region. Not collective.
  void addSource(int species, const plb::Box3D & region, T rate);
  /// Hold the nodes of @p region (fluid and clot walls) at @p value [unit/m^3]. Not collective.
  void addFixedRegion(int species, const plb::Box3D & region, T value);

  /// Concentration [unit/m^3] per node (bulk and envelope of every block).
  plb::MultiScalarField3D<T> & concentration(int species);
  /// Set the concentration in a box (absolute lattice coordinates). Collective.
  void setConcentration(int species, const plb::Box3D & domain, T value);
  /// Set the concentration everywhere from @p value (x, y, z), absolute lattice coordinates. Collective.
  void setConcentration(int species, const std::function<T(plint, plint, plint)> & value);
  /// Copy the bulk of the concentration of @p species into the envelopes of the neighbouring blocks. Collective.
  void exchangeEnvelopes(int species);
  /**
   * @brief Call after changing bulk concentrations of @p species outside
   * step() (the reaction step does): sets the held nodes (dirichlet faces,
   * addFixedRegion()) to their values again and exchanges the envelopes.
   * Collective.
   */
  void concentrationChanged(int species);

  /**
   * @brief One update of every species with `dts = stepEvery() * dt`: the
   * velocity of the fluid, advection and diffusion, sources, fixed values,
   * envelope exchange. HemoCell::iterate() calls it right after the fluid
   * step every stepEvery() iterations. Collective. Fatal error if the CFL
   * bound is exceeded.
   */
  void step();
  plint stepEvery() const { return every; }
  /// Run every @p iterations fluid steps (>= 1); fatal error if the diffusion bound is exceeded.
  void setStepEvery(plint iterations);
  FluxLimiter limiter() const { return fluxLimiter; }
  void setLimiter(FluxLimiter limiter) { fluxLimiter = limiter; }
  static const char * limiterName(FluxLimiter limiter);
  T cflMax() const { return cfl; }

  /**
   * @brief Node mask: 0 fluid, 1 geometry wall (not part of the scalar
   * domain; also outside the domain on non-periodic faces), 2 clot wall.
   * Rebuilt from the lattice and the porous medium at the first step and by
   * refreshMask().
   */
  plb::MultiScalarField3D<int> & nodeMask() { return *mask; }
  /// Rebuild the node mask from the lattice dynamics and the clot walls. Collective; PorousMedium::updateWalls() calls it when nodes converted.
  void refreshMask();

  /// Sum of c dx^3 over the fluid and clot-wall nodes [unit]. Collective.
  T totalAmount(int species);
  /// Smallest and largest concentration of the fluid and clot-wall nodes. Collective.
  void range(int species, T & minimum, T & maximum);
  /// Log the total amount and the range of every species. Collective.
  void logStatus();

  /// Toggle the periodicity of all fields (HemoCell::setSystemPeriodicity()).
  void setPeriodicity(int axis, bool periodic);
  /// Fatal error if a face condition disagrees with the periodicity of the lattice (HemoCell::sanityCheck()).
  void checkBoundaries();

  /// "name:diffusivity,..." of the species, for checkpoint.xml.
  std::string speciesRecord() const;
  /// Write the concentrations into the checkpoint directory. Collective.
  void checkpoint();
  /// Load the concentrations of a checkpoint; fatal error if its species differ. Collective.
  void restore(plb::XMLreader & checkpointXML);

private:
  struct Region {
    plb::Box3D box;
    T value;
    bool bindingSitesOnly;
  };
  struct Species {
    std::string name;
    T diffusivity, clotWallFactor;
    std::unique_ptr<plb::MultiScalarField3D<T>> c;
    ScalarBoundary face[6];
    T faceValue[6];
    bool faceSet[6];
    std::vector<Region> wallFluxes, sources, fixed;
  };
  template <typename V>
  plb::MultiScalarField3D<V> * newField(V initial);
  void checkIndex(int species) const;
  void checkDiffusion(const Species & s) const;
  /// Check the boundaries and build the mask (with the held values) if not done yet. Collective.
  void prepare();
  void fillVelocity();
  template <class Limiter>
  void update(Species & s);
  void applySources(Species & s);
  void applyHeldValues(Species & s);
  void logSettings();

  HemoCellFields & fields;
  std::vector<std::unique_ptr<Species>> all;
  std::unique_ptr<plb::MultiScalarField3D<T>> scratch;
  std::unique_ptr<plb::MultiTensorField3D<T, 3>> velocityField;
  std::unique_ptr<plb::MultiScalarField3D<int>> mask;
  plint every = 1;
  FluxLimiter fluxLimiter = FluxLimiter::monotonizedCentral;
  T cfl;
  bool maskBuilt = false, boundariesChecked = false;
};

/// Whether @p cfg has a `<scalars>` section.
bool scalarsEnabled(const Config & cfg);

} // namespace hemo

#endif
