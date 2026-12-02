.. _porous_medium:

Porous medium and clot walls
============================

HemoCell can represent deposited material, such as bound platelets or fibrin,
as a porous medium in the fluid: every lattice node carries the solid
fraction of each solid component, the fluid feels a Darcy drag that follows
from them, and nodes that become too dense turn into bounce-back walls (clot
walls). This page describes the model, its units and its limits. The design
and the validation plan are in ``doc/plans/thrombus_porosity_scalars_plan.md``
(sections 3.1 and 4.1 to 4.2). :ref:`thrombus_model` shows how the porous
medium couples with the other parts of the thrombus model.

The model
---------

**Drag.** In porous nodes the momentum equation gets the Darcy drag
``-(mu / K) u``, the Brinkman equation with the fluid's own viscosity. In
lattice units the drag is ``F_D = -alpha u`` with the dimensionless
*resistance*

.. code-block:: text

   alpha = nu dt sum_m 1 / K_m(phi_m)

where ``nu`` is the kinematic viscosity [m\ :sup:`2`/s] (``<nuP>``), ``dt``
the time step [s], ``phi_m`` the solid fraction of component ``m`` in the node
(0 to 1) and ``K_m`` its permeability [m\ :sup:`2`] from the component's
permeability law. The resistances of the components add (resistances in
parallel, as for fibrin and platelets in Wufsus et al., Biophys. J. 104:1812,
2013).

**Implicit treatment.** ``hemo::GuoDarcyBGKdynamics`` (``core/porousDynamics.h``)
evaluates the drag implicitly within each node: with ``G`` the acceleration of
all other forces and ``j`` the momentum of the populations,
``u = (j / rho + G / 2) / (1 + alpha / 2)`` and the Guo collision is done with
the total force ``G - alpha u``. This is stable for every ``alpha`` (an
explicit drag diverges above ``alpha = 2``), gives the exact Darcy velocity
``G / alpha`` in steady uniform flow, and reduces to the Guo dynamics where
``alpha = 0``. Above ``alpha = 2`` the velocity of a node that is suddenly made
dense oscillates in sign while it decays, by the factor
``(1 - alpha/2) / (1 + alpha/2)`` per step; in the limit it acts like a
full-way bounce-back node.

**Clot walls.** A node whose resistance reaches the *wall resistance*
``alpha_wall`` (``<wallResistance>``, default 1000) becomes a bounce-back wall
at the next wall update; until then it is *pending* and keeps the drag (capped
at ``1e9``). Wall updates run every ``<wallUpdateEvery>`` iterations at
iterations with synchronised particles. The block that owns a node decides;
with ``<protectCells>`` (default on) a node in which a cell vertex lies (its
nearest node) stays pending, so that cells are not cut. Converted nodes get
bounce-back dynamics in the bulk and the envelope of every block holding them,
and their populations are left as they are. A clot wall stays a wall when the
solid fraction drops later. ``alpha_wall`` is a modelling choice: it says which
material is so dense that a wall represents it better than a drag. With
``nu = 1.1e-6`` m\ :sup:`2`/s, ``dx = 0.5`` µm and ``dt = 1e-7`` s:

.. list-table::
   :header-rows: 1

   * - ``alpha_wall``
     - Permeability ``nu dt / alpha_wall``
     - Brinkman length ``sqrt(nu_lbm / alpha)``
   * - 2
     - 5.5e-14 m\ :sup:`2`
     - 0.47 nodes
   * - 100
     - 1.1e-15 m\ :sup:`2`
     - 0.066 nodes
   * - 1000 (default)
     - 1.1e-16 m\ :sup:`2`
     - 0.021 nodes
   * - 10000 (largest allowed)
     - 1.1e-17 m\ :sup:`2`
     - 0.0066 nodes

Material less permeable than ``nu dt / alpha_wall`` carries no flow. Measured
permeabilities of fibrin gels and platelet-rich clots span roughly 1e-13 to
1e-18 m\ :sup:`2` (Wufsus et al. 2013). At start-up the log states the
permeability that ``alpha_wall`` corresponds to and, per component, the solid
fraction at which that component alone reaches it.

Permeability laws
-----------------

.. list-table::
   :header-rows: 1
   :widths: 18 42 40

   * - ``<permeabilityLaw>``
     - Permeability
     - Parameters
   * - ``linear``
     - ``1/K = (phi / phi_ref) / K_ref``
     - ``<referencePermeability>`` K_ref [m\ :sup:`2`], ``<referenceSolidFraction>`` phi_ref
   * - ``kozenyCarman``
     - ``K = Psi^2 d^2 (1 - phi)^3 / (C phi^2)`` (packed particles, e.g. platelets; impermeable at phi = 1)
     - ``<diameter>`` d [m]; optional ``<sphericity>`` Psi (1), ``<kozenyConstant>`` C (180, Carman; 150, Ergun, as in Wufsus et al. 2013 eq. 12)
   * - ``davies``
     - ``K = a^2 / (16 phi^1.5 (1 + 56 phi^3))`` (fibrous media, e.g. fibrin; Davies 1952, Wufsus et al. 2013 eq. 5)
     - ``<fibreRadius>`` a [m]
   * - ``impermeable``
     - no resistance below phi_ref, impermeable from it on (the node converts at the next wall update)
     - ``<referenceSolidFraction>`` phi_ref

Wufsus et al. print the Kozeny-Carman form with ``phi^3`` in the denominator;
HemoCell uses the standard ``phi^2``. Cases can add laws of their own by
deriving from ``hemo::PermeabilityLaw``.

Using it
--------

Add a ``<porousMedium>`` section to the configuration (see
:ref:`xml_files:Config.xml`); the lattice then gets the Guo-Darcy dynamics
(``initializeLattice()``, ``initializeLatticeFromFlagMatrix()``, or
``hemo::newFluidDynamics(*cfg)`` in a driver that creates its lattice itself)
and ``initializeCellfield()`` creates the porous medium:

.. code-block:: xml

   <porousMedium>
     <wallResistance> 1e3 </wallResistance>
     <wallUpdateEvery> 20 </wallUpdateEvery>
     <component>
       <name> fibrin </name>
       <permeabilityLaw> davies </permeabilityLaw>
       <fibreRadius> 5e-8 </fibreRadius>
     </component>
   </porousMedium>

.. code-block:: cpp

   hemo::PorousMedium & porous = hemocell.porous();
   const int fibrin = porous.component("fibrin");
   // Solid fraction 0.1 in a box (absolute lattice coordinates), or from a function of the node.
   porous.setSolidFraction(fibrin, plb::Box3D(10, 20, 0, 40, 0, 4), 0.1);
   porous.setSolidFraction(fibrin, [](plint x, plint y, plint z) { return z < 3 ? 0.2 : 0.; });

The solid fractions, the permeability and the clot walls can be written as
fluid output (``OUTPUT_SOLID_FRACTION``, ``OUTPUT_PERMEABILITY``,
``OUTPUT_CLOT_WALL``, see :ref:`reference/outputs:Fluid outputs`). Checkpoints store them and check the
components at restart. Binding platelets deposit solid fraction
(:ref:`binding`), and :ref:`reaction rules <reactions>` change it.

Validation
----------

``tests/validation/porous`` (V1 to V9 of the plan) checks, at ``tau = 1`` and
at the production ``tau = 1.82``:

* uniform drag: the per-step factor and the Darcy velocity ``G / alpha`` to
  1e-10, for ``alpha`` from 1e-3 to 1e4;
* the Brinkman channel (profile ``(G/alpha)(1 - cosh(z/delta)/cosh(h/delta))``):
  L2 error 0.2 % (``tau = 1``) and 4 % (``tau = 1.82``) for a Brinkman length
  of 3 nodes, 0.1 % and 2 % for 6 nodes; the Darcy velocity at the centre is
  exact for every ``alpha``;
* a half-porous, half-free channel against the two-layer solution: flow rate
  0.3 % (``tau = 1``), 4.6 % (``tau = 1.82``);
* slabs of drag nodes just below ``alpha_wall``, of clot walls and of geometry
  walls: clot walls and geometry walls give the same flow bit for bit; the
  drag slabs act like walls shifted into the slab by 0.4 nodes (``tau = 1``)
  or 1.0 node (``tau = 1.82``), so the flow rate of a 20-node channel drops by
  11 % or 26 % when they convert;
* step changes of the resistance up to ``alpha_wall`` and to the cap: stable,
  ``|u|`` never above its value at the step, density within twice the
  water-hammer estimate;
* the same fields with one and with several blocks (and ranks), bit for bit;
  conversion at the first wall update, bounce-back in bulk and envelope, the
  wall-repulsion list as if built from scratch, and restarts with pending
  nodes and clot walls.

The larger errors at ``tau = 1.82`` are those of BGK with bounce-back walls,
whose effective wall position depends on ``tau`` and matters most for
boundary layers of a few nodes. HemoCell keeps BGK for its lower cost; see
:ref:`developer/known_limitations:Numerical and modelling notes`.

Limitations
-----------

* The drag uses BGK: effective permeability near walls and the wall position
  depend on ``tau`` (see Validation and
  :ref:`developer/known_limitations:Numerical and modelling notes`).
* Clot walls are one way; the flow rate jumps when a layer converts.
* Not combined with interior viscosity or load balancing (fatal error and a
  refused balancing step); the fields cover the domain lattice, not a
  pre-inlet.
* Deposition by binding platelets is described in :ref:`binding`, deposition
  driven by agonists in :ref:`reactions`.
