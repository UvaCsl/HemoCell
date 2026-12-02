.. _thrombus_model:

The thrombus model
==================

The thrombus model adds four parts to HemoCell's fluid and cells:

* a :ref:`porous medium <porous_medium>` for deposited material, such as
  bound platelets or fibrin, with clot walls where it becomes dense;
* :ref:`platelet binding <binding>`, which turns platelets near a binding site
  into such material;
* :ref:`passive scalars <scalars>`, which carry chemical species with the
  flow;
* :ref:`reaction rules <reactions>`, which turn concentrations into deposits
  and deposits into new species.

Every HemoCell library contains all four; the configuration switches them on:
``<porousMedium>``, ``<scalars>``, ``<reactions>``, and, for binding,
``<parameters><enableSolidifyMechanics>`` with
``HemoCell::enableSolidifyMechanics()`` per cell type. A case can use a
subset, as long as binding has a porous medium to deposit into and the
reaction rules have scalars or a porous medium to act on. This page shows
how the parts couple, the order in which an iteration runs them and the
numerical method of each. The pages linked above describe each part in full.
The design and the validation plan are in
``doc/plans/thrombus_porosity_scalars_plan.md``.

How the parts couple
--------------------

.. The figure is an SVG (HTML, ePub) and the same drawing as a PDF (LaTeX);
   after editing the SVG, print it to a PDF of the same page size (880 x 980 px).

.. figure:: ../_static/thrombus-model-coupling.*
   :alt: The six parts of the thrombus model and the data they pass to each other
   :align: center
   :width: 100%
   :target: ../_static/thrombus-model-coupling.svg

   Each box names a part, its source files and its role; the shaded band
   gives its numerical method. Arrows carry the data named on them. The
   parts marked *reads shear rate* use the local shear rate of the fluid
   (``hemo::shearRate()``) as a window.

**Fluid and cells.** The immersed boundary method couples them as without
the thrombus model (:doc:`overview`).
Wall repulsion pushes vertices away from walls and, with
``<repulsionSolidFraction>``, from dense porous nodes.

**Porous medium and fluid.** The solid fractions give every node a
resistance ``alpha``, which the Guo-Darcy dynamics apply as a Darcy drag.
Nodes whose resistance reaches ``<wallResistance>`` become bounce-back clot
walls at the next wall update. The wall update is the only step that changes
the lattice dynamics; the resistance is a field that the dynamics read.

**Binding, porous medium and cells.** The porous medium provides the binding
nodes: binding sites on walls, and nodes dense in components that bind
platelets. In the binding mode ``tethered`` it also provides the anchor nodes
in front of them. Binding reads the vertices of the cells (positions,
velocities, tether marks), applies the adhesion force, removes bound cells and
deposits their volume as solid fraction.

**Fluid and scalars.** The velocity of the fluid step advects the scalars; in
porous nodes this is the Darcy velocity. Clot walls take part in the
diffusion only. Binding sites can be sources of wall fluxes.

**Scalars, reaction rules and porous medium.** A reaction rule reads the
concentrations, the solid fractions and, if it needs it, the shear rate of
one node. It changes the concentrations and the solid fractions of that node.
The reaction step never converts nodes; the next wall update does.

Two feedback loops make a clot grow:

* Bound platelets add solid fraction. It slows and deflects the flow and,
  from ``<bindingSolidFraction>`` on, binds further platelets.
* Deposits release species (release rules), which the scalars carry
  downstream. Deposition rules turn them into material such as fibrin, whose
  resistance grows until its nodes become clot walls. The flow and the cells
  then go around them.

Order within one iteration
--------------------------

``HemoCell::iterate()`` runs the parts in the order below. A step with an
interval runs at the iterations that are multiples of it.
:ref:`developer/architecture:One time step` lists the calls in the code.

#. **Repulsion and adhesion** (``setRepulsionTimeScaleSeperation()``; the
   wall-repulsion interval of ``enableBoundaryParticles()``). Repulsion
   between cells and from walls and dense porous nodes. With transient
   binding also the attraction of vertices to anchors (and the friction).
   Both are capped together at ``FORCE_LIMIT``.
#. **Spread forces** (every iteration). Vertex forces go onto the lattice
   through the IBM kernel.
#. **Collide and stream** (every iteration). BGK collision with Guo forcing
   and the implicit Darcy drag, then streaming.
#. **Scalar transport** (``<scalars><stepEvery>``, ``N_s``). Advection and
   diffusion with the velocity of step 3, then the sources.
#. **Reaction step** (``<reactions><stepEvery>``, ``N_r``; by default
   ``N_s``). Rules change concentrations and solid fractions. The
   resistance, the binding nodes and the repulsion nodes follow at once.
#. **Interpolate and synchronise**
   (``setParticleVelocityUpdateTimeScaleSeparation()``). The fluid velocity
   goes to the vertices. At binding steps with transient binding, the owners
   mark tethered vertices before the envelopes are synchronised.
#. **Bind cells** (``setSolidifyTimeScaleSeperation()``). Flag cells near
   binding nodes (``direct``) or count their arrest (``tethered``). Bound
   cells are removed and their volume deposited.
#. **Wall update** (``<porousMedium><wallUpdateEvery>``). Pending nodes
   become clot walls; the caches and the wall-repulsion list are rebuilt.
#. **Advance vertices** (every iteration). Forward Euler with the last
   interpolated velocity.
#. **Membrane forces** (``setMaterialTimeScaleSeparation()``, per cell type).
   The constitutive model of each cell type.
#. **Clean up and reset.** Broken cells, and particles far outside the block,
   are deleted at velocity-update iterations. The lattice force is cleared
   and ``iter`` is incremented at every iteration.

The binding and wall-update intervals must be multiples of the velocity
update interval (``HemoCell::sanityCheck()``), so steps 7 and 8 always see
synchronised particles. The order has consequences that a case may notice:

* The scalars use the velocity of the same iteration's fluid step. The
  reaction rules see the concentrations after this transport.
* A node that a reaction step (5) or a deposit (7) makes dense keeps its drag
  until the next wall update (8) turns it into a clot wall. That can be the
  same iteration.
* Step 11 clears the lattice force, so a case reapplies a body force after
  every ``iterate()``.

Numerical methods
-----------------

The solver works in lattice units; the configuration gives SI values, which
are converted at set-up (:ref:`concepts/units_and_scaling:Units and scaling`).

.. list-table::
   :header-rows: 1
   :widths: 13 25 37 25

   * - Part
     - Equation
     - Method
     - Step and stability
   * - Fluid
     - ``rho (du/dt + u.grad u) = -grad p + mu lap u + f - (mu/K) u``
     - Lattice Boltzmann, D3Q19, BGK collision, Guo forcing. The drag is
       implicit per node: ``u = (j/rho + G/2) / (1 + alpha/2)``, collision
       with the force ``G - alpha u``.
     - ``dt`` per iteration; ``tau > 0.5`` and ``u_lbm < 0.1``; stable for
       every ``alpha``.
   * - Porous medium
     - ``alpha = nu dt sum_m 1/K_m(phi_m)``
     - Permeability laws ``linear``, ``kozenyCarman``, ``davies`` and
       ``impermeable``. Bounce-back where ``alpha`` reaches the wall
       resistance; nodes that hold a vertex stay pending (``<protectCells>``).
     - ``<wallUpdateEvery>``; the drag of pending nodes is capped at 1e9.
   * - Shear rate
     - ``gamma_dot = sqrt(2 S:S)``
     - ``S`` from the node's non-equilibrium stress, with the correction for
       the Guo force; no finite differences.
     - Node-local, computed when needed.
   * - Passive scalars
     - ``dc/dt + u.grad c = div(D grad c) + S``
     - Explicit finite volumes with the nodes as cell centres. Sweby's TVD
       form of the Lax-Wendroff flux with a limiter (default monotonized
       central), in advective form. Central diffusion with the harmonic mean
       of the nodes' diffusivities on each face.
     - ``dts = N_s dt``; ``(|u_x| + |u_y| + |u_z|)_max N_s <= <cflMax>``
       (0.3), ``D dt / dx^2 N_s <= 1/6``.
   * - Reaction rules
     - ``dc_k/dt``, ``dphi_m/dt`` = sum of the rules of
       ``(c, phi, gamma_dot)``
     - Explicit Euler per node, after the transport (operator splitting).
       Clamps keep ``c >= 0`` and ``sum phi <= <maximumSolidFraction>`` and
       are counted.
     - ``dtr = N_r dt``; ``k dtr <= 1`` for every first-order rate.
   * - Cells
     - Membrane force laws (``CellMechanics``)
     - Immersed boundary method with a 2-point (trilinear) kernel. Vertices
       move by forward Euler, ``x += u dt``.
     - Material and velocity update intervals; forces capped at
       ``FORCE_LIMIT``.
   * - Binding, ``direct``
     - A vertex within ``<bindingDistance>`` of a binding node, at a shear
       rate in the window
     - The owner of the vertex decides. The nodes inside the closed mesh
       (ray casting) get ``<boundSolidFraction>`` of the bound component.
     - Binding interval; ``<bindingDistance>`` at most the fluid envelope.
   * - Binding, ``tethered``
     - ``F = 4 k_t (d/r_t)(1 - d/r_t)`` towards active anchors; friction
       ``-gamma_t w v``
     - Added to the wall repulsion and capped with it. A counter per vertex
       counts the binding steps at which the cell is tethered and slow; at
       ``<arrestTime>`` the cell binds as in ``direct``.
     - ``r_t <= dx``; the friction is explicit,
       ``gamma_t dt / dm N_a n_v <= 0.5``.

Each part's page lists its validation. The ``Thrombus.*`` tests run all parts
together with cells.

Design choices
--------------

**Scalars are not a lattice Boltzmann field.** Protein diffusivities give
``D dt / dx^2`` of order 1e-5. An advection-diffusion lattice would need a
relaxation time just above 0.5, far below what is stable. The scalars
therefore use explicit finite volumes, whose step the CFL bound limits
(:ref:`concepts/scalars:Passive scalars`).

**The drag is implicit; dense material becomes walls.** The implicit drag is
stable for every ``alpha`` and gives the exact Darcy velocity ``G / alpha`` in
uniform flow. Material less permeable than the wall resistance allows becomes
bounce-back walls instead of an ever stiffer drag. The conversion is one way.

**Owners decide.** The block that owns a vertex decides whether it binds and
whether it is tethered; deposits go only into owned nodes. Reaction rules
read a node's own state, and every face of the scalar transport is computed
alike by the two blocks that share it. Results therefore do not depend on
the decomposition beyond round-off, and runs without cells agree bit for bit
(:ref:`concepts/parallelism:Parallelism and performance`).

**BGK, not TRT.** BGK is cheaper, but where bounce-back walls lie depends on
``tau``. At ``tau = 1.82`` the error of a Brinkman channel is 4 %, against
0.2 % at ``tau = 1``. The validations assert at ``tau = 1`` and record
``tau = 1.82``
(:ref:`developer/known_limitations:Numerical and modelling notes`).

Cases and limitations
---------------------

* :ref:`cases/thrombus_example:Thrombus formation on an injury patch` uses
  all four parts on a small domain without red blood cells.
* :ref:`cases/thrombus_channel:Thrombus formation in a channel` adds red
  blood cells and transient binding.
* :ref:`cases/platelet_tethering:Tethered platelets in shear flow` shows
  transient binding alone.

The parameters of these cases are illustrative, not calibrated. The limits of
the model are listed per page and in
:ref:`developer/known_limitations:Thrombus model`.
