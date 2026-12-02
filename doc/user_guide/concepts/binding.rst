.. _binding:

Platelet binding
================

Cells of a type that *binds* (platelets, as a rule) are removed when they
come close to a binding site at a suitable shear rate, and their volume is
deposited as solid fraction of the :ref:`porous medium <porous_medium>`. The
deposit changes the flow (drag, or clot walls if it is dense enough) and can
bind further platelets, so aggregates grow. In the binding mode ``tethered``
(:ref:`concepts/binding:Transient binding`) a cell is first held near the
binding site and binds only once it has been arrested there. The design is in
``doc/plans/thrombus_porosity_scalars_plan.md`` (sections 3.4 and 3.6); this
page describes the model, its settings and its limits. :ref:`thrombus_model`
shows how binding couples with the other parts of the thrombus model.

The model
---------

**Binding nodes** are

* wall nodes next to fluid that the case marks as binding sites with
  ``hemocell.cellfields->populateBindingSites(&box)`` (a box in absolute
  lattice coordinates; without a box the whole domain), and
* nodes in which the solid fraction of the components with
  ``<bindsPlatelets>1`` adds up to at least ``<bindingSolidFraction>``
  (``<porousMedium>``; without it deposited material does not bind).

**Binding step.** Every ``setSolidifyTimeScaleSeperation()`` iterations (by
default, and always a multiple of, the particle velocity update interval),
after the velocity interpolation and before the wall update, a cell of the
binding mode ``direct`` (the default) binds if one of its vertices

* lies within ``<bindingDistance>`` of a binding node, and
* sits at a shear rate within ``<shearThreshold>`` to ``<shearMax>``: the
  local shear rate ``hemo::shearRate()`` [1/s] of the vertex's nearest node.

A bound cell is removed. The nodes inside it (the default
``CellMechanics::bindingMechanics()``: ray casting through its closed mesh),
or the node nearest its centroid if it encloses none, each get
``<boundSolidFraction>`` of the component ``<boundComponent>`` (at most up to
a solid fraction of 1). The resistance, the binding nodes and the
wall-repulsion list follow at once; the wall update converts the nodes into
clot walls if their resistance reaches ``<wallResistance>``.

**Parallel.** The block that owns a vertex decides whether it binds, the flag
is copied to every block that holds the vertex, and each block deposits the
inner nodes of the complete cell into the nodes it owns and removes every
particle of the cell. The result does not depend on the block decomposition
or the number of ranks, also for cells across block and periodic boundaries
(tested). A step in which nothing binds costs a search around the binding
nodes and one reduction.

**The former solidification.** An ``impermeable`` component with
``<bindsPlatelets>1``, a ``<bindingSolidFraction>`` up to the deposited
fraction and ``<boundSolidFraction>1`` reproduce it: bound platelets become
walls at the next wall update and bind further platelets. The cases
``cases/solidify_example``, ``cases/fc_solidified_stenosis`` and
``cases/scalar_shear`` are set up this way. In :ref:`cases/thrombus_example:Thrombus formation on an injury patch`
(``cases/thrombus_example``) the deposit is permeable and becomes clot walls
only where fibrin forms.

Settings
--------

In the cell's material file (``<MaterialModel>``; see
:ref:`xml_files:CELL.xml and CELL.pos`):

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Element
     - Meaning
   * - ``<bindingDistance>``
     - Distance from a binding node within which a vertex binds
       [micrometre]; required, positive and at most the fluid envelope
       (``<fluidEnvelope>`` lattice spacings, 1 µm at ``dx`` = 0.5 µm), within
       which a block sees the binding nodes of its neighbours. The former
       ``<distanceThreshold>`` (lattice spacings) is read with a warning.
   * - ``<shearThreshold>``, ``<shearMax>``
     - The shear-rate window [1/s]; defaults 0 and unbounded.
   * - ``<boundSolidFraction>``
     - Solid fraction deposited per covered node (0 to 1, default 1).
   * - ``<boundComponent>``
     - The porous component that receives it (default ``platelet``).

In the configuration: ``<parameters><enableSolidifyMechanics>1`` (without it
no binding step runs) and, in ``<porousMedium>``, ``<bindingSolidFraction>``,
``<repulsionSolidFraction>`` and per component ``<bindsPlatelets>`` (see
:ref:`xml_files:Config.xml`). A case enables binding per cell type:

.. code-block:: xml

   <porousMedium>
     <bindingSolidFraction> 0.5 </bindingSolidFraction>
     <component>
       <name> platelet </name>
       <permeabilityLaw> impermeable </permeabilityLaw>
       <referenceSolidFraction> 1 </referenceSolidFraction>
       <bindsPlatelets> 1 </bindsPlatelets>
     </component>
   </porousMedium>

.. code-block:: cpp

   hemocell.addCellType<PltSimpleModel>("PLT", ELLIPSOID_FROM_SPHERE);
   hemocell.enableSolidifyMechanics("PLT");    // reads the binding settings of PLT.xml
   Box3D bottom(0, nx - 1, 0, ny - 1, 0, 0);
   hemocell.cellfields->populateBindingSites(&bottom); // collective, after the walls exist

Cells near deposits
-------------------

With ``<repulsionSolidFraction>``, nodes whose total solid fraction reaches it
join the wall-repulsion list of ``enableBoundaryParticles()`` and repel cell
vertices exactly as walls at the same nodes would. The repulsion is short
(adjacent nodes) and capped, so it complements the drag rather than replacing
it: dense material deflects the flow, and with it the cells, as no-slip walls
do. In a test a red blood cell carried against a deposit of resistance 50
stops within the repulsion cutoff; in very permeable material (resistance
0.01) it enters 1.8 lattice spacings deep with or without the repulsion.
Choose ``<repulsionSolidFraction>`` where the resistance is at least about 1.

Nodes that turn into clot walls while a vertex is in them stay pending with
``<protectCells>`` (default). Without it the wall update converts them, and
the cell, which then has a vertex in a wall, is deleted at the same step
(reported with ``<verbose><cellsDeletedInfo>1``).

Counters and output
-------------------

* ``csv/bound_cells.csv`` (every ``writeOutput()``): iteration, time [s],
  cells bound since the start per cell type (``bound_<type>``), the
  deposited solid volume [m\ :sup:`3`] and the solid volume of every
  component (``volume_<component>``).
* The log line of the porous medium at every output: converted, pending and
  bound cells and the deposited volume.
* Fluid outputs ``OUTPUT_BINDING_SITES`` (binding nodes), ``OUTPUT_SOLID_FRACTION``
  and ``OUTPUT_CLOT_WALL`` (see :ref:`reference/outputs:Fluid outputs`).
* Checkpoints store the binding sites, the solid fractions and the counters.

Limitations
-----------

* Binding is permanent: no activation or detachment. In the mode ``direct``
  it is immediate; the mode ``tethered`` holds the cell first, with a force
  law, not with individual bonds (see below). The deposit is the cell's
  volume at the step it binds.
* The binding distance is limited by the fluid envelope (two lattice
  spacings); the particle envelope must cover the cells (a cell that no block
  sees complete is removed without a deposit).
* Not in a pre-inlet; not with interior viscosity or load balancing (as the
  porous medium).
* The shear criterion uses the shear rate at a vertex's nearest node, in a
  flow that the cell itself disturbs.

Transient binding
-----------------

In the binding mode ``tethered`` (``<Binding><mode> tethered </mode>`` in the
cell's material file) a cell is not bound when it comes near a binding node.
It is first held by tethers to the surface, which pull it towards the
surface, may slow it down and let it move along. Once it has been tethered
and slow for an arrest time, it binds as in the mode ``direct`` (the same
deposit). The model is deterministic and has no bond objects: an attraction
to *anchor nodes* and an optional friction stand for the bonds
(``doc/plans/thrombus_porosity_scalars_plan.md``, section 3.6, decision D10).

**Anchor nodes** are the fluid nodes (not walls, not binding nodes) that have
a binding node among their six face neighbours: next to a binding wall the
plane of nodes one lattice spacing in front of it, half a spacing outside the
bounce-back surface. A vertex is never pulled further towards the wall than
an anchor, so it is not pulled into a wall node (which would delete its
cell). The anchors follow the binding nodes: around a deposit that binds
platelets there are anchors as well. An anchor is *active* for a cell type
when the shear rate at its node (``hemo::shearRate()``) lies in the type's
window ``<tetherShearMin>`` to ``<tetherShearMax>`` (by default all anchors
are active).

**Attraction.** A vertex at distance ``d`` from an active anchor, with
``d`` below the tether range ``r_t`` (``<tetherRange>``), is pulled towards
it by

.. math::

   F_\mathrm{att}(d) = 4 k_t \frac{d}{r_t}\left(1 - \frac{d}{r_t}\right),

summed over the anchors in range. It is 0 at the anchor and at ``r_t`` and
reaches ``k_t`` (``<tetherForce>``) at ``r_t / 2``; the work to pull a vertex
out of the well is ``2/3 k_t r_t`` (the log states it in ``kBT``). The
neighbour search visits the nodes next to an anchor, so ``r_t`` is at most
one lattice spacing.

**Friction.** With ``<tetherFriction>`` ``gamma_t`` > 0, a vertex in range of
an active anchor also feels ``-gamma_t w v``, ``v`` its velocity (the binding
surfaces are at rest) and ``w = 1 - d / r_t`` for its nearest active anchor.
It stands for the mean effect of bonds that form, are stretched and break: a
population of ``N_b`` bound bonds of stiffness ``kappa`` and unstressed
lifetime ``1 / k_0``, dragged at a speed ``v`` below ``k_0 F_b / kappa``
(``F_b`` the force scale of the bond's rupture), resists with
``N_b kappa v / k_0`` (Schwarz and Safran, Rev. Mod. Phys. 85, 1327, 2013,
eq. 35; Sabass and Schwarz, J. Phys. Condens. Matter 22, 194112, 2010;
Tawada and Sekimoto, J. Theor. Biol. 150, 193, 1991), so ``gamma_t``
corresponds to ``N_b kappa / k_0`` per vertex. The friction uses the
velocity of the last update and is held until the next one, which makes it
explicit: it is stable for ``gamma dt / dm * N_a * n_v <= 0.5`` (``N_a`` the
adhesion update interval, ``n_v`` the vertices per lattice node estimated
from the mesh), checked at set-up. At ``dx`` = 0.5 µm and ``tau`` = 1 that is
about 1.4e-3 pN s/µm for a platelet, a small fraction of the drag of the
fluid on a vertex: within the bound the friction changes the speed of a
platelet by a few per cent at most (measured, see *Choosing the settings*).

**Storage and cap.** Attraction and friction are added to the repulsion force
of the vertex (``OUTPUT_FORCE_REPULSION`` shows them together) at every
wall-repulsion update and capped together with the repulsion at
``FORCE_LIMIT``. Transient binding therefore needs wall repulsion
(``enableBoundaryParticles()``; fatal otherwise) and uses its update
interval. Wall repulsion keeps acting: a vertex above an anchor rests where
attraction and repulsion balance, a little outside the anchor plane.

**Arrest.** At every binding step the block that owns a vertex marks it
*tethered* if it lies within ``r_t`` of an active anchor; the marks travel
with the particles. Then every block that holds the complete cell counts its
tethered vertices and averages the velocity of its vertices. The cell is
tethered with at least ``<minTetheredVertices>`` tethered vertices and slow
if the magnitude of the mean vertex velocity is below ``<arrestSpeed>``. A
counter in every vertex (``OUTPUT_ARREST_COUNT``) is increased at each
binding step at which the cell is tethered and slow, and set to 0 otherwise.
When it reaches ``arrestTime / (binding interval dt)`` (rounded up, at least
1, at most 65535; stated in the log) the cell binds. All blocks that hold the
cell decide alike, from the same numbers in the same order, so the result
does not depend on the decomposition. Counters and marks are stored in the
particle record (no change of its size); checkpoints keep them.

**What it represents.** Capture near a binding surface, pinning at low shear
rates, motion along the surface at high ones, and arrest followed by the
deposit. It does not represent individual bonds that form and break
(stop-and-go motion), a memory of where a bond formed, force-dependent
rupture (catch or slip bonds), activation, or lubrication between cell and
wall, which is not resolved at this grid spacing: the speed along the wall
depends on the stand-off that ``k_t`` and the repulsion set. Translocation
in vivo lasts seconds; a case that covers milliseconds has to scale
``<arrestSpeed>`` and ``<arrestTime>`` and say so.

Settings of the mode ``tethered``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In ``<MaterialModel>``, next to ``<boundSolidFraction>`` and
``<boundComponent>`` (``<bindingDistance>``, ``<shearThreshold>`` and
``<shearMax>`` are not used in this mode):

.. code-block:: xml

   <Binding>
     <mode> tethered </mode>                <!-- direct (default) or tethered -->
     <tetherForce> 20 </tetherForce>        <!-- k_t [pN], >= 0 -->
     <tetherRange> 0.25 </tetherRange>      <!-- r_t [um], in (0, dx] -->
     <tetherFriction> 0 </tetherFriction>   <!-- gamma_t [pN s/um], default 0 -->
     <tetherShearMin> 0 </tetherShearMin>   <!-- [1/s], default 0 -->
     <tetherShearMax> 1e9 </tetherShearMax> <!-- [1/s], default unbounded -->
     <minTetheredVertices> 3 </minTetheredVertices>
     <arrestSpeed> 5e-4 </arrestSpeed>      <!-- [m/s], >= 0; 0: never arrested -->
     <arrestTime> 2e-4 </arrestTime>        <!-- [s], >= 0 -->
   </Binding>

The numbers are those of ``cases/platelet_tethering`` and illustrative, not
calibrated. Required are ``<tetherForce>``, ``<tetherRange>``,
``<arrestSpeed>`` and ``<arrestTime>``; unknown elements of ``<Binding>`` are
fatal. The fluid envelope must be at least 2.

Choosing the settings
^^^^^^^^^^^^^^^^^^^^^

Measured in the tests (``tests/integration/test_tethering.cpp``,
``tests/validation/tethering``): a platelet of the test material
(``tests/validation/pipeflow/PLT.xml``) on a binding wall, ``dx`` = 0.5 µm,
``tau`` = 1, wall repulsion 5 pN with a cutoff of 0.7 µm, ``k_t`` = 20 pN,
``r_t`` = 0.25 µm.

* Keep ``r_t`` at about ``dx / 2``. Wall repulsion acts only on vertices whose
  nearest node is next to a wall node, i.e. up to 1.5 lattice spacings from
  the wall nodes; with a larger ``r_t`` vertices further out are pulled in
  without counter-force and the cell flattens against the wall. With a
  smaller one the repulsion lifts the cell out of range before it is held.
  Platelets that arrive with the flow ride higher than a platelet placed on
  the wall: in ``cases/thrombus_channel`` red blood cells push them against
  the repulsion (cutoff 0.7 µm), and their lowest vertices slide 0.1 to
  0.2 µm above the anchor plane. With ``r_t`` = 0.25 µm they held 1 or 2
  vertices at a time and were not tethered; the case uses 0.35 µm, and a
  held platelet flattens a little.
* Scale ``<arrestSpeed>`` with the speed of free cells along the wall, which
  is proportional to the shear rate: below it, and above the speed of a held
  cell.
* ``k_t`` has to exceed the repulsion at the anchor plane (``k_rep r_c / dx``
  in force units) to hold vertices. With the values above the near side of a
  platelet rests about 0.05 lattice spacings above the anchors, about 10 of
  its vertices tethered.
* The platelet is pinned (no motion downstream) at 300 to 500 1/s; between
  about 700 and 3000 1/s it creeps while it tilts over its tethered vertices
  and slows down; at 4000 1/s it moves along the wall at 50 % (along a
  lattice axis) to 75 % (along the diagonal) of its speed without adhesion,
  holding 5 to 11 vertices that change as it moves.
* Friction up to its stability bound changes that speed by about 1 %: it
  does not slow platelets noticeably (see :ref:`developer/known_limitations:Thrombus model`).
* The shear rate at an anchor under a tethered cell is raised by the cell's
  own adhesion forces (point forces in the fluid): about 10\ :sup:`4` 1/s
  under a platelet at rest with ``k_t`` = 20 pN. The tether window therefore
  selects where capture begins, not whether a held cell stays held; a window
  that ends below these values can release and recapture a cell.

Output
^^^^^^

* ``OUTPUT_ARREST_COUNT`` (cell output): the counter of every vertex.
* ``OUTPUT_FORCE_REPULSION``: wall repulsion and adhesion together.
* ``csv/bound_cells.csv``: a column ``tethered_<type>`` per tethering type,
  the cells tethered at the last binding step; the same in the log line of
  the porous medium.

:ref:`cases/platelet_tethering:Tethered platelets in shear flow`
(``cases/platelet_tethering``) shows a platelet that is held, slows down and
binds next to one that moves on;
:ref:`cases/thrombus_channel:Thrombus formation in a channel`
(``cases/thrombus_channel``) tethers platelets among red blood cells to a
patch and to the deposits of bound platelets.
