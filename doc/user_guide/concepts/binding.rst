.. _binding:

Platelet binding
================

Cells of a type that *binds* (platelets, as a rule) are removed when they
come close to a binding site at a suitable shear rate, and their volume is
deposited as solid fraction of the :ref:`porous medium <porous_medium>`. The
deposit changes the flow (drag, or clot walls if it is dense enough) and can
bind further platelets, so aggregates grow. The design is in
``doc/plans/thrombus_porosity_scalars_plan.md`` (section 3.4); this page
describes the model, its settings and its limits.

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
after the velocity interpolation and before the wall update, a cell binds if
one of its vertices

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

* Binding is immediate and permanent: no activation, adhesion bonds or
  detachment. The deposit is the cell's volume at the step it binds.
* The binding distance is limited by the fluid envelope (two lattice
  spacings); the particle envelope must cover the cells (a cell that no block
  sees complete is removed without a deposit).
* Not in a pre-inlet; not with interior viscosity or load balancing (as the
  porous medium).
* The shear criterion uses the shear rate at a vertex's nearest node, in a
  flow that the cell itself disturbs.
