The HemoCell API
================

This page is a task-oriented guide to the ``hemo::HemoCell`` class — the object
you drive from a case's ``main()``. It groups the most commonly used methods by
what you do with them. For full signatures, overloads, and the rest of the C++
API, see the auto-generated :ref:`Doxygen reference
<hemocell_doxygen:HemoCell Doxygen Documentation>`.

A minimal case follows the same skeleton in every example (see
:ref:`Case:Creating your own HemoCell Case` for the full walk-through). The
library's headers import no namespace; the examples start with
``using namespace hemo; using namespace plb; using namespace std;``.

.. code-block:: c++

   HemoCell hemocell(argv[1], argc, argv);   // 1. construct
   hemocell.initializeLattice(management);   // 2. set up the fluid
   hemocell.initializeCellfield();           // 3. set up the cells
   hemocell.addCellType<RbcHighOrderModel>("RBC", RBC_FROM_SPHERE);
   hemocell.setOutputs("RBC", { /* ... */ });
   hemocell.setFluidOutputs({ /* ... */ });
   hemocell.loadParticles();                 // 4. place the cells
   while (hemocell.iter < tmax) {            // 5. run
       hemocell.iterate();
       if (hemocell.iter % tmeas == 0) hemocell.writeOutput();
   }

Construction and lifecycle
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Member
     - Purpose
   * - ``HemoCell(configFile, argc, argv)``
     - Construct the simulation from a ``config.xml``. ``argc``/``argv`` are
       passed through to Palabos for MPI initialisation.
   * - ``HemoCell(configFile, argc, argv, MPIHandle::External)``
     - Same, but for when MPI is initialised outside HemoCell (HemoCell then
       skips ``plbInit``).
   * - ``~HemoCell()``
     - Ends the simulation and resets the process-wide state (``param::``,
       ``global``, the log), so another ``HemoCell`` can be created afterwards.
       Only one may exist at a time.
   * - ``iter``
     - The current iteration counter (read it to drive your main loop).
   * - ``cfg``
     - The parsed configuration; read values with
       ``(*hemocell.cfg)["domain"]["dx"].read<T>()``.

Setting up the fluid
--------------------

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Member
     - Purpose
   * - ``initializeLattice(management[, dynamics])``
     - Create the fluid lattice from a Palabos ``MultiBlockManagement3D``. Call
       after defining any pre-inlets and before ``initializeCellfield()``. The
       optional background dynamics (owned by the lattice afterwards) default
       to ``hemo::newFluidDynamics(*cfg)``.
   * - ``initializeLatticeFromFlagMatrix(management, flagMatrix[, dynamics])``
     - Create the fluid lattice of a voxelised geometry (no pre-inlet):
       bounce-back walls where the flag matrix is 0, no periodicity, fluid at
       rest. Then call ``lattice->initialize()``. Background dynamics as for
       ``initializeLattice()``. The geometry itself comes from
       ``getFlagMatrixFromSTL(*cfg, voxelizedDomain, flagMatrix)``, which reads
       ``<domain><geometry>`` and the related settings (see ``examples/pipeflow``).
   * - ``lattice``
     - The underlying Palabos ``MultiBlockLattice3D`` (set periodicity,
       boundaries, driving force, ... directly on it).
   * - ``latticeEquilibrium(rho, vel)``
     - Initialise every fluid node to a density and velocity (lattice units).
   * - ``setSystemPeriodicity(axis, bool)``
     - Make the whole system periodic along an axis.
   * - ``setSystemPeriodicityLimit(axis, limit)``
     - Number of periodic images of a cell distinguishable along an axis
       (default 100); see :ref:`developer/architecture:Cell IDs and
       periodicity`.

Setting up the cells
--------------------

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Member
     - Purpose
   * - ``initializeCellfield()``
     - Create the cell-fields / particle-field container. Call before adding
       cell types.
   * - ``addCellType<Model>(name, constructType)``
     - Register a cell type with a :ref:`mechanical model
       <reference/mechanical_models:Mechanical (cell) models>` and a
       :ref:`construction method <concepts/cell_model:Building the mesh>`. The
       ``name`` must match the ``name.xml`` / ``name.pos`` files.
   * - ``loadParticles()``
     - Load the initial cell positions from the ``*.pos`` files. Call after all
       cell types, outputs, and periodicity are configured.
   * - ``setInitialMinimumDistanceFromSolid(name, d)``
     - Keep cells at least ``d`` (in **micrometres**) away from solids at
       initialisation: vertices within ``floor(d / dx)`` lattice nodes of a
       solid node are rejected, and cells with rejected vertices are removed.
       Must be called **before** ``loadParticles()``.
   * - ``setPlaceCellsAcrossPeriodicBoundaries(bool)``
     - Also place the cells that cross a periodic boundary (as periodic images
       on both sides); only for ``.pos`` files packed periodically for this
       domain. Off by default: such cells are skipped and counted in the log.
       Call after ``setSystemPeriodicity()``, before ``loadParticles()``.

Controlling cost (time-scale separation)
----------------------------------------

See :ref:`concepts/units_and_scaling:Time-scale separation` for the concept.

.. list-table::
   :header-rows: 1
   :widths: 52 48

   * - Member
     - Purpose
   * - ``setMaterialTimeScaleSeparation(name, n)``
     - Re-evaluate this cell type's mechanical model every ``n`` fluid steps.
   * - ``setParticleVelocityUpdateTimeScaleSeparation(n)``
     - Interpolate fluid velocity to particles every ``n`` fluid steps.
   * - ``setRepulsionTimeScaleSeperation(n)``
     - Update cell–cell repulsion every ``n`` fluid steps.
   * - ``setInteriorViscosityTimeScaleSeperation(n, n_grid)``
     - Update interior viscosity every ``n`` steps, with a full-grid pass every
       ``n_grid`` steps.

Optional physics
----------------

.. list-table::
   :header-rows: 1
   :widths: 48 52

   * - Member
     - Purpose
   * - ``setRepulsion(constant, cutoff)``
     - Enable and parameterise short-range cell–cell repulsion (constant in
       pN, cutoff in micrometres; the force is capped at ``FORCE_LIMIT``). See
       :ref:`advanced_cases/repulsion:Repulsive forces`.
   * - ``enableBoundaryParticles(constant, cutoff, timestep)``
     - Enable repulsion between cells and solid boundaries (same units;
       ``timestep`` in iterations, equal to the cell–cell repulsion interval if
       both are enabled).
   * - ``enableSolidifyMechanics(name)``
     - Let the cells of a type bind (:ref:`binding`): reads the binding
       settings of its material file, including the binding mode
       (``<Binding><mode>``; ``tethered`` needs wall repulsion and a fluid
       envelope of at least 2, see :ref:`concepts/binding:Transient binding`).
       Needs a porous medium and ``<parameters><enableSolidifyMechanics>1``;
       part of every library build.
   * - ``setSolidifyTimeScaleSeperation(n)``
     - Run the binding step every ``n`` iterations: a multiple of the particle
       velocity update interval, which is the default.
   * - ``cellfields->populateBindingSites(&box)``
     - Mark the wall nodes next to fluid in ``box`` (absolute lattice
       coordinates; the whole domain without one) as binding sites. Call it
       after the walls are defined, on all ranks (collective).
   * - ``scalars()``
     - The passive scalars (``hemo::ScalarTransport``) if the configuration
       has ``<scalars>``, from ``initializeCellfield()`` on; fatal error
       otherwise. See :ref:`scalars` and below.
   * - ``porous()``
     - The porous medium (``hemo::PorousMedium``, ``helper/porousMedium.h``)
       if the configuration has ``<porousMedium>``, from
       ``initializeCellfield()`` on; fatal error otherwise. See
       :ref:`porous_medium` and below.

Porous medium
-------------

``hemo::PorousMedium`` (``hemocell.porous()``). Calls marked collective must be
made by all ranks at the same point.

.. list-table::
   :header-rows: 1
   :widths: 48 52

   * - Member
     - Purpose
   * - ``addComponent(name, law, bindsPlatelets)``
     - Add a solid component with a ``hemo::PermeabilityLaw`` (owned
       afterwards; ``LinearPermeability``, ``KozenyCarmanPermeability``,
       ``DaviesPermeability``, ``ImpermeableLaw`` or a case's own). Returns
       its index. Collective. Components of the configuration are added by
       ``initializeCellfield()``; at a restart add the same ones before
       ``loadCheckPoint()``.
   * - ``component(name)``, ``componentName(i)``, ``numberOfComponents()``
     - Look up components (fatal error for unknown names).
   * - ``setSolidFraction(i, box, value)``, ``setSolidFraction(i, function)``
     - Set the solid fraction (0 to 1) of component ``i`` in a box of absolute
       lattice coordinates, or everywhere from ``function(x, y, z)``; then the
       envelopes and the resistance are updated. Collective.
   * - ``solidFraction(i)``, ``clotWall()``
     - The fields (Palabos ``MultiScalarField3D``, same blocks and local
       coordinates as the lattice). After changing them directly call
       ``exchangeEnvelopes()`` (collective) and ``refreshResistance()``.
   * - ``updateWalls()``
     - Convert nodes at or above the wall resistance into clot walls.
       ``iterate()`` calls it every ``wallUpdateEvery()`` iterations; call it
       only when the particle envelopes are synchronised. Collective.
   * - ``convertedNodes()``, ``pendingNodes()``, ``totalSolidVolume(i)``
     - Converted nodes since the start (after a restart: the clot walls of
       the checkpoint and those converted since), nodes the last update left
       pending (all ranks), and the volume of a component [m\ :sup:`3`]
       (collective).
   * - ``boundCells()``, ``depositedSolidVolume()``
     - Cells bound since the start per cell type (index ``ctype``) and the
       solid volume they deposited [m\ :sup:`3`] (all ranks).
   * - ``tetheredCells()``
     - Transient binding: cells tethered at the last binding step per cell
       type (index ``ctype``; all ranks; empty before the first binding
       step, 0 again after a restart until the next one).
   * - ``bindingNodes()``, ``addWallBindingSites(box)``
     - The binding-node flags (1 or 0, same layout as the solid fractions),
       and marking wall binding sites (collective; what
       ``populateBindingSites()`` calls).

Passive scalars
---------------

``hemo::ScalarTransport`` (``hemocell.scalars()``, ``helper/scalarTransport.h``;
see :ref:`scalars`). Calls marked collective must be made by all ranks at the
same point. Concentrations are in mol/m\ :sup:`3` (or any unit), boxes in
absolute lattice coordinates.

.. list-table::
   :header-rows: 1
   :widths: 48 52

   * - Member
     - Purpose
   * - ``addSpecies(name, D, initial, clotWallFactor)``
     - Add a species, D in m\ :sup:`2`/s; returns its index. Collective.
       Species of the configuration are added by ``initializeCellfield()``.
   * - ``species(name)``, ``speciesName(i)``, ``numberOfSpecies()``
     - Look up species (fatal error for unknown names).
   * - ``setBoundary(i, face, type, value)``
     - Condition of a domain face (0 to 5: xNeg ... zPos):
       ``hemo::ScalarBoundary::periodic``, ``dirichlet``, ``zeroGradient``,
       ``noFlux``.
   * - ``addWallFlux(i, box, J, bindingSitesOnly)``
     - A flux J [mol/(m\ :sup:`2` s)] through the faces between the geometry
       walls in the box (or only the binding sites of the porous medium) and
       the scalar domain.
   * - ``addSource(i, box, S)``, ``addFixedRegion(i, box, c)``
     - A volumetric source S [mol/(m\ :sup:`3` s)], and nodes held at c.
   * - ``concentration(i)``, ``setConcentration(i, box, c)``, ``setConcentration(i, function)``
     - The field (Palabos ``MultiScalarField3D``, the blocks and local
       coordinates of the lattice), and setting it (collective). After
       changing the field directly call ``exchangeEnvelopes(i)`` (collective).
   * - ``step()``
     - One update of every species. ``iterate()`` calls it every
       ``stepEvery()`` iterations. Collective.
   * - ``totalAmount(i)``, ``range(i, min, max)``
     - The amount [mol] in fluid and clot-wall nodes, the smallest and
       largest concentration (collective).
   * - ``concentrationChanged(i)``
     - After changing bulk concentrations outside ``step()``: sets the held
       nodes again and exchanges the envelopes (collective).

Reaction rules
--------------

``hemo::ReactionSystem`` (``hemocell.reactions()``, ``helper/reactionRules.h``;
see :ref:`reactions`). Rates are in SI units: concentrations per second
[mol/(m\ :sup:`3` s)], solid fractions per second [1/s].

.. list-table::
   :header-rows: 1
   :widths: 48 52

   * - Member
     - Purpose
   * - ``addRule(rule)``
     - Add a rule (owned afterwards); returns its index. Every rank adds the
       same rules in the same order. Rules of the configuration are added by
       ``initializeCellfield()``.
   * - ``rule(i)``, ``numberOfRules()``
     - The rules (``name()``, ``description(system)``).
   * - ``step()``
     - One reaction step of all rules over all fluid and clot-wall nodes.
       ``iterate()`` calls it every ``stepEvery()`` iterations, after the
       scalar transport. Collective.
   * - ``stepEvery()``, ``setStepEvery(n)``, ``checkTimeStep()``
     - The interval (0 until resolved at the first iteration), and the check
       of the rate constants against it.
   * - ``clampedConcentrations()``, ``clampedSolidFractions()``
     - Clamps since the start, all ranks (collective).

Built-in rules (``hemo::DepositionRule``, ``ReleaseRule``, ``DecayRule``,
``ConversionRule``) take species and component indices, a gate
(``hemo::ReactionGate()``, ``ReactionGate::stepAt(s, threshold)``,
``ReactionGate::hillOf(s, half, n)``) and a window
(``hemo::ShearWindow(min, max)``, 1/s). A rule of a case's own derives from
``hemo::ReactionRule`` (see :ref:`developer/extending:Adding a reaction rule`).

Output and checkpointing
------------------------

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Member
     - Purpose
   * - ``setOutputs(name, {...})``
     - Choose which per-cell fields to write for a cell type. See
       :ref:`reference/outputs:Output fields`.
   * - ``setFluidOutputs({...})``
     - Choose which fluid fields to write.
   * - ``outputInSiUnits``
     - ``true`` (default) writes output in SI units; ``false`` writes lattice
       units.
   * - ``writeOutput()``
     - Write the requested HDF5/CSV output for the current iteration. It does
       not change the simulation state (a body force set before it is kept).
   * - ``saveCheckPoint()`` / ``loadCheckPoint()``
     - Write / restore a full checkpoint (see :ref:`QuickStart:Resuming from a
       checkpoint`).

Running and load balancing
--------------------------

.. list-table::
   :header-rows: 1
   :widths: 42 58

   * - Member
     - Purpose
   * - ``iterate()``
     - Advance the coupled fluid + cells by one fluid time step. If you drive
       the flow with an external force vector, re-apply it after every
       ``iterate()``.
   * - ``checkExitSignals()``
     - Collective. If any rank caught SIGINT, SIGTERM, SIGHUP, SIGQUIT,
       SIGUSR1 or SIGUSR2, all ranks save a checkpoint (unless
       ``checkpointOnExitSignal`` is ``false``) and exit with code 1.
       ``iterate()`` calls it every ``exitSignalCheckInterval`` (default 100)
       iterations, so a scheduler signal such as ``--signal=USR1@300`` leads
       to a final checkpoint.
   * - ``calculateFractionalLoadImbalance()``
     - Return the current fractional load imbalance across processes.
   * - ``doLoadBalance()`` / ``doRestructure()``
     - Rebalance / restructure the domain across processes. See
       :ref:`concepts/parallelism:Load balancing`. Requires a build with
       ParMETIS (``hemocell_parmetis``); without it ``doRestructure()`` only
       prints a warning. Not supported together with a pre-inlet, a porous
       medium or scalars.
