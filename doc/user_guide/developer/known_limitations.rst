Known limitations
=================

Behaviour that is known to be incomplete, untested or surprising. Check this
list before relying on a feature in production, and update it when you fix or
discover something.

Features with restrictions
--------------------------

Load balancing
   ``doLoadBalance()``/``doRestructure()`` need the ParMETIS build
   (``hemocell_parmetis``), which currently does not compile: the
   per-block timers it reads were dropped from the Palabos patch. Without
   ParMETIS, ``doRestructure()`` only prints a warning. It is not supported
   together with a pre-inlet, a porous medium or scalars, and has not
   been tested since its fixes.

Lees-Edwards boundary condition
   Only correct when the blocks on both sides of the shearing (z) boundary are
   on the same rank: the shear offset is applied only to particles copied
   locally, and the population buffers are per rank.

Pre-inlet
   Only the ``Xpos`` direction has been tested. The pre-inlet needs at least two
   ranks.

Binding
   Permanent; immediate in the mode ``direct``, after an arrest in the mode
   ``tethered``; the binding distance is at most the fluid envelope; needs a
   porous medium (see :ref:`binding`). The deposit does not depend on the
   decomposition (tested on one and two ranks across block and periodic
   boundaries).

Transient binding
   Needs wall repulsion and a fluid envelope of at least 2; the tether range
   is at most one lattice spacing. See *Thrombus model* below.

Interior viscosity
   Compiled only into ``hemocell_interior_viscosity``; not covered by the test
   suite.

Porous medium
   Not combined with interior viscosity (fatal error at set-up: interior
   viscosity resets the dynamics of nodes inside cells) or load balancing; its
   fields cover the domain lattice, not a pre-inlet. Clot walls stay walls.
   Near walls its accuracy depends on ``tau``, see *Wall position depends on
   tau* below and :ref:`porous_medium`.

Passive scalars
   Explicit (the CFL bound limits the step interval); the total amount drifts
   by the discrete divergence of the face velocities (cells, sharp porous
   interfaces), and is logged; concentration boundary layers thinner than a
   few nodes are not resolved; the scalars pass through membranes; not in a
   pre-inlet or with load balancing (see :ref:`scalars`).

Reaction rules
   Explicit Euler with a fixed step (stiff rates need a short interval);
   negative values and solid fractions beyond their bound are clamped, which
   does not conserve amounts (the clamps are counted and logged); rules see
   only their node; the clamp counters start from 0 at a restart (see
   :ref:`reactions`).

``cases/``
   Research cases, some experimental or incompletely validated. Validate before
   treating them as reference behaviour.

Thrombus model
--------------

What the combination of :ref:`binding`, the :ref:`porous medium
<porous_medium>`, the :ref:`scalars <scalars>` and the :ref:`reaction rules
<reactions>` does not represent, or represents only approximately
(``cases/thrombus_example`` shows them together):

Clot mechanics
   Bound platelets are removed and their volume becomes porous material. The
   clot does not deform, contract, detach or embolise, and does not carry
   load.

Binding
   Permanent: no activation or detachment, and binding does not depend on
   agonist concentrations (ADP, thrombin). A rule can make material bind
   platelets only through ``<bindsPlatelets>``.

Transient binding
   A force law, not bonds: no stop-and-go motion from individual bonds, no
   memory of where a bond formed, no force-dependent rupture (catch or slip
   bonds); lubrication between cell and wall is not resolved, so the speed
   along the wall depends on the stand-off that the tether force and the
   wall repulsion set. The anchors form a grid of spacing ``dx``: pinning and
   sliding depend on the direction of the flow relative to the lattice (at
   4000 1/s a platelet moves at 50 % of its free speed along a lattice axis,
   at 75 % along the diagonal). The friction is explicit; its stability
   bound (about 1.4e-3 pN s/µm for a platelet at ``dx`` = 0.5 µm,
   ``tau`` = 1, updated every step) leaves it at about 1 % of the attraction,
   and within it the speed of a platelet changes by about 1 % (it even rose
   slightly in the test), so the friction does not represent strong bond
   friction; an implicit treatment would be needed for that. The shear rate
   of an anchor under a held cell includes the flow driven by the cell's own
   adhesion forces (about 10\ :sup:`4` 1/s under a platelet at rest with
   20 pN), so a tether window that ends below such values releases and
   recaptures cells. The arrest uses the mean vertex velocity, which a
   rocking cell can push above ``<arrestSpeed>`` now and then, which resets
   the counter.

Time scales
   Clot growth takes seconds to minutes; a cell-resolved run covers
   milliseconds. To see growth, a case must accelerate the biochemistry
   (rates, fluxes), and its results then show mechanisms, not time courses.

Scalars at cells and walls
   The scalars pass through cell membranes. At reactive walls the
   concentration boundary layer is usually thinner than ``dx`` (at
   ``D`` = 5e-11 m\ :sup:`2`/s a species diffuses about 0.4 µm in 1.5 ms), so
   the wall mass transfer depends on the grid.

Clot geometry
   The clot surface is a staircase of lattice nodes. Material less permeable
   than ``nu dt / alpha_wall`` (``<wallResistance>``) carries no flow, and a
   clot wall does not turn back into fluid. The flow rate jumps when a layer
   of drag nodes converts: a slab just below ``alpha_wall`` acts like a wall
   about 0.4 nodes (``tau`` = 1) or 1.0 node (``tau`` = 1.82) deeper than the
   clot wall it becomes, which changes the flow rate of a 20-node gap by 11 %
   or 26 % (V4 in ``tests/validation/porous``).

Collision model
   BGK with bounce-back walls: near walls and at the contrast between drag
   nodes and walls the errors grow with ``tau`` (V2, V4; see *Wall position
   depends on tau* below). Prefer ``tau`` near 1.

Not combined with
   Interior viscosity, load balancing, pre-inlets (the fields cover the
   domain lattice only).

Numerical and modelling notes
-----------------------------

Wall position depends on tau
   HemoCell uses BGK collision with half-way bounce-back walls. Bounce-back
   puts the no-slip plane half-way between a wall node and its fluid
   neighbour only at ``tau = 1/2 + sqrt(3)/4`` (about 0.93); otherwise the
   effective wall is shifted, by an amount that grows with
   ``16 tau^2 - 16 tau + 1`` (1 at ``tau = 1``, 25 at ``tau = 1.82``, the
   ``tau`` of ``dx = 0.5`` µm, ``dt = 1e-7`` s with plasma viscosity). For
   body-force-driven flow between plane walls with ``H`` fluid nodes the flow
   rate comes out too high by about ``(16 tau^2 - 16 tau + 1) / (2 H^2)``
   (measured: 0.50, 0.13, 0.03 % at ``tau = 1`` and 12, 3.1, 0.8 % at
   ``tau = 1.82`` for ``H`` = 10, 20, 40; each wall about 0.2, 0.1, 0.05 nodes
   further out at 1.82). Narrow gaps (a few micrometres at ``dx = 0.5`` µm),
   stenoses and cells close to walls are affected most; curved walls are also
   staircased.

   The porous medium adds to it: near a wall, and at the contrast between drag
   nodes and walls, its errors grow with ``tau`` in the same way. At
   ``tau = 1.82`` the Brinkman profile with a 3-node boundary layer is 4 % off
   (0.2 % at ``tau = 1``), and a slab of drag nodes just below the wall
   resistance acts like a wall about one node deeper than the clot wall it
   converts into (0.4 nodes at ``tau = 1``), so the flow rate of a 20-node gap
   drops by about a quarter (11 %) at the conversion
   (``tests/validation/porous``, V2 to V4).

   A two-relaxation-time (TRT) collision with the "magic" parameter 3/16 would
   make the wall position independent of ``tau``; HemoCell keeps BGK for its
   lower cost (decision of 2026-11-29). To limit the error, choose ``dt`` so
   that ``tau`` stays near 1, resolve narrow gaps with more nodes, and compare
   flow rates between runs only at the same ``tau``.

Repulsion
   The force is ``k * r_c / d`` along the line between two vertices of
   different cells (or a vertex and a wall node) for ``d < r_c``; ``k`` is
   given in pN and ``r_c`` in micrometres. The repulsion force per vertex is
   capped at ``FORCE_LIMIT``, separately from the membrane force, so the total
   force of a vertex can reach twice the limit. The neighbour search covers
   adjacent lattice nodes only, so cutoffs above one lattice spacing are only
   partially effective (a warning is printed). The shipped configurations use
   ``kRep = 5`` pN, a low value chosen to have an effect, not a validated one.
   Particle and wall repulsion must use the same update interval.

   Wall repulsion depends slightly on the block decomposition. Every block
   computes the repulsion of the envelope copies of vertices itself, from the
   wall nodes it lists, and the copies' forces are spread into its nodes. A
   platelet resting on a wall across a block boundary in y moved by 2e-5 to
   5e-5 of the domain size differently than on one block after 1000 to 2500
   steps; without wall repulsion, or across a block boundary in x, the runs
   agree to round-off (found with ``Tethering.SameRunOnEveryDecomposition``).
   Most of it comes from the outermost envelope layer on the upper sides of a
   block, which ``populateBoundaryParticles()`` does not list: listing it
   reduced the difference twentyfold in that test (not changed yet).

Bending torque
   The bending force of a vertex acts along its patch normal and is balanced by
   equal shares on its neighbours: the net force of every model is zero, but
   the bending term is not torque-free. For a mildly deformed cell the net
   torque of all membrane forces is 1.5e-5 to 3e-5 of the sum of
   ``|r| |F|`` (``tests/integration/test_mechanics.cpp``); it can spin cells
   slightly.

Force cap
   ``FORCE_LIMIT`` (default 50 pN per vertex) caps the membrane force spread to
   the fluid; a quarter of it caps the membrane-viscosity force per edge. Capping
   keeps runs stable but changes the physics when it is active (a warning is
   printed at start-up).

Cells across a periodic boundary at load
   By default, a cell of a ``.pos`` file whose surface crosses a periodic
   boundary is not placed; the log counts such cells. With
   ``setPlaceCellsAcrossPeriodicBoundaries(true)`` they are placed as periodic
   images, which is correct only for ``.pos`` files packed periodically for
   this domain: the shipped ``.pos`` files were packed for other box sizes (the
   pipeflow test file for 67 um in x, its domain is 51.5 um), and their cells at
   opposite ends would overlap.

Broken cells
   A cell that loses a vertex (it enters a wall node or leaves the domain, or
   its force is not finite) is deleted as a whole at the next particle update
   and not re-inserted; ``<verbose><cellsDeletedInfo>`` prints each deletion.

Time-scale separation
   Output shows the total force from the last material update but evaluates
   force components for the current shape; with separations > 1 the components
   need not add up to the total.

Initial placement
   ``setInitialMinimumDistanceFromSolid()`` rejects vertices within
   ``floor(d / dx)`` lattice nodes of a wall; distances below one lattice
   spacing have no effect. A cell is dropped as a whole when one of its
   vertices is rejected, lies outside the domain or across a periodic boundary
   (images are not placed); ``loadParticles()`` logs how many cells of each
   type were placed. A missing ``<name>.pos`` file is a fatal error; a file
   containing ``0`` means no cells of that type.

Software constraints
--------------------

* One ``HemoCell`` object at a time per process (process-wide state, reset
  when the object is destroyed).
* Library code is C++11; the test runner is C++17.
* Output is written as one HDF5 file per atomic block and output step; very
  large runs produce many small files. Most datasets are single precision.
* Restarts need the same case code and cell types; the number of ranks may
  change. Continuing from a restart agrees with continuing the original run
  to round-off, not bit for bit: the particles come back in another storage
  order, which changes the summation order of force spreading.
* The lattice communicates one envelope layer after ``initializeCellfield()``
  (``changeEnvelopeWidth(1)``), so wall dynamics defined or made periodic after
  it reach the first envelope layer only; the second keeps the background
  dynamics. It does not affect the fluid of the bulk, but IBM kernels that
  reach the second layer see such a wall node as fluid. Clot walls are set on
  both layers.
