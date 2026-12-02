.. _scalars:

Passive scalars
===============

HemoCell can transport chemical species (agonists such as thrombin or ADP, or
any tracer) with the flow: each species has a concentration per lattice node
that is carried by the fluid velocity, diffuses, and can be fed by sources.
This page describes the equation, the numerical scheme, its limits and how to
use it. The design is in ``doc/plans/thrombus_porosity_scalars_plan.md``
(sections 3.2 and 4.3). :ref:`thrombus_model` shows how the scalars couple
with the other parts of the thrombus model.

The model
---------

For each species

.. code-block:: text

   dc/dt + u . grad c = div(D grad c) + S

with ``c`` the concentration (the solver treats it as an opaque number; the
documentation uses mol/m\ :sup:`3`), ``u`` the velocity of the fluid (in
porous nodes the Darcy velocity), ``D`` the diffusivity [m\ :sup:`2`/s] and
``S`` the sources. Geometry walls are not part of the scalar domain (no flux
through them). Clot walls of the :ref:`porous medium <porous_medium>` are:
they keep their concentration when they convert and the species diffuse
through them with ``D`` times a per-species factor
(``<clotWallDiffusivityFactor>``, default 1; 0 makes them impermeable), but
nothing is advected into or out of them.

The velocity fluctuations caused by the resolved cells advect the scalar; no
"cell-enhanced" diffusivity is added. The scalar passes through cell
membranes, as if they were not there.

Why not a lattice Boltzmann scheme
   Protein and small-molecule diffusivities are of order 1e-11 to
   1e-10 m\ :sup:`2`/s. With ``dx = 0.5`` µm and ``dt = 1e-7`` s, ``D = 5e-11``
   gives ``D dt / dx^2 = 2e-5`` and a grid Peclet number ``u dx / D`` of 500
   at ``u = 0.01`` lattice units. An advection-diffusion lattice would need
   a relaxation time of ``0.5 + 6e-5``, far below what is stable.

Scheme
------

Explicit finite volumes with the lattice nodes as cell centres, run every
``<stepEvery>`` fluid steps (``N_s``) right after the fluid step, with the
time step ``dts = N_s dt``:

* **Advection** with second-order flux-limited face values (Sweby's TVD
  form of the Lax-Wendroff flux): for a face with velocity ``u_f`` and
  Courant number ``nu = |u_f| dts / dx``, the face value is
  ``c_up + psi(r) (1 - nu) (c_down - c_up) / 2`` with ``r`` the ratio of the
  upwind to the central gradient and the limiter ``psi`` (``<limiter>``:
  ``monotonizedCentral``, default, ``vanLeer``, ``superbee``, ``minmod``, or
  ``upwind``, first order). Monotonized central,
  ``psi = max(0, min(2r, (1 + r)/2, 2))``, is the most accurate of them for
  smooth profiles; ``superbee`` keeps peaks better but steepens smooth
  profiles into plateaus.
  Near walls and non-periodic domain faces the face value is first order.
* **Face velocity**: the mean of the velocities of the two nodes, 0 on faces
  that touch a wall node (geometry or clot wall).
* **Advective form**: ``c -= dts / dx * sum_faces u_out (c_f - c)``. A
  uniform concentration stays uniform exactly, although the velocity of a
  fluid with immersed cells is not discretely divergence-free. The price is
  that the total amount is conserved only up to that divergence (see
  Validation).
* **Diffusion** with central differences; the diffusivity of a face is the
  harmonic mean of its nodes' (``D`` in fluid, the clot-wall factor times
  ``D`` in clot walls, 0 in geometry walls), so a slab of clot walls acts as
  a material of its own between the half-way planes.
* **Sources**, after the update: volumetric sources ``S`` [mol/(m\ :sup:`3`
  s)] in a box, wall fluxes ``J`` [mol/(m\ :sup:`2` s)] through the faces
  between wall nodes of a box (or the binding sites of the porous medium) and
  the scalar domain, and regions held at a fixed concentration (where one
  overlaps a Dirichlet face, the face's value holds). :ref:`Reaction rules
  <reactions>` change the concentrations in a step of their own, after the
  transport; the held nodes are set again after it.

Stability (fatal errors with the measured value):

.. code-block:: text

   (|u_x| + |u_y| + |u_z|)_max * N_s <= cflMax     (lattice units; checked at every scalar step)
   D dt / dx^2 * max(1, clotWallFactor) * N_s <= 1/6   (checked at set-up)

``<cflMax>`` defaults to 0.3. For physiological diffusivities the diffusion
bound is far away; the CFL bound limits ``N_s``.

Boundary conditions
   Per domain face and species (``<boundary>``): ``periodic`` (exactly the
   axes on which the lattice is periodic, and the default there),
   ``dirichlet <value>`` (the nodes on the face are held at the value), and
   ``zeroGradient`` or ``noFlux`` (the default on non-periodic faces). In the
   advective form both of the last two leave the nodes on the face unchanged
   by that face, and the scalar leaves with outflowing fluid; they are the
   same condition here.

Using it
--------

Add a ``<scalars>`` section to the configuration (see
:ref:`xml_files:Config.xml`); ``initializeCellfield()`` creates the species:

.. code-block:: xml

   <scalars>
     <stepEvery> 5 </stepEvery>
     <species>
       <name> thrombin </name>
       <diffusivity> 5e-11 </diffusivity>
       <boundary> <xNeg> dirichlet 0 </xNeg> <xPos> zeroGradient </xPos> </boundary>
     </species>
   </scalars>

.. code-block:: cpp

   hemo::ScalarTransport & scalars = hemocell.scalars();
   const int thrombin = scalars.species("thrombin");
   scalars.addWallFlux(thrombin, injuryBox, 1e-9);           // mol/(m^2 s) through the walls in the box
   scalars.addFixedRegion(thrombin, sourceBox, 1e-6);        // held at 1e-6 mol/m^3
   scalars.setConcentration(thrombin, plb::Box3D(...), 0.);  // initial values

``hemocell.setFluidOutputs({..., OUTPUT_SCALARS})`` writes one dataset
``Scalar_<name>`` per species into the fluid files; every output step logs the
total amount and the range of each species. Checkpoints store the
concentrations and check the species at a restart. ``cases/scalar_shear`` and
:ref:`cases/thrombus_example <cases/thrombus_example:Thrombus formation on an injury patch>`
are examples.

Validation
----------

``tests/validation/scalars`` and ``tests/integration/test_scalars.cpp`` (S1
to S9 of the plan, 1 and 2 ranks):

* a uniform concentration stays uniform in pipe flow with cells;
* a Gaussian diffuses with the variance ``sigma0^2 + 2 D t`` (exact for the
  scheme; 4e-5 from the periodic images);
* one pass of a Gaussian (``sigma`` = 4 nodes) through a periodic box at
  Courant number 0.1 keeps 89 % of its peak with ``monotonizedCentral``
  (85 % ``vanLeer``, 93 % ``superbee``, 75 % ``minmod``, 47 % first-order
  upwind), with an L1 error 8 times smaller than upwind (6 to 7 times with
  ``vanLeer`` and ``superbee``); a step stays within its bounds with every
  limiter. TVD limiters clip extrema at every step, so the loss of a peak
  grows as the Courant number falls;
* the Leveque problem (a wall at fixed concentration in shear flow): wall
  flux within 3.6 % of the Leveque solution where the concentration boundary
  layer spans at least 4 nodes (0.6 % at 11 nodes), 16 % at the leading edge
  (2.2 nodes);
* the total amount: constant to round-off without flow; with flow it changes
  by the discrete divergence of the face velocities, e.g. 2e-4 over 400
  steps in a channel with a porous obstacle (whose sharp edge has a large
  discrete divergence) and 1e-8 over 200 steps in pipe flow with cells;
* the same fields on one and four blocks (and ranks) bit for bit, restarts
  that continue exactly on the same and on another decomposition;
* ``N_s`` = 1, 2, 4 converge (first order in the time step); the stability
  checks fire;
* steady fluxes through slabs of clot walls equal the series resistance of
  the faces; geometry walls and clot walls with factor 0 pass nothing; a node
  that converts into a clot wall keeps its amount.

Cost: about 35 ns per node and species and scalar step on one core.

Limitations
-----------

* Explicit: the CFL bound limits ``<stepEvery>``; no implicit diffusion.
* The total amount drifts where the velocity field has a discrete
  divergence (immersed cells, sharp porous interfaces); it is logged.
* Concentration boundary layers thinner than a few nodes (reactive walls,
  leading edges) are not resolved; wall fluxes there depend on the grid.
* The scalar passes through cell membranes.
* Not in a pre-inlet; not with load balancing. Geometry walls are read at the
  first scalar step (walls defined later are not seen).
