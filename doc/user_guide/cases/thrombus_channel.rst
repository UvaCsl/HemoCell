Thrombus formation in a channel
-------------------------------

The case in ``cases/thrombus_channel/`` puts the parts of the thrombus model
together with red blood cells, in a run long enough for a movie. Blood flows
between two parallel walls past an injured patch of the bottom wall.
Platelets sliding along the wall are tethered to the patch by
:ref:`transient binding <concepts/binding:Transient binding>` and bind once
arrested; later platelets are tethered to the deposits of the bound ones.
The patch and the bound platelets produce thrombin (:ref:`passive scalars
<scalars>`), thrombin turns fibrinogen into fibrin monomer, and the monomer
forms fibrin where the shear is low (:ref:`reaction rules <reactions>`). The
densest material of the :ref:`porous medium <porous_medium>` becomes clot
walls.

.. warning::

   The parameters are illustrative, not calibrated. The rate constants, the
   thrombin flux, the tethers and the arrest are chosen so that every stage
   shows within 15 ms of the 45 ms run, which accelerates the biochemistry
   by orders of magnitude compared with clot growth in vivo. The platelets
   start next to the wall, placed by the packing. The case shows how the
   parts work together; it does not predict clot growth.

Set-up
======

The domain is 200 x 60 x 62 lattice nodes (``dx`` = 0.5 µm, ``tau`` = 1,
``dt`` = 3.8e-8 s): a channel 100 µm long (x), 30 µm wide (y) and 30 µm
high (z), periodic in x and y, between bounce-back walls at ``z = 0`` and
``z = 61``. A constant body force drives plane Poiseuille flow with a wall
shear rate of 1000 1/s in plasma (``<parameters><wallShearRate>``, read by
the driver): 7.5 mm/s in the centre and 5 mm/s on average without cells.
As the force stays constant, the flow rate falls as cells and deposits add
resistance, while the wall shear stress does not change.

232 red blood cells (haematocrit 21 %) fill the channel above 4.8 µm; 60
platelets lie in the 4 µm next to the bottom wall upstream of the patch, as
if marginated (``RBC.pos``, ``PLT.pos``, packed with :ref:`packCells
<packcells>`; the commands are in ``README.md``).

.. list-table:: Stages and settings (``config.xml``, ``PLT.xml``)
   :header-rows: 1
   :widths: 22 50 28

   * - Stage
     - Model
     - Settings
   * - Injury
     - The bottom wall under x 58 to 78 µm, y 5 to 25 µm holds binding sites
       (``populateBindingSites()``), and thrombin enters the fluid through it
       (``addWallFlux()``).
     - ``<injury>``, read by the driver; flux 5e-9 mol/(m\ :sup:`2` s)
   * - Tethering
     - The fluid nodes in front of binding nodes are anchors. Vertices within
       0.35 µm of an anchor are attracted (up to 20 pN each); the wall
       repulsion (5 pN, cutoff 0.7 µm) keeps them just outside the anchor
       plane.
     - ``<Binding>`` of ``PLT.xml``, mode ``tethered``; ``<kRep>``,
       ``<BRepCutoff>``
   * - Binding
     - A platelet held with at least 3 vertices and slower than 0.25 mm/s
       for 0.2 ms binds; its volume becomes solid fraction 0.6 of
       ``platelet`` (Kozeny-Carman, ``d`` = 2 µm: resistance 11).
     - ``PLT.xml``
   * - Aggregation
     - Nodes with a solid fraction of at least 0.5 are binding nodes, and
       repel cells as walls do.
     - ``<bindingSolidFraction>``, ``<repulsionSolidFraction>``
   * - Thrombin
     - Enters through the patch and is released by bound platelets
       (0.2 mol/(m\ :sup:`3` s) at solid fraction 1), inhibited at 200 1/s,
       transported (``D`` = 5e-11 m\ :sup:`2`/s).
     - ``<scalars>``, ``<reactions>``
   * - Fibrin monomer
     - Fibrinogen (9e-3 mol/m\ :sup:`3` initially) is converted at up to
       100 1/s through a Hill gate on thrombin (half saturation
       2e-4 mol/m\ :sup:`3`, exponent 2): open in the deposits, nearly closed
       over the bare patch. The monomer decays at 100 1/s.
     - ``conversion``, ``decay``
   * - Fibrin
     - Where the monomer exceeds 2e-4 mol/m\ :sup:`3` and the shear rate is at
       most 200 1/s, fibrin deposits at 2000 1/s up to solid fraction 0.4
       (Davies, fibre radius 25 nm: resistance 1240 at 0.4), consuming
       5e-3 mol/m\ :sup:`3` of monomer per unit solid fraction.
     - ``deposition``
   * - Clot walls
     - A node whose resistance reaches 1000 becomes a bounce-back wall at the
       next wall update: fibrin at 0.4, or a platelet deposit with some
       fibrin.
     - ``<porousMedium>`` defaults

Only platelets lying flat on the wall come within reach of the anchors. The
red blood cells push them against the wall repulsion, and they slide along
the wall at 0.5 to 0.7 mm/s with their lowest vertices 0.1 to 0.2 µm above
the anchor plane. The patch is placed just downstream of a few of them; the
platelets further upstream do not reach it within the run.

The tether range, 0.35 µm, is larger than the ``dx / 2`` that
:ref:`concepts/binding:Choosing the settings` recommends (and
``cases/platelet_tethering`` uses, with platelets placed 0.05 µm above the
anchors). With 0.25 µm the sliding platelets held 1 or 2 of their lowest
vertices at a time, too few to be tethered, and none bound in 4.6 ms; a
smaller repulsion cutoff (0.6 µm) brought them only a few hundredths of a
micrometre closer in a millisecond. With the longer range a held platelet flattens a little
against the wall. The arrest speed, 0.25 mm/s, is half the speed of the
free platelets along the wall.

Running
=======

.. code-block:: bash

   # from the repository root
   cmake --build build --target thrombus_channel --parallel 2
   cd cases/thrombus_channel
   mpirun -n 8 ./thrombus_channel config.xml
   # restart from the last checkpoint (every 50000 steps)
   mpirun -n 8 ./thrombus_channel output/checkpoint/checkpoint.xml

The run covers 45 ms (``<sim><tmax>`` 1200000). On 8 ranks of an Intel
Core Ultra 9 285K it takes about 13 hours (0.036 to 0.040 s per step) and
writes 40 GB of output (32 MB per output step, 1201 steps) and a 405 MB
checkpoint. For a shorter run, lower ``<tmax>`` in ``config.xml``: at
400000 (15 ms, 4 hours), five platelets have bound and the first clot walls
have formed. A restart reads the configuration from
``output/checkpoint/checkpoint.xml``; raise ``<sim><tmax>`` there to continue
the run. A restart writes into the same ``output/`` directory and appends to
``csv/bound_cells.csv`` and to the ``.xmf`` collections.

For quicker runs, ``config_dt1e-7.xml`` takes 2.6 times fewer steps, at the
price of somewhat different results (:ref:`cases/thrombus_channel:Faster
set-up`).

What to expect
==============

A run on 8 ranks gave the results below. It stopped at 15 ms and was
continued from its checkpoint. A run straight through agrees with it to
round-off at first, but differences grow among the cells, so individual
events can come at other times or places.

.. list-table:: Events of the run
   :header-rows: 1
   :widths: 20 80

   * - Time
     - Event
   * - 0.1 ms
     - The first platelet is tethered to the patch.
   * - 2.8 and 3.1 ms
     - The first two platelets bind, at the upstream edge of the patch.
   * - 4.4 ms
     - The first fibrin forms, next to the deposits.
   * - 7.3 ms
     - A third platelet binds, held by the patch and by the deposit of the
       second.
   * - 8.6 ms
     - The first clot wall.
   * - 9.7 ms
     - A fourth platelet binds.
   * - 12.2 ms
     - A platelet is tethered by a deposit alone, on top of the bound ones.
   * - 14.4 ms
     - A fifth platelet binds, held by the patch and by a deposit.
   * - 17.2 and 18.3 ms
     - Two platelets bind on top of the deposits, 3 µm above the wall.
   * - 32.3 ms
     - A platelet binds against the downstream side of the aggregate.
   * - 34.4 ms
     - A platelet binds on top of the aggregate.
   * - 43.5 ms
     - A platelet binds on its own at the downstream end of the patch
       (x 76 µm).

At 15 ms the aggregate is a mound about 3.5 µm long, 13 µm wide and 2.5 µm
high at the upstream edge of the patch. It holds 5 platelets on the wall
(9.2e-18 m\ :sup:`3` of platelet material, solid fraction 0.6),
3.5e-18 m\ :sup:`3` of fibrin and 32 clot wall nodes. At 45.5 ms it is
about 5.5 µm long (x 56.5 to 62 µm), 13.5 µm wide (y 6.5 to 20 µm) and
3.5 µm high, and it holds 9 platelets in two layers; the tenth lies on its
own. There is 1.8e-17 m\ :sup:`3` of platelet material and
2.1e-17 m\ :sup:`3` of fibrin. 351 clot wall nodes (4.4e-17 m\ :sup:`3`)
fill most of the aggregate: platelet deposits where fibrin raised the
resistance, and fibrin at 0.4 between the deposits and the wall.

Fibrin forms only near the deposits. There, thrombin reaches
3.3e-4 mol/m\ :sup:`3` and fibrin monomer 2e-3 mol/m\ :sup:`3`, and
fibrinogen falls to 2.9e-3 mol/m\ :sup:`3` by 45 ms. Over the bare patch,
thrombin stays at about 3e-5 mol/m\ :sup:`3` and monomer below the
deposition threshold of 2e-4 mol/m\ :sup:`3`. The fibrin volume grows
faster as the deposits grow: 1e-19 m\ :sup:`3` at 5.7 ms,
9e-19 m\ :sup:`3` at 9.5 ms and 3.5e-18 m\ :sup:`3` at 15 ms. After that
it grows at a nearly constant 6e-19 m\ :sup:`3` per ms, and the clot walls
by about 10 nodes per ms.

55 of the 60 platelets pass the upstream edge of the patch at least once,
38 of them within its width (y 5 to 25 µm). 27 of these pass with their
centre more than 2.5 µm above the wall. In the first 3 ms the cells slow
the flow to 0.61 of the cell-free channel; the flow then rises slowly to
0.65 to 0.67, and the aggregate leaves no visible trace in it. All 232 red
blood cells remain, and no reaction step was clamped.

At every output the log lists the free platelets and the mean velocity
(``thrombus_channel``); the clot walls, tethered and bound platelets and the
deposited volume (``PorousMedium``); the amount and range of each species
(``Scalars``); and the clamps of the reaction step (``Reactions``).
``csv/bound_cells.csv`` holds the bound and tethered platelets and the
volume of each component over time.

Faster set-up
=============

``config_dt1e-7.xml`` is ``config.xml`` with a time step of 1e-7 s instead
of 3.8e-8 s, so ``tau`` = 1.82 instead of 1 (the time step of most red blood
cell cases of HemoCell). It needs 2.64 times fewer steps for the same
simulated time, and a step costs as much as with ``config.xml``. So the
45.5 ms should take about 5 hours on the 8 ranks above instead of 13 (an
estimate from the cost per step), and 15 ms (150000 steps) about 1.5 hours.
It writes 29 GB of output (911 output steps).

.. code-block:: bash

   mpirun -n 8 ./thrombus_channel config_dt1e-7.xml
   # restart from the last checkpoint (every 35000 steps)
   mpirun -n 8 ./thrombus_channel output_dt1e-7/checkpoint/checkpoint.xml

It differs from ``config.xml`` in:

``<dt>``
   1e-7 s.
``<porousMedium><wallResistance>``
   2640 instead of the default 1000. The resistance of a node per step,
   ``nu dt / K``, grows with ``dt``. 2640 keeps the permeability at which
   nodes become clot walls at 4.2e-17 m\ :sup:`2`, as in ``config.xml``
   (:ref:`porous_medium`). With the default, nodes would become clot walls
   at 2.6 times that permeability, so sooner.
``<sim>``
   The iteration counts of 45.5 ms, an output every 0.05 ms and a
   checkpoint every 3.5 ms.
``<outputDirectory>``
   ``output_dt1e-7``, apart from the output of ``config.xml``.

Everything else is in SI units and converts itself: the driving force, the
tethers and the arrest time, the rates and the diffusivities. The material,
particle and scalar intervals stay as they are. A run with the red blood
cell material updated every 5 steps instead of 20 gave the same results to
four digits and took 22 % longer per step. A checkpoint of one set-up does
not restart the other, because the checkpoint records ``dt``.

A run to 15 ms on 8 ranks was compared with the run of ``config.xml`` above.
It ran stably: no cell was deleted, no value became NaN, no reaction step
was clamped, and all 232 red blood cells remained. The 45.5 ms of this
set-up have not been run. The larger ``tau`` changes the results:

.. list-table:: The two set-ups at 15 ms
   :header-rows: 1
   :widths: 40 30 30

   * -
     - ``config.xml`` (``tau`` = 1)
     - ``config_dt1e-7.xml`` (``tau`` = 1.82)
   * - Mean flow, relative to the cell-free channel
     - 0.65
     - 0.71
   * - Mean area strain of the red blood cells
     - 1.8 %
     - 1.2 %
   * - Bound platelets (times of binding)
     - 5 (2.8, 3.1, 7.3, 9.7, 14.4 ms)
     - 5 (2.7, 3.3, 8.7, 9.3, 12.9 ms)
   * - Thrombin in the domain
     - 1.6e-20 mol
     - 1.6e-20 mol
   * - First fibrin
     - 4.4 ms
     - 4.5 ms
   * - Fibrin
     - 3.4e-18 m\ :sup:`3`
     - 1.7e-18 m\ :sup:`3`
   * - First clot wall; clot wall nodes
     - 8.6 ms; 31
     - 9.4 ms; 16

Higher flow
   The flow is about 10 % faster from the first millisecond on, and the red
   blood cells deform less. Without cells, BGK with bounce-back walls makes
   this 60-node channel only 0.35 % faster at ``tau`` = 1.82, so the
   difference comes with the cells.
Same binding
   The same five platelets bind by 15 ms, at the same places at the
   upstream edge of the patch (within 0.6 µm), at times up to 1.5 ms apart
   (the first two in the other order).
Less fibrin
   Fibrin starts at the same time but grows more slowly: from 7 ms on there
   is 0.4 to 0.5 times as much, and half the clot walls at 15 ms. Fibrin
   deposits only where the shear rate is at most 200 1/s, so it probably
   reacts to the changed flow around the deposits.

These are effects of ``tau``, not of the time step as such. The errors of
BGK near walls and in the porous medium grow with ``tau``, and the
validations of the porous medium hold at ``tau`` = 1 and only record the
errors at 1.82 (*Wall position depends on tau* in
:ref:`developer/known_limitations:Numerical and modelling notes`). Use
``config.xml`` for results and ``config_dt1e-7.xml`` to try out
changes quickly. Compare runs only at the same ``tau``.

A larger time step does not work. At 1.5e-7 s (``tau`` = 2.48), the
platelets tethered at the patch oscillated, moving at 8 to 18 mm/s and
stretched by up to 20 % in area. They never slowed enough to bind, and none
bound in 15 ms. Palabos also warns that the lattice viscosity (0.66) is
outside its stable range.

Making a movie
==============

Open ``output/RBC.xmf``, ``output/PLT.xmf`` and ``output/Fluid.xmf``
(*XDMF Reader* or *Xdmf3 Reader*); each holds every output step. The fluid
fields are cell data, one value per lattice node (see
:ref:`reference/outputs:Fluid outputs`).

Platelets
   ``PLT.xmf`` as a surface, coloured by ``Arrest Count``: 0 for free
   platelets, rising while a platelet is tethered and slow. A platelet
   disappears at the step it binds; its volume shows up in
   ``SolidFraction_platelet``.

Red blood cells
   ``RBC.xmf`` as a surface. The cells hide the wall: a *Clip* by the plane
   y = 15 µm (normal y) shows half the channel with the patch beneath. Cells
   that cross a periodic boundary are drawn whole, partly outside the
   domain.

Patch, deposits and clot walls
   *Threshold* on ``BindingSites`` at 1 shows the patch and the deposits;
   *Threshold* on ``SolidFraction_platelet`` above 0, coloured by
   ``SolidFraction_fibrin``, the platelet deposits and their fibrin;
   *Threshold* on ``SolidFraction_fibrin`` above 0.01 all fibrin;
   *Threshold* on ``ClotWall`` at 1 the clot walls.

Chemistry and flow
   A *Slice* normal to y through the patch, coloured by ``Scalar_thrombin``
   or ``Scalar_fibrinMonomer`` on a log scale, or by ``Velocity``.

*File > Save Animation* writes one image per output step; ``ffmpeg
-framerate 25 -i frame.%04d.png -c:v libx264 -pix_fmt yuv420p movie.mp4``
turns them into a 48 s movie.

Changing the case
=================

* The patch and the thrombin flux are in ``<injury>``. With another
  ``PLT.pos``, place the patch just downstream of platelets lying flat on the
  wall: at 1000 1/s they move about 0.6 µm per millisecond.
* The tethers are in ``<Binding>`` of ``PLT.xml`` (see
  :ref:`concepts/binding:Choosing the settings`), the rates in
  ``<reactions>``, the materials in ``<porousMedium>``. The set-up log states
  every rule, the resistance of each component and the tethers in lattice
  units. A rate constant ``k`` with ``k * stepEvery * dt > 1`` is a fatal
  error; clamps in the log mean the reaction step is too long for the rates.
* At a higher ``<wallShearRate>``, check the CFL bound of the scalars that
  the log states.

Limitations
===========

These apply to the thrombus model as a whole; see also
:ref:`developer/known_limitations:Thrombus model` and the limitations of
:ref:`cases/thrombus_example:Thrombus formation on an injury patch`.

* Bound platelets are removed and become porous material, so the clot does
  not deform, contract or embolise. The tethers are a force law, not bonds.
* The platelets start next to the wall: 45 ms is far too short for
  margination, and the number of platelets reaching the patch is set by the
  packing, not by transport.
* The scalars pass through cell membranes, and the concentration boundary
  layer at the patch is thinner than one node.
* Periodic in x and y: what leaves downstream comes back upstream, as if
  there were a row of injuries 100 µm apart.
