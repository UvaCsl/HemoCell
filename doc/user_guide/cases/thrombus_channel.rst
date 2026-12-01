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
   shows within 15 ms of simulated time, which accelerates the biochemistry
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

On 8 ranks of an Intel Core Ultra 9 285K the run takes 4 hours (0.036 s
per step). It writes 13 GB of output (32 MB per output step) and a 405 MB
checkpoint. A restart reads the configuration from
``output/checkpoint/checkpoint.xml``; raise ``<sim><tmax>`` there to continue
the run.

What to expect
==============

A run with the shipped files on 8 ranks gave:

.. list-table:: Events of the shipped run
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

At the end (15.2 ms) the thrombus is a mound about 3.5 µm long, 13 µm wide
and 2.5 µm high at the upstream edge of the patch (x 57 to 60.5 µm, y 6.5 to
19.5 µm). It holds 5 bound platelets (9.2e-18 m\ :sup:`3` of platelet
material, solid fraction 0.6 in 123 nodes) and 3.5e-18 m\ :sup:`3` of
fibrin in and around the deposits. It also has 32 clot wall nodes: 24 are in
the platelet deposits, where fibrin raised the resistance, and 8 are fibrin
at 0.4 between the deposits and the wall. One platelet is tethered on top of
the deposits, and 55 are free.

The fibrin volume grows steadily: 1e-19 m\ :sup:`3` at 5.7 ms,
9e-19 m\ :sup:`3` at 9.5 ms and 3.5e-18 m\ :sup:`3` at 15.2 ms. Fibrin
forms only near the deposits. There, thrombin reaches
3.1e-4 mol/m\ :sup:`3` and fibrin monomer 1.7e-3 mol/m\ :sup:`3`, and
fibrinogen falls to 5.7e-3 mol/m\ :sup:`3`. Over the bare patch, thrombin
stays below 3e-5 mol/m\ :sup:`3` and monomer below 1e-4 mol/m\ :sup:`3`,
which is under the deposition threshold. In the first 3 ms the cells slow
the flow to 0.61 of the cell-free channel, and it then rises slowly to 0.65.
The binding events leave no visible trace in the mean velocity. All 232 red
blood cells remain, and no reaction step was clamped.

At every output the log lists the free platelets and the mean velocity
(``thrombus_channel``); the clot walls, tethered and bound platelets and the
deposited volume (``PorousMedium``); the amount and range of each species
(``Scalars``); and the clamps of the reaction step (``Reactions``).
``csv/bound_cells.csv`` holds the bound and tethered platelets and the
volume of each component over time.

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
turns them into a 16 s movie.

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
* The platelets start next to the wall: 15 ms is far too short for
  margination, and the number of platelets reaching the patch is set by the
  packing, not by transport.
* The scalars pass through cell membranes, and the concentration boundary
  layer at the patch is thinner than one node.
* Periodic in x and y: what leaves downstream comes back upstream, as if
  there were a row of injuries 100 µm apart.
