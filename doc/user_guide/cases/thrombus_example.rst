Thrombus formation on an injury patch
-------------------------------------

The case in ``cases/thrombus_example/`` combines the parts of the thrombus
model in one small run: the :ref:`porous medium <porous_medium>`,
:ref:`platelet binding <binding>`, :ref:`passive scalars <scalars>` and
:ref:`reaction rules <reactions>`. Platelets bind to an injured patch of a
wall in shear flow; the patch and the bound platelets produce thrombin; fibrin
forms where thrombin is high and the shear is low; and the densest material
becomes clot walls that the flow goes around. :ref:`thrombus_model` shows how
the parts couple and in which order an iteration runs them.

.. warning::

   The parameters are illustrative, not calibrated. The rate constants, the
   thrombin flux and the density of platelets near the wall are chosen so
   that every stage shows within about a millisecond of simulated time. That
   accelerates the biochemistry by orders of magnitude compared with clot
   growth in vivo, which takes seconds to minutes. The case shows how the
   parts work together; it does not predict clot growth.

Set-up
======

The domain is 64 x 24 x 24 lattice nodes (32 x 12 x 12 µm, ``dx`` = 0.5 µm,
``tau`` = 1, ``dt`` = 3.8e-8 s), periodic in x and y. A bounce-back wall at
``z = 0`` and a moving wall at the top (a velocity condition) give Couette
flow at 1000 1/s, started from the linear profile. 16 platelets lie within
4 µm of the bottom wall (``PLT.pos``, packed with :ref:`packCells
<packcells>`). There are no red blood cells.

.. list-table:: Stages and settings (``config.xml``, ``PLT.xml``)
   :header-rows: 1
   :widths: 22 50 28

   * - Stage
     - Model
     - Settings
   * - Injury
     - The bottom wall under a patch (x 8 to 20 µm, y 2 to 10 µm) holds
       binding sites (``populateBindingSites()``), and thrombin enters the
       fluid through it (``addWallFlux()``).
     - ``<injury>``, read by the driver; flux 2.5e-8 mol/(m\ :sup:`2` s)
   * - Adhesion, aggregation
     - A platelet within 0.75 µm of a binding node, at a shear rate of at least
       100 1/s, binds. Its volume becomes solid fraction 0.6 of ``platelet``
       (Kozeny-Carman, ``d`` = 2 µm: resistance 11, ``K`` = 4e-15
       m\ :sup:`2`). Those nodes bind further platelets.
     - ``PLT.xml``; ``<porousMedium>``, ``<bindingSolidFraction>`` 0.5
   * - Thrombin
     - Produced by bound platelets (``release``, 0.2 mol/(m\ :sup:`3` s) at
       solid fraction 1) and the patch, inhibited (``decay``, 200 1/s),
       transported (``D`` = 5e-11 m\ :sup:`2`/s).
     - ``<scalars>``, ``<reactions>``
   * - ADP
     - Released by bound platelets (1 mol/(m\ :sup:`3` s) at solid fraction 1),
       degraded (100 1/s), transported (``D`` = 2.5e-10 m\ :sup:`2`/s). Written
       out only: binding does not depend on it.
     - ``<scalars>``, ``<reactions>``
   * - Fibrin
     - Forms where thrombin is at least 10 nM (1e-5 mol/m\ :sup:`3`) and the
       shear rate at most 200 1/s, at 5000 1/s towards solid fraction 0.4
       (``deposition``). Davies law with fibre radius 25 nm: resistance 1240 at
       0.4.
     - ``<reactions>``, ``<porousMedium>``
   * - Clot walls
     - A node whose resistance reaches 1000 (``K`` < 4.2e-17 m\ :sup:`2`)
       becomes a bounce-back wall at the next wall update (every 5 steps). This
       happens to platelet deposits once they hold about 0.38 of fibrin.
     - ``<porousMedium>`` defaults

The shear gate keeps fibrin off the bare patch, where the shear rate is about
1000 1/s. Fibrin forms in the slow flow under and inside the platelet
deposits, and in the clot walls (shear rate 0).

Running
=======

.. code-block:: bash

   # from the repository root
   cmake --build build --target thrombus_example --parallel 2
   cd cases/thrombus_example
   mpirun -n 4 ./thrombus_example config.xml
   # restart from the checkpoint (every 20000 steps)
   mpirun -n 4 ./thrombus_example output/checkpoint/checkpoint.xml

40000 steps (1.5 ms) take about 50 s on 4 cores. Output (every 2000 steps) and
checkpoints go to ``output/``.

What to expect
==============

The shipped run gives, from its log:

* 3 platelets bind at the first binding steps, a fourth by 0.76 ms, 6 are
  bound at the end;
* thrombin passes the fibrin threshold within 0.15 ms;
* the first clot walls form at 0.68 ms and there are 63 at 1.5 ms, in the
  core of the aggregate at the downstream end of the patch;
* the flow rate falls to 0.96 of the channel without deposits after the first
  binding, and to 0.90 at the end;
* no reaction clamps.

At every output the log lists the free platelets and the flow rate (the mean
x velocity between the walls relative to the empty channel,
``thrombus_example``); the clot walls, pending nodes, bound platelets and
deposited volume (``PorousMedium``); the amount and range of thrombin and ADP
(``Scalars``); and the clamps of the reaction step (``Reactions``).
``csv/bound_cells.csv`` holds the bound platelets and the volume of each
component over time; plot ``volume_fibrin`` to follow the fibrin.

What to look at in ParaView
===========================

Open ``output/Fluid.xmf`` and ``output/PLT.xmf`` (*XDMF Reader* or *Xdmf3
Reader*). They hold every output step. The fluid fields are cell data, one
value per lattice node (see :ref:`reference/outputs:Fluid outputs`).

Platelets
   ``PLT.xmf`` as a surface. A platelet disappears from it at the step it
   binds; its volume shows up in ``SolidFraction_platelet``.

Deposit
   *Threshold* on ``SolidFraction_platelet`` above 0, coloured by
   ``SolidFraction_fibrin``. These nodes are the binding nodes
   (``BindingSites``) as well, together with the patch.

Clot walls
   *Threshold* on ``ClotWall`` at 1. ``Boundary`` shows all walls, the geometry
   included. Run through the time steps to see the walls grow from the fibrin
   under the platelets.

Permeability
   ``Permeability`` [m\ :sup:`2`] is infinite in free fluid and 0 in walls.
   Threshold it between 1e-18 and 1e-12 and use a log colour scale to see
   the porous nodes.

Thrombin and ADP
   A *Slice* normal to y through the patch (y = 6 µm), coloured by
   ``Scalar_thrombin`` on a log scale; a *Contour* at 1e-5 shows where the
   fibrin gate is open. ``Scalar_ADP`` diffuses faster and shows a plume
   downstream of the deposit. Both stay within the first micrometres above
   the patch: at ``D`` = 5e-11 m\ :sup:`2`/s, thrombin diffuses about 0.4 µm in
   1.5 ms.

Flow
   The same slice coloured by ``Velocity`` (X component), or *Glyph* arrows,
   shows the flow over the deposit and the slow flow inside it.
   ``ShearRate`` is the velocity-gradient tensor (central differences); its
   magnitude equals the shear rate in simple shear. The rules gate on
   ``hemo::shearRate()``, computed from the stress at each node. The two
   differ next to walls and in porous nodes, so compare the fibrin with the
   200 1/s level only roughly.

Changing the case
=================

* The patch and the thrombin flux are in ``<injury>``. The rates are in
  ``<reactions>``, the materials in ``<porousMedium>`` and ``PLT.xml``. The
  set-up log states every rule, the resistance of each component and the
  solid fraction at which it alone becomes a wall.
* A rate constant ``k`` with ``k * stepEvery * dt > 1`` is a fatal error.
  Clamps in the log mean the reaction step is too long for the rates.
* More platelets, or red blood cells to push them towards the wall: pack
  them with :ref:`packCells <packcells>` (``--walls z``, and ``--offset`` to
  move the box above the wall) and register ``RBC`` in the driver.
* The shear rate is ``<parameters><shearRate>``. At higher values, check the
  CFL bound of the scalars that the log states.

Limitations
===========

These apply to the thrombus model as a whole; see also
:ref:`developer/known_limitations:Thrombus model`.

* Bound platelets are removed and become porous material, so the clot does
  not deform, contract or embolise. Binding is immediate and permanent; it
  does not depend on ADP or thrombin.
* The concentration boundary layer at the patch is thinner than one node, so
  the wall mass transfer depends on the grid. The scalars pass through cell
  membranes.
* The clot surface is a staircase of nodes. Material less permeable than
  ``nu dt / alpha_wall`` carries no flow, and clot walls do not turn back
  into fluid. The flow rate jumps slightly when nodes convert.
* Periodic in x: the platelets, thrombin and ADP that leave downstream come
  back upstream, as if there were a row of injuries 32 µm apart.
