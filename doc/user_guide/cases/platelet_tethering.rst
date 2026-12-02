Tethered platelets in shear flow
--------------------------------

The case in ``cases/platelet_tethering/`` shows :ref:`transient binding
<concepts/binding:Transient binding>`, the binding mode ``tethered``: a
platelet over binding sites is tethered to the anchor nodes in front of
them, slows down and binds once it has been slow for the arrest time, while a
platelet over the bare wall moves on.

.. warning::

   The binding settings are illustrative, not calibrated. The arrest speed and
   time are scaled to the millisecond the case covers; translocation of
   platelets in vivo lasts seconds. The tethers are a force law, not bonds.

Set-up
======

The domain is 48 x 24 x 20 lattice nodes (24 x 12 x 10 µm, ``dx`` = 0.5 µm,
``tau`` = 1), periodic in x and y, with Couette flow at 2000 1/s between a
bounce-back wall at ``z = 0`` and a moving top wall. The nodes of the bottom
wall with y from 0 to 6 µm are binding sites (``<stripe>``, read by the
driver); the fluid nodes in front of them are anchors. Two platelets lie flat
on the wall at x = 6 µm, their lowest vertices 0.05 µm above the anchor
plane: one at y = 3 µm, over the stripe, one at y = 9 µm, over the bare wall.

``PLT.xml`` selects the mode ``tethered``: an attraction of up to 20 pN per
vertex and anchor within 0.25 µm, no friction, tethered with at least 3
vertices, arrested after 0.2 ms slower than 0.5 mm/s. Wall repulsion (5 pN,
cutoff 0.7 µm) is required and applies the adhesion at its updates (every 5
iterations, as the binding step).

Running
=======

.. code-block:: bash

   # from the repository root
   cmake --build build --target platelet_tethering --parallel 2
   cd cases/platelet_tethering
   mpirun -n 4 ./platelet_tethering config.xml

30000 steps (1.1 ms) take about 20 s on 4 cores. Output (every 1000 steps)
and checkpoints (every 15000) go to ``output/``.

What to expect
==============

The shipped run gives:

* the platelet over the stripe is held with about 10 vertices from the first
  steps; it slows down from 1.3 mm/s to 0.5 mm/s at 0.27 ms and to 0.2 mm/s
  at 0.46 ms, moving 0.3 µm along the wall;
* its arrest counter runs from 0.27 ms on and reaches 1056 (0.2 ms of binding
  steps every 5 iterations) at about 0.47 ms: it binds and deposits
  1.6e-18 m\ :sup:`3` (21 nodes at solid fraction 0.6);
* the platelet over the bare wall moves at 1.2 to 1.7 mm/s throughout,
  1.5 µm in 1.1 ms.

The log lists the free platelets and, from the porous medium, the tethered
and bound ones; ``csv/bound_cells.csv`` has the columns ``bound_PLT`` and
``tethered_PLT``, ``csv/PLT.<iteration>.csv`` the position and velocity of
each platelet.

What to look at in ParaView
===========================

Open ``output/PLT.xmf`` and ``output/Fluid.xmf``.

* Colour the platelets by ``Arrest Count``: it stays 0 for the free platelet
  and rises by 200 per output for the held one until it disappears.
* ``Repulsion force`` holds wall repulsion and adhesion; its magnitude shows
  the held vertices (up to 20 pN, against about 5 to 7 pN of repulsion).
* ``Velocity`` of the vertices shows the held platelet tilting over its held
  vertices.
* ``BindingSites`` shows the stripe and, after the binding, the deposit;
  ``SolidFraction_platelet`` the deposit itself.

Changing the case
=================

* The settings of the tethers are in ``<Binding>`` of ``PLT.xml``; the
  set-up log states them in lattice units, the depth of the attraction well
  in ``kBT`` and the friction bound. See
  :ref:`concepts/binding:Choosing the settings` for the effect of the shear
  rate (``<parameters><shearRate>``): at 300 to 500 1/s the platelet is
  pinned, at 4000 1/s it moves along the wall at half its free speed.
* ``<tetherFriction>`` above the bound that the log states is a fatal error;
  within it, it changes little.
* Add platelets in ``PLT.pos`` (positions in µm). A platelet starting more
  than about 0.25 µm above the anchor plane is not held: the wall repulsion
  keeps it out of range.

Limitations
===========

See :ref:`concepts/binding:Transient binding` and
:ref:`developer/known_limitations:Thrombus model`: the tethers are a force
law without bonds, the friction is weak within its stability bound, the
anchors form a grid of spacing ``dx``, and lubrication between platelet and
wall is not resolved.
