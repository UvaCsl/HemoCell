Output fields
=============

You select what HemoCell writes to disk with two calls from your case:

* ``hemocell.setOutputs("RBC", { ... })`` — per-cell fields, **once per cell
  type**, and
* ``hemocell.setFluidOutputs({ ... })`` — fluid (lattice) fields.

Each takes a list of ``OUTPUT_*`` constants defined in namespace ``hemo`` in
``config/constant_defaults.h``. Requesting only what you need keeps the output
smaller and the simulation faster. By default the values are written in SI units
(set ``hemocell.outputInSiUnits = false`` for lattice units). The fields end up
in compressed HDF5 files under ``tmp/hdf5``, described by XDMF files for
ParaView (see `Files`_), and cell scalar data additionally in ``tmp/csv`` (see
:ref:`read_output`).

Files
-----

Each ``writeOutput()`` writes, in the output directory (``tmp/`` by default):

``hdf5/<iteration>/<name>.<iteration>.p.<block>.h5``
   One file per atomic block for every cell type (``<name>`` is the cell type,
   without a directory part) and the fluid (``Fluid``; the scalars are
   datasets in these files); ``_PRE`` is appended in a pre-inlet. Datasets are single
   precision (the triangle and inner-link lists are integers), byte-shuffled
   and deflate-compressed. The attributes hold ``dx``, ``dt`` and the
   ``iteration``.
``<name>.<iteration>.xmf``
   XDMF (version 3) description of that step: all blocks with the time of the
   step.
``<name>.xmf``
   All steps of ``<name>`` in the directory, with their time (seconds, or
   iterations for lattice-unit output). Open this file in ParaView to get a
   time series.

The XDMF files are rewritten at every output, so a running simulation can be
inspected. ParaView reads them with its XDMF3 readers and with the legacy
XDMF reader. For output of HemoCell versions that did not write XDMF files,
generate them with :ref:`batchPostProcess.sh <bpp>`.

Cell files hold the vertices of the cells a block writes: every cell is
written once, by the block whose bulk contains the cell's vertex 0, with all
its vertices in vertex order (``numVertex`` rows per cell, cells in ascending
cell ID). A cell crossing a periodic boundary is written once, at the position
of its vertex 0, and may therefore extend past the domain boundary.
``Triangles`` and ``InnerLinks`` index the rows of the block's ``Position``.

Fluid files hold the values of the block's bulk lattice nodes as
``(z, y, x, component)`` arrays (attribute ``subdomainSize`` is ``(nz, ny,
nx)``). Every node is the centre of one cell of size ``dx`` of a regular grid
whose lower corner is ``relativePosition`` (``z, y, x``, the first node minus
``dx/2``), so the blocks tile the domain without overlap and every node is
written once.

.. note::

   Older versions wrote every cell from each block that held part of it (and
   both images of a cell crossing a periodic boundary), and wrote one extra
   node layer around each fluid block. Analysis scripts that removed
   duplicate cells or the extra layer are not needed for current output.

Per-cell outputs
----------------

Pass these to ``setOutputs(name, {...})``.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Constant
     - Field written
   * - ``OUTPUT_POSITION``
     - Position of each membrane vertex.
   * - ``OUTPUT_TRIANGLES``
     - The triangulated surface mesh (connectivity), needed to render the cell
       surface.
   * - ``OUTPUT_VELOCITY``
     - Velocity of each membrane vertex.
   * - ``OUTPUT_FORCE``
     - Total force on each vertex: the membrane force plus the repulsion force
       that will be applied to the fluid in the next iteration. For cell types
       with a material time-scale separation > 1 this is the force from the
       last material update, while the individual components below are
       evaluated for the current shape, so they need not add up exactly.
   * - ``OUTPUT_FORCE_VOLUME``
     - Volume-conservation force contribution.
   * - ``OUTPUT_FORCE_AREA``
     - Local area-conservation force contribution.
   * - ``OUTPUT_FORCE_BENDING``
     - Bending force contribution.
   * - ``OUTPUT_FORCE_LINK``
     - Link (stretching) force contribution.
   * - ``OUTPUT_FORCE_VISC``
     - Viscous force contribution.
   * - ``OUTPUT_FORCE_INNER_LINK``
     - Inner-link force contribution (models with internal structure).
   * - ``OUTPUT_FORCE_REPULSION``
     - Repulsion force contribution (requires repulsion enabled), as computed
       at the last repulsion update. With transient binding it includes the
       adhesion (attraction and friction) of tethering cell types.
   * - ``OUTPUT_INNER_LINKS``
     - The inner-edge connectivity of the cell.
   * - ``OUTPUT_CELL_ID``
     - The unique id of the cell each vertex belongs to, as a 64-bit integer
       (exact; IDs grow with every periodic crossing, see
       :ref:`developer/architecture:Cell IDs and periodicity`).
   * - ``OUTPUT_VERTEX_ID``
     - The id of each vertex.
   * - ``OUTPUT_RES_TIME``
     - Residence time of the cell in the domain.
   * - ``OUTPUT_ARREST_COUNT``
     - Transient binding: the arrest counter of the cell, the consecutive
       binding steps at which it was tethered and slow (dimensionless, the
       same for every vertex of a cell; 0 for cell types that do not tether).
       Dataset ``Arrest Count``. See :ref:`concepts/binding:Transient binding`.

.. note::

   ``OUTPUT_INTERIOR_POINTS`` is also defined and relates to the
   interior-viscosity feature. It is only meaningful when that feature is
   enabled; verify against the model you use before relying on it.

Fluid outputs
-------------

Pass these to ``setFluidOutputs({...})``.

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Constant
     - Field written
   * - ``OUTPUT_VELOCITY``
     - Fluid velocity field.
   * - ``OUTPUT_DENSITY``
     - Fluid density field (kg/m\ :sup:`3` in SI output).
   * - ``OUTPUT_FORCE``
     - Total force field acting on the fluid: the external (body) force plus
       the force spread from the immersed cells. Writing it leaves the
       lattice force unchanged, so a body force set before ``writeOutput()``
       does not need to be re-applied.
   * - ``OUTPUT_SHEAR_STRESS``
     - Shear stress field.
   * - ``OUTPUT_SHEAR_RATE``
     - Shear rate field.
   * - ``OUTPUT_STRAIN_RATE``
     - Strain-rate field.
   * - ``OUTPUT_OMEGA``
     - Relaxation parameter (``omega = 1/tau``, dimensionless) field.
   * - ``OUTPUT_BOUNDARY``
     - Boundary/solid mask of the domain.
   * - ``OUTPUT_CELL_DENSITY``
     - Number density of cells mapped onto the fluid grid, one dataset
       ``CellDensity_<name>`` per cell type: the number of vertices nearest to
       each node, times the volume fraction of a vertex in SI output.
   * - ``OUTPUT_SOLID_FRACTION``
     - Porous medium: the solid fraction of every component, one dataset
       ``SolidFraction_<name>`` per component (dimensionless, 0 to 1).
   * - ``OUTPUT_PERMEABILITY``
     - Porous medium, computed from the solid fractions: SI output dataset
       ``Permeability``, ``K = nu dt / alpha`` [m\ :sup:`2`], infinite in free
       fluid and 0 in walls; lattice-unit output dataset ``Resistance``,
       ``alpha``, 1e9 in walls.
   * - ``OUTPUT_CLOT_WALL``
     - Porous medium: 1 in clot walls (nodes converted into bounce-back
       walls), else 0 (``OUTPUT_BOUNDARY`` shows every wall).
   * - ``OUTPUT_SCALARS``
     - Passive scalars: the concentration of every species, one dataset
       ``Scalar_<name>`` per species (the same in SI and lattice-unit
       output; see :ref:`scalars`). Needs a ``<scalars>`` section (a fatal
       error at the first iteration otherwise).
   * - ``OUTPUT_BINDING_SITES``
     - Porous medium: 1 in binding nodes (wall binding sites and nodes whose
       binding components reach ``<bindingSolidFraction>``, see
       :ref:`binding`), else 0. Dataset ``BindingSites``.

The porous-medium outputs need a ``<porousMedium>`` section (a fatal error at
the first iteration otherwise); a pre-inlet writes none of them.

With binding enabled, ``writeOutput()`` also appends a line to
``csv/bound_cells.csv``: ``iteration``, ``time`` [s], ``bound_<type>`` (cells
of each type bound since the start), ``deposited_volume`` [m\ :sup:`3`] and
``volume_<component>`` (solid volume of each porous component,
[m\ :sup:`3`]), and with transient binding ``tethered_<type>`` for each
tethering cell type (cells tethered at the last binding step).

.. tip::

   The full list of ``OUTPUT_*`` constants lives in
   :ref:`config/constant_defaults.h <constants>`. If a constant is not listed
   above, it is either experimental or specific to an optional feature.
