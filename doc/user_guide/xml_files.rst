Configuration Files
===================

Config.xml
----------

The configuration that is used at runtime by the case. The configuration file 
should be valid XML. The first tag should always be ``<hemocell>``. Within the
HemoCell you can specify any tag that can be used in your simulation after you 
initialized the config file like this:: 
   
  (*hemocell.cfg)["domain"]["<your attribute>"].read<type>()

``read<type>()`` throws ``std::invalid_argument`` if the tag is missing, empty,
or its text cannot be converted in full: for example ``1e6`` is rejected for an
integer setting instead of being read as ``1``. Booleans accept ``0``, ``1``,
``true`` and ``false``; strings are returned without surrounding whitespace.
Optional settings catch this exception and fall back to their default.

Most tags are used within the HemoCell framework to configure options. However
some are used from the **case.cpp** file and thus are not present in all cases.
These options are denoted with a bold **case.cpp**. 


* ``<hemocell>`` outer tag, used for identification

  * ``<verbose>`` options related to verbosity

    * ``<cellsDeletedInfo>`` option to print the location of deleted cells (a
      cell is deleted when it loses a vertex, e.g. to a wall), disabled by
      default

  * ``<parameters>`` parameters regarding the simulation, some options might be
    moved but are still here because of legacy reasons.

    * ``<warmup>`` **case.cpp** files to let the fluid field warm
      up (usually develop a parabolic profile) before placing the cells into the
      flow. the argument is an integer and that many iterations of the fluid field
      are usually performed
    * ``<prctForced>`` **case.cpp** Percentage (between 0-1) of points of the
      cell over which a stretchingforce is applied. Only used in stretchCell.cpp
    * ``<stretchForce>`` **case.cpp** Total stretching force (in pN) applied to
      the cell. Only used in stretchCell.cpp
    * ``<outputDirectory>`` The base directory where output is saved, _x is
      appended if the directory already exists.
    * ``<checkpointDirectory>`` A relative directory (to the output directory)
      where the checkpoints (if any are requested) are saved.
    * ``<logDirectory>`` A directory relative to the output directory where the
      logfiles are saved
    * ``<logFile>`` The name of a logfile, if such a name exists then .x is
      appended (useful for restarting from a checkpoint)
    * ``<enableSolidifyMechanics>`` 1 runs the binding step of the cell types
      a case enables with ``enableSolidifyMechanics()`` (needs a
      ``<porousMedium>``; see :ref:`binding`), 0 (default) switches it off

  * ``<ibm>``

    * ``<radius>`` **case.cpp** Used only in oneCellShear as the original radius
      of the cell currently being sheared.
    * ``<stepMaterialEvery>`` **case.cpp** Update the particle material model after this many fluid time steps
    * ``<stepParticleEvery>`` **case.cpp** Update particle velocity after this many fluid time steps

  * ``<domain>``

    * ``<fluidEnvelope>`` **case.cpp** Legacy option, must be 2 if used
    * ``<geometry>`` **case.cpp** Used within the pipeflow case to denote the
      location of the stl file which is used to create the boundaries
    * ``<rhoP>`` Density of the fluid in SI units (kg/m³)
    * ``<nuP>``  Viscosity of the fluid (specifically the blood plasma in the case of HemoCell) in SI units (m²/s)
    * ``<dx>`` The length of a lattice unit in SI (m)
    * ``<dt>`` The duration of one timestep in LBM in SI units (s)
    * ``<refDir>`` **case.cpp** Used for determining reference direction of system when created from stl-file
    * ``<refDirN>`` **case.cpp** The number of lattice nodes in the refDir direction. used in
      conjunction with refDir. And for bodyforce calculations from ``<Re>`` as well
    * ``<blockSize>`` **case.cpp** Used to set a desired edge-size of an atomic block. Usefull in combination with load balancing
    * ``<kBT>`` the boltzmann constant times the temperature. in SI (m² kg s¯² (or J) for T=300)
    * ``<Re>`` Used for calculation of a bodyforce if used. **Note:** calculated
      bodyforce must still be applied within **case.cpp**, otherwise this has no
      effect
    * ``<particleEnvelope>`` This option is denoted in ``<dx>``. Should be a bit larger than the longest stretch of
      a particle in the current simulation. otherwise particles will be deleted.
      Usually a value of 25 is used, otherwise a warning is displayed. It must
      be at least 3: the particle exchange of every iteration uses three
      layers (``HemoCellFields::calculateCommunicationStructure()``); smaller
      values make it write outside the particle blocks (a Palabos assertion
      in debug builds; not checked otherwise).
    * ``<kRep>`` **case.cpp** Repulsion constant: the repulsion force at the
      cutoff distance, in **pN** (5 in the examples).
      Uncomment line in pipeflow.cpp if you want to use this.
    * ``<RepCutoff>`` **case.cpp** Cutoff distance in **micrometer!** for the
      repulsion force. Uncomment line in pipeflow.cpp if you want to use this.
      The neighbour search only covers adjacent lattice nodes, so a cutoff
      larger than one ``<dx>`` is only partially effective (a warning is
      printed at the first iteration).

  * ``<sim>``

    * ``<tmax>`` **case.cpp** Total number of iterations to run simulation
    * ``<tmeas>`` **case.cpp** Interval after wich data is written
    * ``<tcheckpoint>`` **case.cpp** Interval after which data is checkpointed
    * ``<tbalance>`` **case.cpp** Interval after which atomic blocks are balanced over processors, only in combination with load-balancing library

  * ``<porousMedium>`` optional: a porous medium in the fluid (see
    :ref:`porous_medium`). Without it nothing of it is allocated. Unknown
    elements in it are a fatal error.

    * ``<wallResistance>`` resistance ``alpha_wall`` (dimensionless,
      ``nu dt / K``) at and above which a node becomes a bounce-back wall at the
      next wall update; default 1000, at most 1e4 (the validated range)
    * ``<wallUpdateEvery>`` iterations between wall updates, a multiple of
      ``<stepParticleEvery>``; default ``<stepParticleEvery>``
    * ``<protectCells>`` 1 (default) keeps a node pending while a cell vertex
      lies in it, 0 converts it anyway (the cell is then deleted)
    * ``<bindingSolidFraction>`` nodes in which the components with
      ``<bindsPlatelets>1`` add up to at least this solid fraction bind
      platelets (0 to 1; default: deposited material does not bind); see
      :ref:`binding`
    * ``<repulsionSolidFraction>`` nodes whose total solid fraction reaches
      this value repel cells like walls (wall repulsion,
      ``enableBoundaryParticles()``; 0 to 1; default: none)
    * ``<component>`` a solid component, repeated for each:

      * ``<name>`` unique, letters, digits and ``_``
      * ``<permeabilityLaw>`` ``linear``, ``kozenyCarman``, ``davies`` or
        ``impermeable`` with its parameters: ``<referencePermeability>`` [m²]
        and ``<referenceSolidFraction>`` (linear), ``<diameter>`` [m] and
        optionally ``<sphericity>`` and ``<kozenyConstant>`` (Kozeny-Carman),
        ``<fibreRadius>`` [m] (Davies), ``<referenceSolidFraction>``
        (impermeable)
      * ``<bindsPlatelets>`` 0 (default) or 1: whether the component counts
        towards ``<bindingSolidFraction>``

  * ``<scalars>`` optional: passive scalars transported by the fluid (see
    :ref:`scalars`). Without it nothing of it is allocated. Unknown elements
    in it are a fatal error.

    * ``<stepEvery>`` fluid steps per scalar step (at least 1, default 1)
    * ``<limiter>`` ``monotonizedCentral`` (default), ``vanLeer``,
      ``superbee``, ``minmod`` or ``upwind``
    * ``<cflMax>`` bound on ``(|u_x| + |u_y| + |u_z|) * stepEvery`` in lattice
      units, in (0, 1] (default 0.3); exceeding it is a fatal error
    * ``<species>`` a species, repeated for each:

      * ``<name>`` unique, letters, digits and ``_``
      * ``<diffusivity>`` D [m²/s], positive; ``D dt / dx^2 * stepEvery`` must
        be at most 1/6
      * ``<clotWallDiffusivityFactor>`` factor on D in clot walls, at least 0
        (default 1; 0: impermeable clot walls)
      * ``<initial>`` initial concentration [mol/m³ or any unit] (default 0)
      * ``<boundary>`` conditions per domain face, children ``<xNeg>``,
        ``<xPos>``, ``<yNeg>``, ``<yPos>``, ``<zNeg>``, ``<zPos>`` with
        ``periodic``, ``dirichlet <value>``, ``zeroGradient`` or ``noFlux``;
        faces without one are periodic where the lattice is and ``noFlux``
        elsewhere

  * ``<reactions>`` optional: reaction rules on the scalars and the solid
    fractions (see :ref:`reactions`); needs ``<scalars>`` or
    ``<porousMedium>``. Unknown elements in it, in a rule, or not belonging to
    the rule's type are a fatal error.

    * ``<stepEvery>`` fluid steps per reaction step (at least 1; default the
      scalars' ``<stepEvery>``, else 1); a first-order rate constant ``k``
      with ``k * stepEvery * dt > 1`` is a fatal error
    * ``<maximumSolidFraction>`` bound on the sum of the solid fractions of a
      node, in (0, 1] (default 1)
    * ``<rule>`` a rule, repeated for each; species and components by name
      (of ``<scalars>`` and ``<porousMedium>``):

      * ``<type>`` ``deposition``, ``release``, ``decay`` or ``conversion``
      * ``<rate>`` k, positive: 1/s, for ``release`` mol/(m³ s) at solid
        fraction 1
      * ``deposition``: ``<component>``, ``<phiMax>`` (0, 1] (default 1),
        ``<consumption>`` mol/m³ per unit of solid fraction (default 0, needs
        ``<species>``), a gate, ``<shearMin>`` and ``<shearMax>`` [1/s]
      * ``release``: ``<species>``, ``<component>``, ``<shearMin>``,
        ``<shearMax>``
      * ``decay``: ``<species>``
      * ``conversion``: ``<from>``, ``<to>``, ``<yield>`` (default 1), a gate
      * gate: ``<gate>`` ``one`` (default), ``step`` with ``<species>`` and
        ``<threshold>`` [mol/m³], or ``hill`` with ``<species>``,
        ``<halfSaturation>`` [mol/m³] and ``<hillExponent>`` (default 1)


CELL.xml and CELL.pos
---------------------

The configuration that defines a celltype (.xml) and where those cells should be 
positioned (.pos). The ``<Cell>.xml`` file should be a valid xml file. The outer tag 
should be ``<hemocell>`` and within it should be a tag called ``<MaterialModel>``.
Within ``<Materialmodel>`` The following tags are used, also depending on the
material model used (defined as template in the addCellType function within a **case.cpp** file). For
example: The red blood cell material model will ignore inner edges.

  * **kBend** Bending force modulus for membrane + cytoskeleton (in **kBT** units)
  * **kVolume** Volume conservation coefficient (dimensionless)
  * **kArea** Local area conservation coefficient (dimensionless)
  * **kLink** Link force coefficient (dimensionless)
  * **minNumTriangles** Minimum number of triangles to create when not loading
    stl file, final number can be larger
  * **radius** Radius of the cell in SI units (m). used for scaling in HemoCell 
  * **Volume** Volume of a cell in µm, only used for density output.
  * **enableInteriorViscosity** [0,1] use enable viscosity, should be used in
    combination with **viscosityRatio**
  * **viscosityRatio** ratio between interior and exterior viscosity
  * **eta_m** membrane viscosity, currently not used
  * **InnerEdges** contains **Edge** which contains two integers denoting which
    vertices in the model should have an inner edge between them.
  * Binding (cell types for which the case calls ``enableSolidifyMechanics()``,
    see :ref:`binding`):

    * **Binding** optional block; its **mode** selects ``direct`` (default:
      binds at once by the criterion below) or ``tethered`` (transient
      binding, :ref:`concepts/binding:Transient binding`). In the mode
      ``tethered`` it holds **tetherForce** [pN] >= 0 and **tetherRange**
      [micrometre] in (0, dx], the optional **tetherFriction** [pN s/µm]
      (default 0), **tetherShearMin** and **tetherShearMax** [1/s] (defaults
      0 and unbounded) and **minTetheredVertices** (default 3), and
      **arrestSpeed** [m/s] and **arrestTime** [s]. Unknown elements are
      fatal; the other settings are used only in the mode ``tethered``.
    * **bindingDistance** distance from a binding node within which a vertex
      binds, in **micrometre**; required in the mode ``direct``, at most the
      fluid envelope (1 µm at ``dx`` = 0.5 µm). The former
      **distanceThreshold** (lattice units) is read with a warning;
      **solidifyThreshold** is not used.
    * **shearThreshold**, **shearMax** local shear rates [1/s] between which
      a vertex binds in the mode ``direct`` (defaults 0 and unbounded)
    * **boundSolidFraction** solid fraction deposited in each node the bound
      cell covers (default 1)
    * **boundComponent** the porous component that receives it (default
      ``platelet``)


The ``<Cell>.pos`` file should contain the number of cells (and thus number of following
lines) on the first line. Then each following line should contain 6 floats.
the first three deterimine the place in µm in X,Y,Z respectively and the last three determine
the rotation in degrees in X,Y,Z respectively

.. _constants:

config/constant_defaults.h
--------------------------

This file is the one place for the compile-time configuration of HemoCell:
every library and every **case.cpp** is compiled with it. The optional
features are off by default; the library variants switch one on for themselves
and the cases that link them (``hemocell_interior_viscosity``; a case selects
one in its ``CMakeLists.txt``). To change a default for every library, edit this file.
The effective configuration is printed at the top of the log of every run
(``Compile-time configuration: ...``) and stored in its checkpoints; a case
compiled with another configuration than the library it links (e.g. linked
against the wrong variant) stops with an error at start-up. The version
(``VERSION_MAJOR``, ``VERSION_MINOR``) is defined here as well; CMake and the
documentation read it from this file. Below we listed the options present in
this file and when you can use them

* ``INTERIOR_VISCOSITY`` Enable if you want to run cases with interior
  viscosity, adds two vectors to the HemoCellparticle class, and thus has a
  measurable performance impact (don't enable when not needed); off by
  default, on in ``hemocell_interior_viscosity``.
* ``HEMOCELL_MATERIAL_INTEGRATION`` Defines how the velocity of the fluid is
  integrated to the particles. Euler [1] or Adams-Bashforth [2]. See
  ``src/hemoCellParticle.h`` for implementation details
* ``DESCRIPTOR`` The lattice of the fluid: velocity set and the external
  scalars of every node. The default,
  ``hemo::descriptors::ForcedPorousD3Q19Descriptor``
  (``config/hemoDescriptors.h``), is D3Q19 with the force and a porous
  resistance per node. Checkpoints record it; a build with another descriptor
  cannot restart them. More about descriptors on `Palabos`_.

* ``FORCE_LIMIT`` Limits the force the particles can exert on the fluid field.
  This means that a particle can deform more, but in return the fluid field
  stays stable. The force is in picoNewton.
* ``HEMOCELL_PARTICLE_FILED`` This has been built in and can't change anymore,
  it used to be interchangable with Palabos particle fields very early on.
* ``OUTPUT_XXX`` Defines the outputs that can be requested in a **case.cpp** for
  either the fluid or the cells (constants in ``namespace hemo``).
* ``T`` It is possible to define ``T`` as float instead of double, this
  decreases accuracy but increases speed, also decreases memory footprint.
* ``constructMeshElement`` (shape constants in ``namespace hemo``)

  * ``RBC_FROM_SPHERE`` create the RBC model from mathematical equations (see
    HemoCell paper), accepts a minimum number of to be created vertices.
  * ``ELLIPSOID_FROM_SPHERE`` mathimatically create a discretization which is
    mainly used for the PLT model.
  * ``STRING_FROM_VERTEXES`` legacy, not used anymore
  * ``WBC_SPHERE`` mathematically create a sphere in the form of a white blood
    cell
  * ``MESH_FROM_STL`` load the vertices from a stl file defined in the CELL.xml
    file 

Binding of platelets (:ref:`binding`; formerly solidification, the
``SOLIDIFY_MECHANICS`` option and the ``hemocell_solidify_mechanics``
library) is part of every library and enabled at run time with
``<parameters><enableSolidifyMechanics>``. The name
``hemocell_solidify_mechanics`` still links the base library.

.. _Palabos: https://palabos.unige.ch/
