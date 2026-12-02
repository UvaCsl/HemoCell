# Development plan: thrombus formation supplied by a periodic pre-inlet

Status: plan, nothing implemented. Written against commit `1b2c989` (branch
`thrombus`); file and line references are to that commit.

Revision 1 (2026-12-02): the maintainer decided D4. The channel has no body
force: only the inflow from the pre-inlet drives it, against pressure outlets,
so that the same set-up carries over to more complex channel geometries (a
bifurcation, for example). Sections 1, 2, 3.3, 4.2, 4.5, 6, 9 and 10 are
updated.

This is the brief for a second thrombus demonstrator, `cases/thrombus_preinlet`.
It is the case of `cases/thrombus_channel`, but the channel is open along the
flow. A short periodic pre-inlet supplies it with blood cells instead of the
channel being periodic. The brief covers:

- what the pre-inlet does today;
- what is missing for this case, in the library and in the driver;
- the case design with numbers;
- the work packages, with their tests and acceptance criteria;
- the decisions the maintainer takes first (section 2).

Read `AGENTS.md`, `doc/user_guide/developer/`,
`cases/thrombus_channel/README.md` and
`doc/plans/thrombus_porosity_scalars_plan.md` first. The decisions of that plan
hold here too, in particular D12: a restart, or the same arithmetic by another
code path, agrees to round-off.

Terms: *channel* is the main simulation domain (`domain_lattice`, its
particles and the ranks that own them). *Pre-inlet* is the periodic section
upstream (`preinlet_lattice`, its particles and its ranks). The pre-inlet's
*seam* is its periodic boundary along the flow.

## 1. Goal

`cases/thrombus_channel` is periodic in x. Its 60 platelets are all it has.
Bound platelets leave the flow for good, and those that pass the patch come
round again from upstream. In 45 ms, 10 platelets bound; by 90 ms, 12 had
bound and 48 still circulated.

The new case:

- **Steady supply.** A short periodic pre-inlet supplies red blood cells and
  platelets to the channel at a steady rate, from a packing that stays the
  same. Cells circulate in the pre-inlet, and each time one crosses its seam
  a copy enters the channel.
- **Open channel.** Cells enter at the inlet and leave at the outlet.
  Fibrinogen enters with the plasma at its plasma concentration, and every
  species leaves at the outlet.
- **Driven by its inflow.** The channel has no body force. The velocity that
  the pre-inlet imposes at the inlet drives it, against a pressure outlet
  (D4). Nothing in the channel's set-up assumes a straight channel, so a later
  case can swap in another geometry with several outlets, such as a
  bifurcation.
- **Shorter approach.** The channel starts 25 µm upstream of the injury,
  instead of 58 µm.
- **Same model.** The injury, transient binding, porous medium, scalars and
  reaction rules are those of `thrombus_channel`, with the same illustrative
  parameters.
- **Movie output.** Output is frequent enough for a movie, of the pre-inlet
  as well as the channel.

Not goals: a lower cost per step (section 4.7 explains why it stays about the
same), calibration of the model, or other pre-inlet drivers.

## 2. Decisions for the maintainer

| | Question | Options | Recommendation |
|---|---|---|---|
| D1 | Which side the pre-inlet is on | (a) `Direction::Xneg`: the pre-inlet lies at x < 0 and the flow goes in +x, as in `thrombus_channel`. This direction is not tested (`known_limitations.rst:24`); P0 tests it. (b) `Direction::Xpos`, the tested direction: the flow goes in -x, so the movie runs right to left unless the camera is turned. | (a) |
| D2 | What fills the channel at t = 0 | With a pre-inlet, only the pre-inlet's ranks place cells (`io/readPositionsBloodCells.cpp:445-447`), so the channel starts empty. Platelets that enter on the wall slide at about 0.6 µm/ms and need 20 to 40 ms to reach the patch. (a) New, opt-in: with `<preInlet><parameters><seedDomain> 1`, the channel's ranks place the cells of a second file per type, `<name>_domain.pos`, in channel coordinates (P2). (b) No library change: start empty and switch the injury on once platelets reach it. This costs 20 to 40 ms of simulated time per run (6 to 12 h on 8 ranks), and needs `populateBindingSites()` mid-run, which is untested. (c) One file per type, split by position: this changes existing pre-inlet drivers whose files have rows beyond the pre-inlet. | (a) |
| D3 | The thrombus model sees the inlet and outlet as walls | Palabos' boundary nodes return `isBoundary()` true, both the Zou-He velocity inlet and the pressure outlet (`palabos/src/boundaryCondition/boundaryDynamics.hh:75`). So wall repulsion pushes cells away from both planes, and the scalars treat them as walls: nothing enters, nothing leaves (G2). The moving top walls of `thrombus_example`, `platelet_tethering` and `scalar_shear` are nodes of the same kind and must stay walls, so the node type cannot decide. (a) Library: `HemoCell::addOpenBoundary(box)`. Nodes in the box do not repel cells and are fluid for the scalars. The pre-inlet registers its inlet itself; the driver registers the outlet (P1). (b) Driver only: hold the scalars at the first plane after the inlet, and let the masked outlet act as zero gradient (it does, in the advective form). Accept the outlet's repulsion, which may hold cells at the outlet; a pilot must show that it does not. | (a) |
| D4 | What drives the channel | **Decided by the maintainer: no body force in the channel.** Only the pre-inlet's inflow drives it, against a pressure outlet, so that later cases can use more complex channel geometries (a bifurcation, several outlets) the same way. The body force drives the pre-inlet alone. A pressure gradient carries the channel's flow: a density difference of about 1e-4 over the 65 µm (4.2). The inlet imposes the pre-inlet's velocity every step, so the channel's flow rate is the pre-inlet's, whatever the clot does. `thrombus_channel`, by contrast, is driven by a constant pressure gradient, and its flow rate fell as cells and deposits added resistance. The README states that this case is flow-rate controlled. | Decided |
| D5 | Sizes | Half of `thrombus_channel` would be 50 µm with the patch at 8 to 28 µm, and that does not fit. Cells enter within the first 13 µm (the particle envelope, 3.1), and the patch should start at least one red-cell diameter after that. The outlet should be 15 to 20 µm past the patch: in `thrombus_channel` the aggregate stayed on the patch (x 56.5 to 78 µm at 90 ms, at most 3.5 µm high). Recommended: pre-inlet 25 µm (`lengthN` 47), channel 65 µm (`nx` 130), patch at x 25 to 45 µm. Alternatives: pre-inlet 30 µm, balanced on 10 ranks rather than 8 (4.7); channel 60 µm, 15 µm from patch to outlet. | 25 µm / 65 µm |
| D6 | Platelets in the pre-inlet | (a) As in `thrombus_channel`: all within 4 µm of the bottom wall, at the same density per wall area (0.034 per µm²), as if marginated. That gives 26 platelets in 25 µm × 30 µm. (b) Spread over the cross-section at a physiological count: about 6 platelets, and few reach the wall. | (a), labelled illustrative |
| D7 | CSV output with a pre-inlet | `writeCellInfo_CSV()` puts the pre-inlet's cells and the channel's in one file per type (`io/writeCellInfoCSV.cpp:36-78`). (a) Write the pre-inlet's cells to `<name>_PRE.<iteration>.csv`, as the HDF5 output does. (b) Keep one file; scripts tell the parts apart by x (the pre-inlet is at x ≤ 0.5 µm). | (a), small |
| D8 | Name | `cases/thrombus_preinlet` | |

## 3. Current state

### 3.1 How the pre-inlet works

Pre-inlet drivers follow one pattern (`cases/preinlet_shear/preinlet_shear.cpp`
builds a box geometry; `examples/pipeflow_with_preinlet` voxelises an STL).

1. **Geometry from a slice.** A temporary lattice holds the walls.
   `PreInlet(hemocell, management)` derives a flag matrix from it: 0 where
   `isBoundary()`, 1 elsewhere. `preInletFromSlice(direction, slice)` takes the
   bounding box of the slice's fluid nodes and enlarges it by one node. It then
   extends the box by `lengthN` against the flow and clips it to the domain
   across the flow (`helper/preInlet.cpp:532-609`). For `Xneg` with the slice
   at x = 0, the pre-inlet covers x from -1 - `lengthN` to 1. Its period is
   therefore `lengthN + 3` nodes; y and z are the whole domain.
2. **Rank split.** `initializeLattice(management)` gives the first `nProcs`
   ranks the pre-inlet lattice and the others the channel
   (`core/hemoCell.cpp:702-779`). `nProcs` comes from
   `<preInlet><parameters><pABx/pABy/pABz>`, or else is proportional to the
   node counts. Either way the pre-inlet gets at least 1 rank and the channel
   at least 1. Both multi-block lattices exist on every rank. `lattice` is the
   rank's own lattice (`partOfpreInlet`); `domain_lattice` and
   `preinlet_lattice` name each explicitly.
3. **Inlet condition.** `initializePreInletVelocityBoundary()`
   (`preInlet.cpp:495-530`) sets the channel's inlet plane, `fluidInlet`, to the
   downstream face of the pre-inlet's box inside the domain: x = 1 for a slice
   at x = 0. Its fluid nodes get a Zou-He velocity condition on the channel's
   ranks. The node upstream of it (x = 0) is outside the flow: a plain node at
   the lattice edge, with no condition. It influences nothing downstream,
   because the Zou-He node overwrites what it streams in.
4. **Pre-inlet walls.** `createBoundary()` (`preInlet.cpp:920-966`) gives the
   pre-inlet walls wherever the inlet plane is not fluid (here z = 0 and
   z = nz - 1), and makes the pre-inlet periodic along the flow.
5. **Coupling, every step.** The drivers call `applyPreInlet()`, which runs
   two halves:
   - `applyPreInletVelocityBoundary()` (`preInlet.cpp:373-493`). Each inlet node
     of the channel gets the velocity of the same node in the pre-inlet lattice,
     which is the pre-inlet's downstream end. Each rank pair exchanges one
     message, from an exchange plan built on the first call.
   - `applyPreInletParticleBoundary()` (`preInlet.cpp:255-363`). The channel's
     ranks first synchronise their envelopes and delete incomplete cells
     (`preInlet.cpp:257-260`). The pre-inlet then sends every vertex in a window
     of `particleEnvelope` nodes at its upstream end (x from -46 to -21 for the
     sizes of D5). The channel adds each vertex shifted downstream by
     `lengthN` nodes, with its cell ID offset by one crossing
     (`core/hemoCellParticleDataTransfer.cpp:41-63, 201-226`). It skips vertices
     it already holds (`core/hemoCellParticleField.cpp:192-228`).

   A partly received cell is deleted at the next call and comes back whole, so
   a cell enters the channel once per seam crossing, within the first 12.5 µm
   after the inlet. The copy appears `lengthN` nodes downstream of its source,
   but the periodic continuation would be `lengthN + 3` nodes: it enters 1.5 µm
   upstream of where the pre-inlet's flow would carry it. This is harmless, and
   the case documents it.
6. **Leaving.** A vertex whose nearest node is a boundary node is removed
   (`advanceParticles()`, `core/hemoCellParticleField.cpp:497-503`), and the
   broken cell is deleted at the next particle step. So cells leave through
   the outlet. A received cell with a vertex in the inlet plane (x < 1.5
   nodes) goes the same way, and is received again until it has moved past.
7. **Positions.** `<name>.pos` holds the pre-inlet's cells, relative to the
   pre-inlet's lower corner (`io/readPositionsBloodCells.cpp:202-221`). The
   channel's ranks place none (445-447).
8. **Output and checkpoints.**
   - The pre-inlet's ranks write `<name>_PRE` HDF5 files and XDMF series
     (`RBC_PRE.xmf`, `Fluid_PRE.xmf`), without porous-medium and scalar datasets
     (`io/FluidHdf5IO.hh:93, 237, 335`).
   - Checkpoints add `PRE_lattice` and `PRE_particleField`
     (`core/hemoCellFields.cpp:218-265`).
9. **Existing drivers and tests.**
   - Drivers: `examples/pipeflow_with_preinlet` (STL pipe, `Xpos`, driven by
     `calculateDrivingForce()`, which assumes a circular pipe),
     `examples/curvedflow_with_preinlet`, `cases/preinlet_shear` (box, `Xneg`,
     Couette flow), `cases/stl_preinlet`, `cases/AR2*`, `cases/injured_vessel`
     and `cases/fc_solidified_stenosis`.
   - Tests: `PreInlet.CellsAreTransferredIntoTheDomain` (`Xpos`, one cell, one
     step) and `PreInlet.EveryBlockBelongsToARankOfItsLattice`.

### 3.2 The thrombus model with a pre-inlet

The thrombus modules were written with a pre-inlet in mind (section 4.6 of
the thrombus plan):

- The porous medium, scalars, reactions, binding sites, anchors, adhesion and
  the binding step use `domain_lattice` and `domain_immersedParticles`. For
  example: `helper/porousMedium.cpp:185-191`, `helper/scalarTransport.cpp:139-158`,
  `core/hemoCellFields.cpp:926-984`.
- The pre-inlet's ranks own no blocks of these fields, and they take part in
  every collective call.
- Wall repulsion builds its node lists for both lattices
  (`core/hemoCellFields.cpp:871-917`).

The combination has never been run, though. The docs say "not in a pre-inlet"
(`concepts/binding.rst:152`, `concepts/scalars.rst:174`,
`concepts/porous_medium.rst:186`). `known_limitations.rst:133` lists pre-inlets
among the features the thrombus model is not combined with. No fatal check
refuses the combination.

### 3.3 Gaps found while reading

| | Gap | Effect on this case |
|---|---|---|
| G1 | The channel cannot be seeded (D2). `doc/user_guide/cases/pipeflow_with_preinlet.rst:105-112` says the full domain can be packed; the code does not do that. | Starts empty; fix the doc in any case |
| G2 | Inlet and outlet nodes are walls to everything that tests `isBoundary()` (D3). Three effects. **Wall repulsion:** vertices within 0.7 µm of the outlet plane are pushed back by up to 50 pN each (`FORCE_LIMIT`). The leading vertices of a cell together can match the drag on a whole red cell (at most a few hundred pN), so cells may be held at the outlet. No existing driver combines wall repulsion with an outlet, and transient binding needs wall repulsion. **Scalars:** the inlet and outlet planes are walls of the scalar domain (`helper/scalarTransport.cpp:409`), so nothing enters or leaves. **Cell removal:** cells are removed at boundary nodes (3.1, step 6); this is wanted, keep it. | Wrong scalar boundaries; possible jam at the outlet |
| G3 | The particle transfer synchronises the channel's envelopes every time it is called, and the drivers call it every step. In `thrombus_channel` a synchronisation at every 5th step takes 7 to 8 % of `iterate()` (profiler of the 90 ms run), so one every step would cost about 31 % more. Cells move 0.003 nodes in 5 steps, and the window is 25 nodes. Calling the transfer only before particle-update steps costs one extra synchronisation per 5 steps, about 8 %. | Cost |
| G4 | `Xneg` is untested (D1). In `Xneg` the IDs of copies fall by one multiple of the cell count per lap and become negative. `base_cell_id()` handles negative IDs (`core/hemoCellFields.h:356`); the output has not been tested with them. | Test it (P0) |
| G5 | `hemocell.lattice` is a different lattice on different ranks. A reduction over it mixes the two lattices, e.g. `computeAverage()` in `meanVelocity()` (`cases/thrombus_channel/thrombus_channel.cpp:58-61`). `getNumberOfCellsFromType()` counts both parts. | The driver uses `domain_lattice`/`preinlet_lattice` explicitly and counts per part |
| G6 | Periodicity is set per lattice object. The existing drivers toggle only `hemocell.lattice` (`preinlet_shear.cpp:123`), so the other lattice object on a rank can disagree. The fields built from `domain_lattice` on every rank (porous medium, scalars) then disagree between ranks. That is harmless while those ranks own no blocks, but it is fragile. | Toggle y on both lattices on every rank. Use `setSystemPeriodicity()` for y only: for x it would also switch off the pre-inlet's periodicity on its ranks. |
| G7 | Rank 0 is a pre-inlet rank and owns no channel block. Everything it logs or writes about the channel must be reduced over all ranks: porous-medium and scalar logs, `bound_cells.csv`, the clamp counts of the reactions. The modules are written to do so, but no test has a rank 0 like that. | Test it (P3) |
| G8 | Cell IDs grow by one multiple of the cell count per lap. Images across y are offset by `periodicity_limit[0]` = 100 crossings (`core/hemoCellFields.h:318`). So two copies of one pre-inlet cell made 100 laps apart, one of them across y, would share an ID if both were in the channel at once. The fastest lap takes 3.3 ms (25 µm at 7.5 mm/s), so 100 laps take 330 ms. A cell stays in the channel for tens of ms at most. | None for 45 to 90 ms. Runs longer than ~300 ms raise it with `setSystemPeriodicityLimit(0, …)`. |
| G9 | `<verbose><cellsDeletedInfo>` reports every cell that leaves through the outlet, and every cell received again at the inlet. | The "no deletions" health check of `thrombus_channel` no longer applies; the README says what to expect |
| G10 | `PreInlet::calculateDrivingForce()` assumes a circular pipe. | Not used: the case applies the plane-channel body force of `thrombus_channel` to the pre-inlet only (D4) |

## 4. Target case

### 4.1 Geometry

The lattice is as in `thrombus_channel`:

- dx = 0.5 µm, tau = 1, dt = 3.79e-8 s.
- `ny` 60: 30 µm, periodic.
- `nz` 62: walls at z = 0 and z = 61, 30 µm apart.

| Part | x (nodes) | x (µm) |
|---|---|---|
| Pre-inlet lattice (periodic, 50 nodes) | -48 to 1 | -24 to 0.5 |
| Channel lattice | 0 to 129 | 0 to 64.5 |
| Node upstream of the inlet (outside the flow) | 0 | 0 |
| Inlet: Zou-He velocity copied from the pre-inlet | 1 | 0.5 |
| Window where cells enter | 1 to 26 | 0.5 to 13 |
| Channel seed (D2a) | | 14 to 64 |
| Platelets on the bottom wall in the seed | | 14 to 25 |
| Injury patch (bottom wall, y 5 to 25 µm) | 50 to 89 | 25 to 45 |
| Outlet: Zou-He pressure, density 1 | 129 | 64.5 |

Positions in `RBC.pos` and `PLT.pos` are relative to the pre-inlet's corner,
(-24, 0, 0) µm. Positions in `*_domain.pos` are channel coordinates.

Platelets in the seed slide to the patch within 0 to 18 ms. Platelets that
enter on the wall in the window need 20 to 40 ms.

### 4.2 Flow

- **Pre-inlet.** The pre-inlet alone gets the body force of
  `thrombus_channel` (wall shear rate 1000 1/s of plasma, F = 2 nu gamma dt / H,
  lattice units). Its own ranks apply it after every `iterate()`, which clears
  it, as `examples/pipeflow_with_preinlet` does. It starts from the parabolic
  profile at density 1.
- **Channel.** The channel has no body force (D4). The inlet velocity drives
  it against the outlet pressure.
  - **Initial state.** It starts from the parabolic profile, with the density
    of a cell-free Poiseuille flow of that profile:
    rho(x) = 1 + 3 F (x_outlet - x) in lattice units (p = rho / 3,
    dp/dx = -F). That is 1 at the outlet and about 1 + 8e-5 at the inlet.
  - **Why the gradient.** Without it, the flow would first slow down until the
    pressure gradient builds up: an acoustic transient over a few hundred
    steps. Cells raise the gradient needed for the same flow rate, by about
    1.5 times, and it adjusts by itself as they enter.
- **Inlet.** The inlet takes the pre-inlet's velocity every step. The driver
  calls `applyPreInletVelocityBoundary()` once before the first step as well.
  Otherwise the first step sees the zero that
  `initializePreInletVelocityBoundary()` sets.
- **Outlet.** The outlet is a Zou-He pressure condition on the fluid nodes of
  x = 129 (z 1 to 60), at density 1. The driver sets up its outlets in one
  place: each outlet plane gets its pressure condition and its open-boundary
  declaration (D3a). A geometry with several outlets then adds entries there,
  not new code paths.
- **Flow rate.** The flow rate is the pre-inlet's, set by the pre-inlet's
  body force and haematocrit. It should settle near that of `thrombus_channel`
  (0.61 to 0.67 of the cell-free channel). A clot does not lower it; it raises
  the inlet pressure instead.
- **Pressure drop.** The channel's density now varies by about 1e-4 along its
  length, and the compressibility error of the lattice Boltzmann method grows
  with that variation. This is negligible here. The log gives the pressure
  drop across the channel (inlet minus outlet, in Pa, and the density range),
  which also shows the clot's added resistance. Longer or more resistive
  geometries can be checked the same way.

### 4.3 Cells

**Pre-inlet (D6a):** 58 red blood cells and 26 platelets.

- The red cells fill the space above 4.8 µm (haematocrit 21 %), as in
  `thrombus_channel`.
- The platelets lie in the 4 µm next to the bottom wall.
- Both are packed periodically in x (25 µm) and y.

**Channel seed (D2a):** 116 red blood cells in x 14 to 64 µm, and 11 platelets
on the bottom wall in x 14 to 25 µm. Both are packed with walls in x and z.

Packing, a sketch: `packCells` writes `RBC.pos`/`PLT.pos`, so rename between
runs as the `thrombus_channel` README does.

```bash
../../tools/packCells/packCells 25 30 25 --rbc 58 --walls z --offset 0 0 4.8 --seed 21    # -> RBC.pos
../../tools/packCells/packCells 25 30 4 --plt 26 --walls z --offset 0 0 0.5 --seed 22     # -> PLT.pos
../../tools/packCells/packCells 50 30 25 --rbc 116 --walls xz --offset 14 0 4.8 --seed 23 # -> RBC_domain.pos
../../tools/packCells/packCells 11 30 4 --plt 11 --walls xz --offset 14 0 0.5 --seed 24   # -> PLT_domain.pos
```

The driver calls the transfer once right after `loadParticles()`. That fills
the window (0.5 to 13 µm) with copies of the pre-inlet's cells there, so the
channel is full from t = 0. The seed starts after the window, so the two do
not overlap.

**Supply estimate,** to be checked by the pilot. Platelets on the wall slide
at 0.5 to 0.7 µm/ms, so each of the 26 enters the channel about once per 42 ms.
That is about 0.6 platelets per ms on the bottom wall, and 0.4 per ms in the
patch's lanes (y 5 to 25 µm). This rate holds only as long as the pre-inlet
keeps its platelets on the wall. In `thrombus_channel`, many platelets left the
wall within the run, so the pilot measures the rate over time.

### 4.4 Thrombus model

The sections of `thrombus_channel/config.xml` carry over unchanged, except:

- **`<injury>`:** x 25 to 45 µm, y 5 to 25 µm. The thrombin flux is unchanged.
- **`<scalars>`:** each species gets a `<boundary>`:
  - fibrinogen: `<xNeg> dirichlet 9e-3`, `<xPos> zeroGradient`;
  - thrombin and fibrin monomer: `<xNeg> dirichlet 0`, `<xPos> zeroGradient`;
  - y stays periodic.

  With D3a, the inlet and outlet planes are part of the scalar domain. The
  driver also holds the inlet plane at the inlet values (`addFixedRegion()`),
  so the velocity of the node upstream of the inlet does not matter.
- **Binding, porous medium, reactions:** unchanged.

The pre-inlet has none of these fields. Its platelets slide along its walls,
are repelled by them, and never bind.

### 4.5 Driver

Set-up, in this order:

1. Construct `HemoCell` and compute the lattice parameters. Compute the
   pre-inlet's body force from `<parameters><wallShearRate>`, as
   `thrombus_channel` does.
2. Create a temporary lattice with the channel's management (`nx`, `ny`, `nz`,
   `fluidEnvelope`), with bounce-back walls at z = 0 and z = nz - 1. Then:
   - construct `PreInlet(&hemocell, management)`;
   - call `preInletFromSlice(Direction::Xneg, plane x = 0)`;
   - delete the temporary lattice.
3. Call `initializeLattice(management)`, which creates both lattices and the
   rank split. Then:
   - On the channel's ranks, define the walls and the outlets (4.2).
   - `initializePreInlet()`: inlet condition and particle exchange
     (collective).
   - Toggle the y periodicity on both lattices.
   - `createBoundary()`: pre-inlet walls, x periodic.
   - With D3a, `addOpenBoundary()` for each outlet, on every rank.
   - Set the initial state:
     - pre-inlet ranks: the parabolic profile at density 1, then the body
       force;
     - channel ranks: the parabolic profile with the Poiseuille density
       gradient (4.2), and no force.

     Then `initialize()`.
4. Call `initializeCellfield()`, which creates the porous medium, scalars and
   reactions. Then:
   - add the cell types as `thrombus_channel` does;
   - `enableSolidifyMechanics("PLT")`;
   - `enableBoundaryParticles(...)`;
   - `setPlaceCellsAcrossPeriodicBoundaries(true)`;
   - the outputs, as in `thrombus_channel`.
5. Set up the injury: `populateBindingSites(&patch)`, `addWallFlux(thrombin)`,
   and the scalar values held at the inlet.
6. On a fresh start: `loadParticles()` (pre-inlet and seed),
   `applyPreInletParticleBoundary()` (fills the window), then `writeOutput()`.
   On a restart: `loadCheckPoint()`.
7. On the pre-inlet's ranks, apply the body force. It is part of the
   checkpointed lattice, but set it after a restart too. Then call
   `applyPreInletVelocityBoundary()`.

Loop:

```cpp
while (hemocell.iter < tmax) {
  hemocell.iterate();
  // The pre-inlet alone is driven by a body force (D4); iterate() clears it.
  if (hemocell.partOfpreInlet) { applyDrivingForce(hemocell, force); }
  hemocell.preInlet->applyPreInletVelocityBoundary(); // every step
  // Before each particle-update step only (G3): collective, all ranks at the same iterations.
  if (hemocell.iter % particleEvery == 0) { hemocell.preInlet->applyPreInletParticleBoundary(); }
  if (hemocell.iter % tmeas == 0) { logStatus(); hemocell.writeOutput(); }
  if (hemocell.iter % tcheckpoint == 0) { hemocell.saveCheckPoint(); }
}
```

The log at each output is collective (G5) and gives:

- free platelets and red blood cells, in the channel and in the pre-inlet
  separately;
- the mean velocity of the channel (`domain_lattice`, between the walls) and
  of the pre-inlet (`preinlet_lattice`), each relative to the cell-free
  channel;
- the pressure drop across the channel (mean density of the inlet plane
  minus that of the outlet, in Pa) and the channel's density range;
- the porous-medium, scalar and reaction lines, as in `thrombus_channel`.

Case-specific helpers stay in the driver. No solver behaviour goes there.

### 4.6 Output, checkpoints, restart

- **Output.** `writeOutput()` runs every 1000 steps (0.038 ms), as in
  `thrombus_channel`, and writes:
  - the channel series `RBC.xmf`, `PLT.xmf` and `Fluid.xmf`;
  - the pre-inlet series `RBC_PRE.xmf`, `PLT_PRE.xmf` and `Fluid_PRE.xmf`;
  - the CSV files (D7) and `bound_cells.csv`.
- **Size.** About 30 MB per output step and 35 GB for 45 ms. This is an
  estimate from the fluid node count, (130 + 50) / 200 of `thrombus_channel`'s.
- **Checkpoints and restart.** Checkpoints add `PRE_*`. A restart works as in
  `thrombus_channel`: edit `<tmax>` in `output/checkpoint/checkpoint.xml`. The
  driver rebuilds the pre-inlet from the configuration.

### 4.7 Cost

The case has 670k nodes (pre-inlet 50 × 60 × 62 = 186k, channel 130 × 60 × 62 =
484k), 10 % fewer than `thrombus_channel`'s 744k.

- **8 ranks.** The default split gives the pre-inlet 2 ranks (93k nodes each)
  and the channel 6 ranks (81k nodes each). The channel ranks also carry the
  scalars, reactions and porous medium, which take about 9 % of a step in
  `thrombus_channel`.
- **Lockstep.** The two parts exchange velocities every step, so the slower
  part sets the pace.
- **Expected cost.** About that of `thrombus_channel`: 0.036 to 0.040 s per
  step, plus up to 8 % for the transfer (G3). 45 ms would take about 13 to 14 h.
- **30 µm pre-inlet.** On 8 ranks it would get 2 ranks with 112k nodes each,
  about 20 % slower. On 10 ranks (3 + 7) it runs faster than either split on 8.

## 5. Library changes

### 5.1 Open boundaries (D3a, P1)

**Interface.**

```cpp
/**
 * @brief Declare the nodes of @p nodes (absolute coordinates of the channel
 * lattice) an open boundary: an inlet or outlet whose boundary dynamics are
 * not walls. They do not repel cells and are part of the scalar domain.
 * Cells are still removed when a vertex reaches them. Call on every rank
 * with the same box, before enableBoundaryParticles() and before the first
 * scalar step.
 */
void HemoCell::addOpenBoundary(const plb::Box3D & nodes);
```

**Behaviour.**

- The boxes are stored in `HemoCell`: per simulation, destroyed with it. Not in
  `hemo::global`.
- `HemoCellFields::populateBoundaryParticles()`: for the channel (part 0), a
  boundary node inside an open box is not a repelling node.
- `ScalarTransport::refreshMask()`: a boundary node inside an open box is
  fluid (mask 0). Its velocity is the node's own (the imposed inlet velocity,
  or the outlet's computed one). The face conditions of `<boundary>` then act
  at the domain faces, as documented.
- `PreInlet::initializePreInletVelocityBoundary()` registers `fluidInlet`.
- Unchanged:
  - cell removal at boundary nodes;
  - the porous medium, which never deposits there;
  - reactions and the shear rate, which skip boundary nodes. Document this.

**Tests.**

- `Repulsion.OpenBoundaryDoesNotRepel`: a vertex 0.3 µm from a declared
  outlet plane gets no wall force. A vertex at the same distance from an
  undeclared plane does.
- `ScalarValidation.OpenInletAndOutlet`: a uniform velocity is prescribed on
  a frozen lattice (`prescribeVelocity()` of
  `tests/integration/scalar_setup.h`), with Zou-He nodes on the inlet and
  outlet planes, a Dirichlet inlet and a zero-gradient outlet. A front enters,
  crosses and leaves. Compare the front with the one-dimensional
  advection-diffusion solution, within the scheme's known error. At steady
  state, c = c_in to round-off.
- Regression: drivers that declare nothing produce identical checkpoints
  (`cmp`) before and after the change. These are `pipeflow`,
  `thrombus_channel`, and the moving-wall drivers `thrombus_example`,
  `platelet_tethering` and `scalar_shear`, on 1 and 2 ranks.

### 5.2 Seeding the channel (D2a, P2)

**Configuration.** `<preInlet><parameters><seedDomain>` is optional. Its
default, 0, keeps today's behaviour.

**Reading (`readPositionsBloodCellField3D()`).** With a pre-inlet and
`seedDomain` 1:

- Rank 0 reads `<name>.pos` and `<name>_domain.pos` for each type and
  broadcasts them.
- **IDs.** All pre-inlet cells come first (all types, in file order), then all
  channel cells, and `number_of_cells` is the total. The periodic and
  pre-inlet ID offsets are multiples of it, so a copy of a pre-inlet cell never
  takes a seeded cell's ID.
- **Coordinates.** Pre-inlet rows are shifted to the pre-inlet's corner, as
  now. Channel rows are in channel coordinates.
- **Placement.** Each part's ranks run the same functional on their own
  lattice: the pre-inlet's ranks place pre-inlet rows, the channel's ranks
  channel rows. This is collective, as now.

**Placement report.** It counts each part. A cell is dropped when a vertex
lies outside the fluid, or within the minimum distance of a wall, inlet or
outlet.

**Errors.** A missing `_domain.pos` with `seedDomain` 1 is a fatal error that
names the file.

**Checkpoints.** Nothing new: `number_of_cells` is already in the checkpoint.

**Tests.** `PreInlet.SeedsTheDomain`, on 2 and 3 ranks, with one cell in each
file:

- one cell is placed in the pre-inlet and one in the channel, at its
  coordinates;
- the IDs are 0 and 1, and `number_of_cells` is 2;
- without the option, the channel stays empty.

`pipeflow_with_preinlet` and `preinlet_shear` stay unchanged: identical
checkpoints.

**Docs.** `pipeflow_with_preinlet.rst` (fix the note, G1), the `<preInlet>`
reference and `CHANGELOG.md`.

### 5.3 Particle transfer before particle-update steps (no library change)

Document in `helper/preInlet.h` that `applyPreInletParticleBoundary()`:

- may be called before particle-update steps only, because cells move far
  less than the window between them;
- synchronises and deletes incomplete cells on the channel's ranks at each
  call;
- is collective, so every rank calls it at the same iterations.

The other pre-inlet drivers stay as they are, unless the maintainer asks.

### 5.4 Separate CSV for the pre-inlet (D7a, P3)

In `writeCellInfo_CSV()`, each rank fills the map of its own part. Gather the
two maps separately: every rank calls both gathers. Write the pre-inlet's
cells to `<name>_PRE.<iteration>.csv`. Update
`doc/user_guide/reference/outputs.rst`.

## 6. Work packages

Order: P0 first. P1 and P2 are independent of each other and can run in
parallel. P3 needs P1, P4 needs P0 to P3, and P5 needs P4.

### P0 Pre-inlet groundwork (tests and docs, no behaviour change)

**Tasks.**

1. Write a setup header, `tests/integration/preinlet_channel_setup.h`, that P2
   to P4 reuse. It builds the case's geometry, made small:
   - a box channel with walls in z, periodic in y;
   - an `Xneg` pre-inlet driven by a body force;
   - a channel driven by the inflow alone, against a pressure outlet, with the
     initial density gradient of 4.2 (D4);
   - a platelet as the test cell, so that the particle envelope (the window)
     can stay small.

   Tests in `tests/integration/test_preinlet_channel.cpp`:
   - `PreInlet.XnegChannelReceivesWholeCells`: a cell in the pre-inlet's
     window arrives in the channel whole after the transfer. It sits at its
     position plus `lengthN` dx, keeps its base ID, and its ID is offset by
     `number_of_cells`.
   - `PreInlet.CellAcrossThePeriodicSideArrivesWhole`: the same for a cell
     straddling y = 0.
   - `PreInlet.OneCopyPerLap`: the cell is moved round the pre-inlet by hand,
     with positions shifted across the seam and synchronised. The channel gets
     one copy per lap. IDs are unique, including negative ones, and the HDF5
     and CSV output write them.
   - `PreInlet.InletVelocityIsThePreInletVelocity`: after a few fluid-only
     steps, every inlet node of the channel has exactly the velocity of the
     same pre-inlet node.
   - `PreInlet.TransferBeforeParticleStepsOnly`: over a number of steps,
     transferring only before particle-update steps inserts the same cells
     (base IDs, counts) as transferring every step.
2. Docs:
   - `known_limitations.rst` "Pre-inlet": record that `Xneg` is tested in a
     plane channel;
   - the comment in `preInlet.h` (5.3);
   - the note in `pipeflow_with_preinlet.rst`, if P2 is not done.

**Acceptance.** The tests pass on 2 and 3 ranks and skip on 1. The unit and
validation suites are unchanged. The sanitizer build is clean.

**Gate.** If `Xneg` fails in a way that a local fix in `preInlet.cpp` does not
solve, stop and report. D1(b) is the fallback.

### P1 Open boundaries (D3a)

**Tasks.** Section 5.1. Also document how open boundaries behave in
`concepts/scalars.rst`, `advanced_cases/repulsion.rst` and
`reference/hemocell_api.rst`.

**Acceptance.** The tests of 5.1 pass, and the regression checkpoints are
identical.

### P2 Seeding the channel (D2a)

**Tasks.** Section 5.2.

**Acceptance.** The tests of 5.2 pass, and the pre-inlet drivers are
unchanged.

### P3 The thrombus model with a pre-inlet

**Tasks.**

1. Write `tests/integration/test_preinlet_thrombus.cpp` on the P0 setup. It
   adds `<porousMedium>`, `<scalars>`, `<reactions>`, tethered binding and an
   injury patch in the channel, and runs on 2 and 3 ranks. It checks that:
   - the run completes without a hang or a fatal error;
   - deposits, clot walls and binding occur in the channel only;
   - pre-inlet platelets are never flagged or tethered;
   - fibrinogen stays at the inlet value at the inlet, and with no reactions,
     a thrombin pulse leaves through the outlet (its total falls to near 0);
   - what rank 0 logs and writes (bound cells, clot-wall count, scalar totals,
     clamp counts) equals the sums over the channel's blocks (G7);
   - output does not change the state, as `Thrombus.*` checks;
   - a restart from a checkpoint with `PRE_*`, porous-medium and scalar files
     continues to round-off (D12), on the same rank count and on 2 → 3 ranks.
2. Fix what fails. Stop and report if a fix needs more than local changes.
3. Implement D7a (5.4).
4. Docs. In `known_limitations.rst` (Pre-inlet; Thrombus model, "Not combined
   with"), `binding.rst:152`, `scalars.rst:174` and `porous_medium.rst:186`,
   replace "not in a pre-inlet" with: the fields cover the channel; the
   pre-inlet has none; tested together with a pre-inlet.

**Acceptance.** The new tests pass on 2 and 3 ranks. `Thrombus.*`,
`Binding.*`, `Tethering.*`, `Scalars.*`, `Reactions.*` and `PorousMedium.*`
are unchanged on 1 and 2 ranks.

### P4 The case

**Tasks.**

1. Create `cases/thrombus_preinlet/` with:
   - `CMakeLists.txt` (from `examples/template`), `config.xml`,
     `thrombus_preinlet.cpp` and `README.md`;
   - `RBC.xml` and `PLT.xml`, copied from `thrombus_channel`;
   - `RBC.pos`, `PLT.pos`, `RBC_domain.pos` and `PLT_domain.pos`.

   Register it with `add_subdirectory` in `cases/CMakeLists.txt`, and add the
   binary to `.gitignore`.
2. Write the driver as in 4.5.
3. Run the smoke run on 2 ranks (1 pre-inlet rank, 1 channel rank). For this
   reason `config.xml` sets no `pABx`/`mABx`: a split for 8 ranks would be
   fatal on 2. The README says how to set them.
4. **Pilot A:** 8 ranks, 10 ms (264k steps, about 3 h). Measure, per ms:
   - red blood cells and platelets in the channel;
   - platelets entering on the bottom wall (centre within 2.5 µm of the wall,
     at x = 13 µm);
   - platelets crossing x = 25 µm in the patch's lanes;
   - cells near the outlet over time, to detect any cell held there;
   - the inlet velocity profile against the pre-inlet's;
   - the mean velocities;
   - the density along the channel: a linear drop with no lasting oscillation
     after the start, and how the pressure drop changes as the clot grows;
   - the cost per step and per part (profiler entries
     `applyPreInletParticleBoundary`, `applyPreInletVelocityBoundary`);
   - the first tethering and binding events.
5. **Gate:** report the pilot to the maintainer: the supply rate and its
   trend, the outlet, the cost. The maintainer decides `tmax`, and any change
   to the platelet count or the sizes, before the full run.

**Acceptance.**

- The smoke run passes.
- The pilot has no error, NaN or clamp.
- The channel is filled at t = 0.
- No cell is held at the outlet.
- The supply measurements are reported.

### P5 Full run and docs

**Tasks.**

1. Run 45 ms on 8 ranks (about 13 to 14 h, 35 GB). Report the results as the
   `thrombus_channel` README does:
   - an event table;
   - the aggregate at 15 and 45 ms;
   - the chemistry;
   - the supply over time;
   - the velocities;
   - the cost.
2. Write the docs:
   - `README.md` and `doc/user_guide/cases/thrombus_preinlet.rst` (with movie
     notes on the `_PRE` series);
   - the toctree in `hemocell_cases.rst`;
   - `CHANGELOG.md`;
   - the `cases/` row in `AGENTS.md`.
3. Compare with `thrombus_channel`, which has the same parameters: supply,
   bound platelets, aggregate. State these as observations, not validation.

## 7. Tests and verification

| Change | Run |
|---|---|
| Every library change | Unit and validation suites on 1 and 2 ranks (`ctest`). The new `PreInlet*` tests on 2 and 3 ranks (`mpirun -n 3 build/hemocell_test --gtest_filter='PreInlet*'`). The `sanitize` and `debug` presets. The driver smoke run. `git clang-format`. |
| P1, P2 | Unchanged drivers produce identical checkpoints (5.1, 5.2) |
| P3 | `Thrombus.*`, `Binding.*`, `Tethering.*`, `Scalars.*`, `Reactions.*`, `PorousMedium.*` on 1 and 2 ranks; the new test on 2 and 3 |
| P4, P5 | Smoke run, pilot, full run |

CTest's `mpi` label runs 2 ranks, which with a pre-inlet means one rank per
part. The decomposition of each part into several blocks is covered only by
3-rank runs. `HEMOCELL_TEST_MPI_RANKS` applies to the whole suite, so add a
separate 3-rank CTest entry for `PreInlet*`.

## 8. Rules for the implementing agents

- `AGENTS.md` applies throughout:
  - C++11 in the library;
  - collective calls in the same order on all ranks, the pre-inlet's
    included;
  - no new global state (the open boundaries live in `HemoCell`);
  - units documented at every interface;
  - docs and `CHANGELOG.md` updated with behaviour.
- Stop and report at the gates: P0 (`Xneg`), P3 (thrombus model with a
  pre-inlet) and P4 (pilot). Do not work around a failing test by changing the
  case.
- Do not widen any tolerance. The case's parameters are illustrative, and the
  case labels them so.
- Commit only when the maintainer asks.

## 9. Risks and open questions

| | Risk | Mitigation |
|---|---|---|
| R1 | The supply is not steady: the pre-inlet's initial wall layer of platelets may leave the wall within tens of ms. The supply then settles at the pre-inlet's own distribution, possibly lower. | Measure it (P4); add platelets or accept it |
| R2 | Even through an open outlet, a cell disappears at once when one vertex reaches the outlet node, and its forces disappear with it. This causes a local flow transient. With D3b, cells may also be held at the outlet. | Keep the patch at least 15 µm from the outlet; check in the pilot |
| R3 | Received cells with a vertex in the inlet plane are deleted and received again until they have passed. The movie shows flicker within 1 µm of the inlet. | Document it |
| R4 | Flow-rate control (D4) changes the shear at a growing clot compared with `thrombus_channel`, so results also differ for that reason. | State it in the README |
| R5 | Load imbalance between the parts: the rank split follows the node counts only. | Pilot; set `pABx`… or the rank count |
| R6 | The untested combination may need fixes in the thrombus modules. | P3 gate |
| R7 | IDs after about 100 laps (G8). | `setSystemPeriodicityLimit(0, …)` for runs longer than ~300 ms |
| R8 | The seed and the cells that enter at t = 0 come from different packings: a seam at 13 to 14 µm, with fewer cells there for a few ms. | Accept it |
| R9 | Entering cells are placed 1.5 µm upstream of the periodic continuation (3.1). | Document it |
| R10 | With no body force in the channel (D4), density carries the pressure gradient: about 1e-4 here. Longer or more resistive geometries raise it, and the compressibility error with it. | The log gives the pressure drop and density range (4.5); check them when the geometry changes |
| R11 | The channel starts in a state that is only approximately consistent: the density gradient matches the cell-free flow, but cells, and later the clot, need a larger one. An acoustic transient follows while it adjusts. | Initial gradient (4.2); the pilot checks that the transient dies out |

## 10. Out of scope

- other channel geometries, such as a bifurcation with several outlets. The
  set-up allows them (D4, 4.2), but this plan builds the straight channel only;
- pulsatile inflow;
- load balancing;
- pre-inlets on the y or z sides;
- convective outflow conditions;
- scalars inside the pre-inlet (plasma enters at fixed concentrations);
- changes to existing pre-inlet drivers beyond the docs;
- calibration of the thrombus model.
