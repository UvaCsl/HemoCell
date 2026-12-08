# Thrombus formation in a channel

A demonstrator of the thrombus model with blood. Red blood cells and
platelets flow between two parallel walls past an injured patch of the
bottom wall. Platelets that slide along the wall over the patch are tethered
to it (transient binding, the binding mode `tethered`) and bind once they
have been slow for a while; further platelets are tethered to the deposits
of the bound ones. The patch and the bound platelets produce thrombin;
thrombin turns fibrinogen into fibrin monomer, which polymerises into fibrin
where the shear is low; the densest material becomes clot walls. The run
covers 45 ms and writes output every 0.038 ms, 1201 frames for a movie.
`config_dt1e-7.xml` runs the same case with a 2.6 times larger time step:
faster, but with somewhat different results (see "Faster set-up").

All parameters of the injury, the binding, the porous medium, the scalars
and the reactions are **illustrative, not calibrated**: the rates are
accelerated by orders of magnitude so that the stages play out within
milliseconds of simulated time, while clot growth in vivo takes seconds to
minutes. The case shows how the parts work together with red blood cells; it
does not predict clot growth.

## What happens

The channel is 100 µm long (x), 30 µm wide (y) and 30 µm high (z): 200 x 60
x 62 nodes, `dx` = 0.5 µm, `tau` = 1, `dt` = 3.8e-8 s, periodic in x and y,
with bounce-back walls at the bottom and the top. A constant body force (a
pressure gradient) drives plane Poiseuille flow with a wall shear rate of
1000 1/s in plasma (`<wallShearRate>`): 7.5 mm/s in the centre and 5 mm/s
on average without cells. The flow starts from that profile. 232 red blood
cells (haematocrit 21 %) fill the channel above 4.8 µm; 60 platelets lie in
the 4 µm next to the bottom wall upstream of the patch, as if marginated by
the red blood cells (`RBC.pos`, `PLT.pos`). The injury is the bottom wall
under x 58 to 78 µm, y 5 to 25 µm (`<injury>`, read by the driver).

1. **Tethering.** The fluid nodes in front of the patch are anchors, 0.5 µm
   above the wall nodes. Platelet vertices within 0.35 µm of an anchor are
   pulled towards it (up to 20 pN each, `PLT.xml`). Only platelets lying
   flat on the wall come that close: the red blood cells push them against
   the wall repulsion (cutoff 0.7 µm), and they slide along the wall at 0.5
   to 0.7 mm/s with their lowest vertices 0.1 to 0.2 µm above the anchors.
   The patch sits just downstream of a few of them.
2. **Binding.** A platelet held with at least 3 vertices and slower than
   0.25 mm/s for 0.2 ms binds. It is removed and its volume becomes solid
   fraction 0.6 of the porous component `platelet` (Kozeny-Carman).
3. **Aggregation.** Nodes with a solid fraction of at least 0.5 are binding
   nodes, so the fluid nodes in front of a deposit are anchors as well, and
   they repel cells as walls do (`<bindingSolidFraction>`,
   `<repulsionSolidFraction>`).
4. **Thrombin.** Thrombin enters the fluid through the patch (5e-9 mol/(m^2
   s)) and is released by the bound platelets (0.2 mol/(m^3 s) at solid
   fraction 1); it is inhibited at 200 1/s. Over the bare patch it stays
   at about 3e-5 mol/m^3; in the deposits it reaches 3.3e-4 mol/m^3.
5. **Fibrin.** Thrombin cleaves fibrinogen (9e-3 mol/m^3 initially) into
   fibrin monomer at up to 100 1/s, through a Hill gate with half saturation
   2e-4 mol/m^3 (open in the deposits, nearly closed over the bare patch).
   Monomer decays at 100 1/s, so it stays near where it forms. Where it
   exceeds 2e-4 mol/m^3 and the shear rate is at most 200 1/s, fibrin
   deposits at 2000 1/s up to solid fraction 0.4 (Davies), consuming 5e-3
   mol/m^3 of monomer per unit solid fraction.
6. **Clot walls.** A node whose resistance reaches 1000 becomes a bounce-back
   wall: a fibrin node at 0.4, or a platelet deposit with some fibrin.

## Results

A run on 8 ranks gave the results below. It stopped at 15 ms and was
continued from its checkpoint. A run straight through agrees with it to
round-off at first, but differences grow among the cells, so individual
events can come at other times or places.

| Time | Event |
|---|---|
| 0.1 ms | the first platelet is tethered to the patch |
| 2.8 and 3.1 ms | the first two platelets bind, at the upstream edge of the patch |
| 4.4 ms | the first fibrin forms, next to the deposits |
| 7.3 ms | a third platelet binds, held by the patch and by the deposit of the second |
| 8.6 ms | the first clot wall |
| 9.7 ms | a fourth platelet binds |
| 12.2 ms | a platelet is tethered by a deposit alone, on top of the bound ones |
| 14.4 ms | a fifth platelet binds, held by the patch and by a deposit |
| 17.2 and 18.3 ms | two platelets bind on top of the deposits, 3 µm above the wall |
| 32.3 ms | a platelet binds against the downstream side of the aggregate |
| 34.4 ms | a platelet binds on top of the aggregate |
| 43.5 ms | a platelet binds on its own at the downstream end of the patch (x 76 µm) |

At 15 ms the aggregate is a mound about 3.5 µm long, 13 µm wide and 2.5 µm
high at the upstream edge of the patch. It holds 5 platelets on the wall
(9.2e-18 m^3 of platelet material, solid fraction 0.6), 3.5e-18 m^3 of
fibrin and 32 clot wall nodes. At 45.5 ms it is about 5.5 µm long (x 56.5
to 62 µm), 13.5 µm wide (y 6.5 to 20 µm) and 3.5 µm high, and it holds 9
platelets in two layers; the tenth lies on its own. There is 1.8e-17 m^3 of
platelet material and 2.1e-17 m^3 of fibrin. 351 clot wall nodes
(4.4e-17 m^3) fill most of the aggregate: platelet deposits where fibrin
raised the resistance, and fibrin at 0.4 between the deposits and the wall.

Fibrin forms only near the deposits. There, thrombin reaches
3.3e-4 mol/m^3 and fibrin monomer 2e-3 mol/m^3, and fibrinogen falls to
2.9e-3 mol/m^3 by 45 ms. Over the bare patch, thrombin stays at about
3e-5 mol/m^3 and monomer below the deposition threshold of 2e-4 mol/m^3.
The fibrin volume grows faster as the deposits grow: 1e-19 m^3 at 5.7 ms,
9e-19 m^3 at 9.5 ms and 3.5e-18 m^3 at 15 ms. After that it grows at a
nearly constant 6e-19 m^3 per ms, and the clot walls by about 10 nodes
per ms.

55 of the 60 platelets pass the upstream edge of the patch at least once,
38 of them within its width (y 5 to 25 µm). 27 of these pass with their
centre more than 2.5 µm above the wall. In the first 3 ms the cells slow
the flow to 0.61 of the cell-free channel; the flow then rises slowly to
0.65 to 0.67, and the aggregate leaves no visible trace in it. All 232 red
blood cells remain, and no reaction step was clamped.

At every output the log lists the free platelets and the mean velocity (in
m/s and relative to the channel without cells, `thrombus_channel`); the clot
walls, the tethered and bound platelets and the deposited volume
(`PorousMedium`); the amount and range of each species (`Scalars`); and the
clamps of the reaction step (`Reactions`). `csv/bound_cells.csv` holds the
bound and tethered platelets and the volume of each component over time.

## Running

From the repository root, then from this directory:

```bash
cmake --build build --target thrombus_channel --parallel 2
cd cases/thrombus_channel
mpirun -n 8 ./thrombus_channel config.xml
# restart from the last checkpoint (written every 50000 steps):
mpirun -n 8 ./thrombus_channel output/checkpoint/checkpoint.xml
```

On 8 ranks of an Intel Core Ultra 9 285K the run takes about 13 hours (0.036
to 0.040 s per step). It writes 40 GB of output (32 MB per output step) and
a 405 MB checkpoint. For a shorter run, lower `<sim><tmax>` in `config.xml`:
at 400000 (15 ms, 4 hours), five platelets have bound and the first clot
walls have formed. A restart reads the configuration from
`output/checkpoint/checkpoint.xml`; raise `<sim><tmax>` there to continue
the run. A restart writes into the same `output/` directory and appends to
`csv/bound_cells.csv` and to the `.xmf` collections.

## Faster set-up

`config_dt1e-7.xml` is `config.xml` with a time step of 1e-7 s instead of
3.8e-8 s, so `tau` = 1.82 instead of 1 (the time step of most red blood cell
cases of HemoCell). It needs 2.64 times fewer steps for the same simulated
time, and a step costs as much as with `config.xml`. So the 45.5 ms should
take about 5 hours on the 8 ranks above instead of 13 (an estimate from the
cost per step), and 15 ms (150000 steps) about 1.5 hours. It writes 29 GB of
output (911 output steps).

```bash
mpirun -n 8 ./thrombus_channel config_dt1e-7.xml
# restart from the last checkpoint (written every 35000 steps):
mpirun -n 8 ./thrombus_channel output_dt1e-7/checkpoint/checkpoint.xml
```

It differs from `config.xml` in:

- `<dt>`: 1e-7 s.
- `<porousMedium><wallResistance>`: 2640 instead of the default 1000. The
  resistance of a node per step, `nu dt / K`, grows with `dt`. 2640 keeps
  the permeability at which nodes become clot walls at 4.2e-17 m^2, as in
  `config.xml`. With the default, nodes would become clot walls at 2.6 times
  that permeability, so sooner.
- `<sim>`: the iteration counts of 45.5 ms, an output every 0.05 ms and a
  checkpoint every 3.5 ms.
- `<outputDirectory>`: `output_dt1e-7`, apart from the output of
  `config.xml`.

Everything else is in SI units and converts itself: the driving force, the
tethers and the arrest time, the rates and the diffusivities. The material,
particle and scalar intervals stay as they are. A run with the red blood
cell material updated every 5 steps instead of 20 gave the same results to
four digits and took 22 % longer per step. A checkpoint of one set-up does
not restart the other, because the checkpoint records `dt`.

A run to 15 ms on 8 ranks was compared with the run of `config.xml`
("Results"). It ran stably: no cell was deleted, no value became NaN, no
reaction step was clamped, and all 232 red blood cells remained. The 45.5 ms
of this set-up have not been run. The larger `tau` changes the results:

| At 15 ms | `config.xml` (`tau` = 1) | `config_dt1e-7.xml` (`tau` = 1.82) |
|---|---|---|
| mean flow, relative to the channel without cells | 0.65 | 0.71 |
| mean area strain of the red blood cells | 1.8 % | 1.2 % |
| bound platelets (times of binding) | 5 (2.8, 3.1, 7.3, 9.7, 14.4 ms) | 5 (2.7, 3.3, 8.7, 9.3, 12.9 ms) |
| thrombin in the domain | 1.6e-20 mol | 1.6e-20 mol |
| first fibrin | 4.4 ms | 4.5 ms |
| fibrin | 3.4e-18 m^3 | 1.7e-18 m^3 |
| first clot wall; clot wall nodes | 8.6 ms; 31 | 9.4 ms; 16 |

- **Higher flow.** The flow is about 10 % faster from the first millisecond
  on, and the red blood cells deform less. Without cells, BGK with
  bounce-back walls makes this 60-node channel only 0.35 % faster at
  `tau` = 1.82, so the difference comes with the cells.
- **Same binding.** The same five platelets bind by 15 ms, at the same
  places at the upstream edge of the patch (within 0.6 µm), at times up to
  1.5 ms apart (the first two in the other order).
- **Less fibrin.** Fibrin starts at the same time but grows more slowly:
  from 7 ms on there is 0.4 to 0.5 times as much, and half the clot walls
  at 15 ms. Fibrin deposits only where the shear rate is at most 200 1/s,
  so it probably reacts to the changed flow around the deposits.

These are effects of `tau`, not of the time step as such. The errors of BGK
near walls and in the porous medium grow with `tau`, and the validations of
the porous medium hold at `tau` = 1 and only record the errors at 1.82 (user
guide, "Known limitations"). Use `config.xml` for results and
`config_dt1e-7.xml` to try out changes quickly. Compare runs only at the
same `tau`.

A larger time step does not work. At 1.5e-7 s (`tau` = 2.48), the platelets
tethered at the patch oscillated, moving at 8 to 18 mm/s and stretched by up
to 20 % in area. They never slowed enough to bind, and none bound in 15 ms.
Palabos also warns that the lattice viscosity (0.66) is outside its stable
range.

## Making a movie

`output/` holds `RBC.xmf`, `PLT.xmf` and `Fluid.xmf`, each with every output
step. Open them in ParaView (*XDMF Reader* or *Xdmf3 Reader*):

- `PLT.xmf` as a surface coloured by `Arrest Count`: 0 for free platelets,
  rising while a platelet is tethered and slow; a platelet disappears at the
  step it binds.
- `RBC.xmf` as a surface. The red blood cells hide the wall; a *Clip* by the
  plane y = 15 µm (normal y) shows a half channel and the patch beneath.
  Cells that cross a periodic boundary are drawn whole, partly outside the
  domain.
- `Fluid.xmf`: *Threshold* on `BindingSites` at 1 shows the patch and the
  deposits; *Threshold* on `SolidFraction_platelet` above 0, coloured by
  `SolidFraction_fibrin`, the platelet deposits and their fibrin;
  *Threshold* on `SolidFraction_fibrin` above 0.01 all fibrin; *Threshold*
  on `ClotWall` at 1 the clot walls.
- A *Slice* normal to y through the patch coloured by `Scalar_thrombin` or
  `Scalar_fibrinMonomer` (log scale), or by `Velocity`, shows the chemistry
  and the flow around the deposit.

*File > Save Animation* writes one image per output step; with images named
`frame.0000.png` and so on,

```bash
ffmpeg -framerate 25 -i frame.%04d.png -c:v libx264 -pix_fmt yuv420p thrombus_channel.mp4
```

makes a 48 s movie of the 1201 frames.

## Files

- `thrombus_channel.cpp`: the driver. It sets up the Poiseuille flow, the
  cells with wall repulsion, the injury patch and the outputs.
- `config.xml`: the domain, the flow, `<injury>`, the porous medium, the
  scalars and the reaction rules.
- `config_dt1e-7.xml`: the same with `dt` = 1e-7 s, for faster runs (see
  "Faster set-up").
- `RBC.xml`, `PLT.xml`: the cell models; `PLT.xml` holds the binding
  settings (`<Binding>`, mode `tethered`).
- `RBC.pos`, `PLT.pos`: the cells, packed periodically in x and y with
  `tools/packCells`, from this directory:

  ```bash
  ../../tools/packCells/packCells 100 30 25 --rbc 232 --walls z --offset 0 0 4.8 --seed 11
  mv RBC.pos RBC.pos.keep
  ../../tools/packCells/packCells 58 30 4 --plt 60 --walls xz --offset 0 0 0.5 --seed 12
  mv RBC.pos.keep RBC.pos
  ```

## Changing the case

- The patch and the thrombin flux are in `<injury>`. Platelets lying flat on
  the wall move about 0.6 µm per millisecond at 1000 1/s, so only those
  within about 25 µm upstream of the patch reach it on the wall within the
  run; many leave the wall and pass the patch higher up. With another
  `PLT.pos`, place the patch just downstream of platelets lying flat on the
  wall.
- The wall shear rate is `<parameters><wallShearRate>`; the log states the
  body force and the centre velocity. At higher rates, check the CFL bound
  of the scalars that the log states.
- The tethers are set in `<Binding>` of `PLT.xml`. Their range, 0.35 µm, is
  larger than the dx / 2 that `cases/platelet_tethering` uses: at 0.25 µm
  the sliding platelets held 1 or 2 vertices at a time, too few to be
  tethered, and none bound. A held platelet therefore flattens a little
  against the wall. The arrest speed is half the speed of the free
  platelets along the wall. The rates are in
  `<reactions>`, the materials in `<porousMedium>`. The set-up log states
  every rule, the resistance of each component and the tethers in lattice
  units. A rate constant `k` with `k * stepEvery * dt > 1` is a fatal error.

## Limitations

See the user guide (Concepts: porous medium, platelet binding, scalars,
reaction rules) and "Known limitations". The main ones:

- bound platelets are removed and become porous material, so the clot does
  not deform, contract or embolise; the tethers are a force law, not bonds;
- the platelets start next to the wall: the run is far too short for
  margination, and the number of platelets reaching the patch is set by the
  packing, not by transport;
- the scalars pass through cell membranes, and the concentration boundary
  layer at the patch is thinner than one node;
- periodic in x and y: what leaves downstream comes back upstream, as if
  there were a row of injuries 100 µm apart.
