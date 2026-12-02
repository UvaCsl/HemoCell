# Thrombus formation on an injury patch

A small demonstration of the thrombus model: porous medium, platelet binding,
passive scalars and reaction rules, all in one run. The parameters are
**illustrative, not calibrated**. The rate constants, the thrombin flux and the
platelet density are chosen so that every stage shows within about a
millisecond of simulated time. That accelerates the biochemistry by orders of
magnitude compared with clot growth in vivo (seconds to minutes). Do not read
the results as predictions.

## What happens

The domain is a 32 x 12 x 12 µm channel (64 x 24 x 24 nodes, `dx` = 0.5 µm,
`tau` = 1). It is periodic in x and y, with Couette flow at 1000 1/s between
the bottom wall and a moving top wall. 16 platelets lie within 4 µm of the
bottom wall.

1. **Injury.** A patch of the bottom wall (x 8 to 20 µm, y 2 to 10 µm,
   `<injury>`) holds binding sites, and thrombin enters the fluid through it
   (wall flux).
2. **Adhesion and aggregation.** Platelets that come within 0.75 µm of the
   patch bind (`PLT.xml`). Their volume becomes solid fraction 0.6 of the
   porous component `platelet` (Kozeny-Carman, resistance 11), and those
   nodes bind further platelets.
3. **Agonists.** Bound platelets produce thrombin and release ADP (`release`
   rules); both decay (`decay`). ADP is transported and written out; the
   binding does not read it.
4. **Fibrin.** Where thrombin exceeds 10 nM (1e-5 mol/m^3) and the shear rate
   is at most 200 1/s, fibrin forms (`deposition`, up to solid fraction 0.4,
   Davies law). On the bare patch the shear is too high, so fibrin forms
   under and inside the platelet deposits.
5. **Clot walls.** Nodes with platelets and fibrin reach the wall resistance
   (1000) and become bounce-back walls. The flow over the deposit slows.

A run of 40000 steps (1.5 ms) takes about 50 s on 4 cores. In the shipped run:

- 3 platelets bind at once;
- thrombin passes the threshold within 0.15 ms;
- the first clot walls form at 0.7 ms and there are 63 at the end;
- 6 platelets are bound at the end;
- the flow rate falls to 0.90 of the channel without deposits.

The log reports, at every output, the free platelets and the flow rate
(`thrombus_example`); the clot walls, pending nodes and bound platelets
(`PorousMedium`); the amount and range of each species (`Scalars`); and the
clamps of the reaction step (`Reactions`). `csv/bound_cells.csv` holds the
bound platelets and the deposited volume of each component over time.

## Running

From the repository root, then from this directory:

```bash
cmake --build build --target thrombus_example --parallel 2
cd cases/thrombus_example
mpirun -n 4 ./thrombus_example config.xml
# restart from the last checkpoint (written every 20000 steps):
mpirun -n 4 ./thrombus_example output/checkpoint/checkpoint.xml
```

Output goes to `output/` (`output_0`, ... if it exists). Open `Fluid.xmf` and
`PLT.xmf` in ParaView. The user guide (Tutorials, "Thrombus formation on an
injury patch") explains what to look at.

## Files

- `thrombus_example.cpp`: the driver. It sets up the Couette flow, the
  patch's binding sites and thrombin flux, the platelets and the outputs.
- `config.xml`: the domain, `<injury>` (read by the driver),
  `<porousMedium>`, `<scalars>`, `<reactions>`.
- `PLT.xml`: the platelet model and its binding settings.
- `PLT.pos`: the initial platelets, from
  `tools/packCells/packCells 16 11 3.4 --plt 16 --walls xyz --offset 6 0.5 0.6 --seed 6`.

## Limitations

See the user guide page and "Known limitations". The main ones:

- bound platelets are removed and become porous material, so the clot does
  not deform or embolise;
- binding is immediate, with no activation by ADP or thrombin;
- the concentration boundary layer at the patch is thinner than `dx`;
- the clot surface is a staircase of nodes;
- there are no red blood cells to push platelets towards the wall.
