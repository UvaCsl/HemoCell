# Tethered platelets in shear flow

A small demonstration of transient binding (the binding mode `tethered`).
Two platelets lie on the bottom wall of a channel in shear flow: one over a
stripe of binding sites, one over the bare wall. The first is tethered to the
anchor nodes in front of the stripe, slows down and binds once it has been
slow for the arrest time; the second moves on. The binding settings in
`PLT.xml` are **illustrative, not calibrated**: the arrest speed and time are
scaled to the millisecond the case covers, while translocation of platelets
in vivo lasts seconds.

## What happens

The domain is a 24 x 12 x 10 µm channel (48 x 24 x 20 nodes, `dx` = 0.5 µm,
`tau` = 1), periodic in x and y, with Couette flow at 2000 1/s between the
bottom wall and a moving top wall. The bottom wall nodes with y from 0 to
6 µm are binding sites (`<stripe>`); the fluid nodes in front of them are the
anchors of the tethers. Both platelets start at x = 6 µm with their flat side
0.05 µm above the anchor plane, one at y = 3 µm (over the stripe), one at
y = 9 µm (over the bare wall).

1. **Capture.** The vertices of the first platelet within 0.25 µm of an
   anchor are pulled towards it (up to 20 pN each); about 10 are held. The
   wall repulsion keeps them just outside the anchor plane.
2. **Slowing down.** It tilts over its held vertices and slows down from
   1.3 mm/s to 0.5 mm/s at 0.27 ms and 0.2 mm/s at 0.46 ms. The second
   platelet moves at 1.2 to 1.7 mm/s throughout.
3. **Arrest.** Once it is slower than 0.5 mm/s (`<arrestSpeed>`), its arrest
   counter runs, one count per binding step (every 5 iterations); after
   0.2 ms (`<arrestTime>`, 1056 counts) it binds, at about 0.47 ms.
4. **Deposit.** The bound platelet is removed and its volume becomes solid
   fraction 0.6 of the porous component `platelet` (1.6e-18 m^3 in 21 nodes).

A run of 30000 steps (1.1 ms) takes about 20 s on 4 cores.

The log reports at every output the free platelets, and (`PorousMedium`) the
tethered and bound platelets. `csv/bound_cells.csv` holds the bound platelets
and the tethered ones (`tethered_PLT`) over time, `csv/PLT.<iteration>.csv`
the position and velocity of each platelet.

## Running

From the repository root, then from this directory:

```bash
cmake --build build --target platelet_tethering --parallel 2
cd cases/platelet_tethering
mpirun -n 4 ./platelet_tethering config.xml
# restart from the last checkpoint (written every 15000 steps):
mpirun -n 4 ./platelet_tethering output/checkpoint/checkpoint.xml
```

Open `output/PLT.xmf` in ParaView and colour the platelets by `Arrest Count`
or by the magnitude of `Repulsion force` (wall repulsion and adhesion);
`output/Fluid.xmf` shows the binding sites (`BindingSites`) and, after the
binding, the deposit (`SolidFraction_platelet`). The user guide (Tutorials,
"Tethered platelets in shear flow") explains more.

## Files

- `platelet_tethering.cpp`: the driver. It sets up the Couette flow, the
  binding stripe, the platelets with wall repulsion and the outputs.
- `config.xml`: the domain, the flow, `<stripe>` (read by the driver) and the
  porous medium that receives the bound platelet.
- `PLT.xml`: the platelet model and its binding settings (`<Binding>`).
- `PLT.pos`: the two platelets.

## Limitations

See the user guide (Concepts, "Platelet binding", "Transient binding") and
"Known limitations". The main ones:

- the tethers are a force law, not bonds: no stop-and-go motion, no
  force-dependent rupture, no activation;
- the friction term is off: within its stability bound it changes the speed
  of a platelet by about 1 %;
- the anchors form a grid of spacing `dx`, so how strongly a platelet is held
  depends on the direction of the flow relative to the lattice;
- the speed along the wall depends on the stand-off set by the tether force
  and the wall repulsion, as lubrication is not resolved.
