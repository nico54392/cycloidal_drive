# cycloidal_drive

Cycloid version of the RobCib wheg differential: a sim that runs it next to the original two-stage planetary, a Fusion 360 script that builds one cycloid stage, and DXF layouts.

## Sim

```
pip install numpy matplotlib
python cycloidal_drive_sim.py                  # window with the animation
python cycloidal_drive_sim.py --speed 3        # 3x faster
python cycloidal_drive_sim.py --save --gif     # MP4 + GIF instead of a window
python cycloidal_drive_sim.py --dxf stage.dxf  # 2D layout of one stage (mm), then exits
python cycloidal_drive_sim.py --zp 15 --ecc 0.8
```

## Contact forces

```
python cycloidal_drive_sim.py --forces                 # window with the force plot + a table in the terminal
python cycloidal_drive_sim.py --forces --forces-png f.png
python cycloid_forces.py --torque 3 --clear 0.05       # same thing standalone
```

For one stage over a full eccentric turn: every ring pin force, Hertz contact pressure at each pin (using the disc's local curvature), output pin forces, eccentric bearing load and input torque. Two models side by side:

- **rigid**: the classic textbook distribution (Malhotra & Parameswaran 1983, Blanche & Yang 1989, Gorla 2008, Sensinger 2010). Perfect profile, no clearance, load shared by lever arm. Self-checks: peak matches 4T/(K1 z_c R) and input torque comes out T/z_c.
- **elastic**: loaded tooth contact analysis like Li et al. (Machines 2022). Real clearance (`--clear`, same as `cyc_pclear`), nonlinear Hertz line-contact stiffness per pin, solves the disc rotation that carries the torque. Fewer pins share the load, so the peak goes up.

Defaults: 7.65 N*m on the output flange (stall case), 8 mm disc, PA12 disc (`--disc-E 1.8` GPa) on steel pins. Frictionless and quasi-static, no bearing/housing stiffness or disc bending. It's a first estimate; FEA at the worst angle checks it.

`--help` lists everything (pin circle, pin radius, eccentricity, bore, output pins...). It checks pin contact and the planet mesh as it runs.

## Fusion 360

`fusion/CycloidStage` is a script (standard library only). Utilities > Add-Ins > Scripts and Add-Ins, "+" next to My Scripts, pick the folder, Run.

It builds, as separate components:
- cycloid disc: real profile, centre bore, output holes, offset by e
- ring: housing with the ring pins joined into it, one grounded body
- output hub with the output pins joined to it, reaching down through the disc holes
- main shaft, plain, through everything
- eccentric sleeve riding on the main shaft, with the cam in the disc bore. It runs on past the hub by `cyc_ecc_ext` so it can drive the next stage, and with `cyc_cam2 = 1` it carries that stage's cam (180 deg round) at the far end

Sizes are user parameters (`cyc_*`, Modify > Change Parameters). Edit them and run the script again: it deletes and rebuilds only the components it made, nothing else in the design. It refuses to build if the geometry doesn't work (K1 >= 1, pins overlapping, holes into the bore, shaft out of the cam...).

Every part is its own component: activate it and edit its sketches and features like any Fusion part. Re-running the script throws those edits away unless the component's name contains `(keep)`; then the script leaves it alone and doesn't rebuild it.

For the two-stage differential, the sleeve's second cam is already 180 deg round; copy the disc, ring and hub up onto it and rotate the disc 180 deg.

## CAD layouts

`cad/` has R12 DXFs (mm, one layer per part), for Insert DXF in Fusion or any CAD:
- `cycloid_stage.dxf`: sim defaults (11 pins, R 19, e 1)
- `cycloid_stage_8mm_shaft.dxf`: R 21.75 with a 21 mm bore (6702 bearing) so an 8 mm shaft fits through
