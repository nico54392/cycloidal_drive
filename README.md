# cycloidal_drive

Cycloid version of the RobCib wheg differential: a sim that runs it next to the original two-stage planetary, a Fusion 360 script that builds one cycloid stage, and DXF layouts.

Project notes (equations, numbers so far, Fusion workflow, gotchas, next steps, prior art): [docs/notes.md](docs/notes.md)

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

`--hand-calc` prints the plastic-disc failure checks step by step with the numbers filled in: ring pin force (textbook and from the model), Hertz contact at the worst pin (p0, contact width, subsurface shear 0.30 p0, first yield at p0 = 1.67 Y), output pin in its hole (conformal Hertz and projected bearing pressure), and the disc bore on the eccentric bearing, each with a safety factor. Y defaults to 48 MPa (HP MJF PA12 tensile strength); set your own with `--yield`.

```
python cycloidal_drive_sim.py --hand-calc
python cycloidal_drive_sim.py --hand-calc --width 16 --yield 45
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
- input shaft with the eccentric cam joined to it, sitting in the disc bore

Sizes are user parameters (`cyc_*`, Modify > Change Parameters). Edit them and run the script again: it deletes and rebuilds only the components it made, nothing else in the design. It refuses to build if the geometry doesn't work (K1 >= 1, pins overlapping, holes into the bore, shaft out of the cam...).

For the two-stage differential, duplicate the stage and rotate the second disc and cam 180 deg about the shaft.

### Playing the full differential

`fusion/DriveDifferential` drives the two-stage assembly from the same equations as the sim. Fusion's motion links can't do it (disc 1 depends on both the servo and the motor, and a link only ties two joints), so this script sets every joint angle each frame instead. Delete or suppress the motion links first.

Joints (revolute or cylindrical; only the rotation is driven) are listed in `JOINTS` at the top as `name: (moving part, part it's measured from)`, so they can hang off the ground, a ring or the sleeve; each is set to angle(moving) - angle(reference). The defaults match this set: `Ring 1 to Shaft`, `Sleeve to Ring 1`, `Disk to Sleeve`, `Hub 1 to Ring`, `Disk 2 to Sleeve`, `Hub 2 to Ring 2`. Angles are 0 at the as-built position. Ring 2 and the main shaft stay grounded. If a part turns the wrong way, set its `SIGN` entry to -1.

Why it decouples: with the shared eccentric E and the same pin count in both stages, `o1 - E = k (R1 - E)` and `o2 - E = -k E` (k = zp/zc), so `o2 - o1 = -k R1`: the blades only follow the servo.

## CAD layouts

`cad/` has R12 DXFs (mm, one layer per part), for Insert DXF in Fusion or any CAD:
- `cycloid_stage.dxf`: sim defaults (11 pins, R 19, e 1)
- `cycloid_stage_8mm_shaft.dxf`: R 21.75 with a 21 mm bore (6702 bearing) so an 8 mm shaft fits through
