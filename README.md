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

## CAD layouts

`cad/` has R12 DXFs (mm, one layer per part), for Insert DXF in Fusion or any CAD:
- `cycloid_stage.dxf`: sim defaults (11 pins, R 19, e 1)
- `cycloid_stage_8mm_shaft.dxf`: R 21.75 with a 21 mm bore (6702 bearing) so an 8 mm shaft fits through
