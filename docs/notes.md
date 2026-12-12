# Cycloid wheg differential: notes

Where this stands as of 2026-12-12, so it can be picked back up later for printing and testing.

## What it is

The RobCib transformable wheel uses a two-input, two-stage planetary differential (Bravo Algaba, del Cerro, Barrientos, Machines draft): the motor turns the wheel, the servo opens the blades, and the blade opening only follows the servo. This repo is a cycloid version of the same topology.

| | planetary (as built) | cycloid (this repo) |
|---|---|---|
| shared member | sun S16 | eccentric sleeve with two cams 180 deg apart |
| stage 1 | P1 x3 on C1 (= wheel), R1 38 internal / 50 external driven by Q50 | disc 1 -> hub 1 (= wheel), pin ring 1 driven by Q |
| stage 2 | P2 on C2 (= blades), R2 38 fixed | disc 2 -> hub 2 (= blades), pin ring 2 fixed |
| decoupling needs | N_R2 = N_R1i | same pin count both stages (z_c1 = z_c2) |
| K = (o2 - o1) / servo | 38/54 = 0.704 | z_p/z_c * N_Q/N_R1e = 11/10 = 1.1 |
| internal speed | sun at 3.375x wheel | eccentric at z_c = 10x wheel |

## Equations

Per cycloid stage, with z_c = z_p - 1 and k = z_p / z_c:

    (disc - E) = k (ring - E),     hub = disc

    stage 1:  o1 - E = k (R1 - E)        ->  E  = z_p R1 - z_c o1
    stage 2:  o2 - E = k (0 - E)         ->  o2 = -E / z_c
    so        o2 - o1 = -k R1            blades only follow ring 1 (the servo)

with R1 = -(N_Q / N_R1e) * servo and o1 = motor. Checked in the sim every frame and in DriveDifferential to 1e-15.

Disc profile (disc frame, ring centre at (-e, 0)), t from 0 to 2 pi, N = z_p:

    x = R cos t - r_r cos(t + psi) - e cos(N t)
    y = -R sin t + r_r sin(t + psi) + e sin(N t)
    psi = atan2(sin((1 - N) t), R/(e N) - cos((1 - N) t))

Clearance c: replace r_r by r_r + c (equidistant offset). That's `cyc_pclear` in the Fusion script and `--clear` in the force model.

## Geometry so far

| | default (sim / CAD) | 8 mm through-shaft version |
|---|---|---|
| ring pins z_p / disc lobes | 11 / 10 | 11 / 10 |
| pin circle R | 19 mm (same size as the 38T ring) | 21.75 mm |
| pin radius | 2 mm | 2 mm (3 mm better, see forces) |
| eccentricity e | 1 mm (K1 = e z_p / R = 0.58) | 1 mm, 1.5 better |
| disc bore | 4 mm radius | 10.5 mm radius (6702 bearing) |
| output pins | 6 x r 2 on R 9 | 6 x r 1.5 on R 14.5 |
| disc thickness | 8 mm | |
| clearance to pins | 0.1 mm | |

The 8 mm shaft fits the planetary easily (3.15 mm wall); the cycloid needs the larger layout.

## Contact forces (stall, 7.65 N*m on the output flange)

`python cycloidal_drive_sim.py --forces`, details and equations in README and `cycloid_forces.py`.

| | rigid (textbook) | elastic, 0.1 mm clearance |
|---|---|---|
| peak ring pin force | 276 N | 385 N |
| pins carrying load | 5-6 | 3-4 |
| peak Hertz at a pin (PA12 disc, steel pins) | 126 MPa | 153 MPa |
| eccentric bearing load | 1.23 kN | 1.34 kN |

Checks: rigid peak vs 4T/(K1 z_c R) = 278 N; input torque = T/z_c = 0.765 N*m; elastic with zero clearance comes back to 292 N.

Steel disc, 0.1 mm clearance: only 1-2 pins carry it, 789 N and 1.5 GPa. A metal disc needs tight clearance.

What moves the numbers (rigid, PA12):

- more e or more pins: lower pin force (F ~ 4T/(e z_p z_c)) but sharper lobes, so Hertz barely drops (e 1.6 makes it worse). Pair with bigger pins, keep K1 about 0.7-0.85.
- bigger pins: small help (126 -> 115 MPa at r 3).
- width: cleanest lever, p ~ 1/sqrt(b). 16 mm or two 8 mm discs per stage: 89 MPa.
- best combo tried (R 21.75, e 1.6, pin r 3, b 12): 186 N, 88 MPa.
- bearing load stays 1.1-1.2 kN whatever you do; only a bigger bearing helps.

Conclusion: geometry alone won't get a PA12 disc through stall. Options: metal discs, or limit stall torque (current limit / slip clutch); at top-speed torque (0.87 N*m) the baseline is about 40 MPa. No sourced contact limit for printed PA12 yet: get it from the datasheet or VDI 2736 before deciding.

## Fusion workflow

- `fusion/CycloidStage`: builds one stage from `cyc_*` user parameters (disc, ring = housing + pins as one grounded body, output hub + pins, main shaft, eccentric sleeve with cam 1 and optional cam 2 at 180 deg). Re-running rebuilds its own components; put `(keep)` in a component name to protect hand edits. Run it in a Hybrid design.
- Two stages: insert the stage design into an Assembly design (Insert into Current Design) rather than copy-pasting internal components.
- One stage with motion links (ring fixed): sleeve revolute on the shaft, disc revolute on the cam face, hub revolute about the centre; links sleeve:hub 360:-36 and sleeve:disc 360:-396. Use "Animate Joint Relationships" or a Motion Study, plain "Animate Joint" ignores links.
- Full differential: motion links can't do it (disc 1 depends on two inputs). `fusion/DriveDifferential` sets every joint each frame from the equations above. Joints are listed as (moving part, reference part); the current assembly uses Ring 1 to Shaft, Sleeve to Ring 1, Disk to Sleeve, Hub 1 to Ring, Disk 2 to Sleeve, Hub 2 to Ring 2 (revolute or cylindrical, only the rotation is driven). Delete motion links before running.

Gotchas we hit:

- New components were grounded to parent: the script now frees the moving parts.
- Contact ignores parts that start touching: the disc needs real clearance (`cyc_pclear`), and the pins had to be joined into the housing.
- A joint's positive direction depends on how it was made: fix with Reverse on a motion link, or `SIGN` in DriveDifferential. Test motor-only (`SERVO_DEG = 0`) then servo-only (`WHEEL_SPEED = 0`) to find which one.
- Two copies of the same part from different linked files: make sure each joint and link points at the visible one.
- Contact sets are kinematic only (no forces) and jittery with 11 pins; FEA wants zero clearance, motion wants a gap.

## Planned: belt drive on ring 1 (not built yet)

Ring 1 gets driven by a GT2 timing belt from its own motor instead of the Q gear. Plan, to pick up later:

- Cut GT2 teeth (2 mm pitch) straight onto ring 1's housing, with a flange each side. At the current size (pins end at R 21 mm) that needs about 80 teeth: pitch diameter 50.9 mm, roughly 3.7 mm of wall under the teeth. 70T leaves almost no wall.
- Motor pulley: bought GT2 20T (McMaster has models you can insert into Fusion). Stepper for the relative motion, NEMA 14 or 17.
- Belt: pick a stock closed-loop length, then set the centre distance from L = 2C + pi (D1 + D2)/2 + (D1 - D2)^2 / (4C). Slotted motor mount for tension.
- A belt doesn't reverse direction like the Q gear did: R1 = +(N_motor / N_ring) * motor, so K = (z_p/z_c)(N_motor/N_ring) = 1.1 x 20/80 = 0.275. About 3.6:1 on the relative output, ~0.5 deg per full step with a 1.8 deg stepper.
- Script idea: a `cyc_belt_T` parameter in CycloidStage that cuts the teeth and flanges on ring 1, checks the wall under the teeth, and sketches the motor pulley at the right centre distance for a given belt length.

Cover and miniaturising:

- Two-piece clamshell split across the axis, bolted through. Ring 2 part of / bolted into the housing, ring 1 on a thin bearing (printed bushing first try), window for the belt, covers carry the main shaft and hub 2 bearings.
- Shrink it through the `cyc_*` parameters. Steel dowel pins (2 or 3 mm) for ring and output pins, print only discs, rings and hubs. MR-series bearings (MR63, MR85, 683...). Printed floor is roughly R 12-15 mm with 2 mm dowels and e 0.6-0.8 mm; keep walls and pin gaps at 1 mm or more.
- Re-run `--forces` / `--hand-calc` at the new size with the real motor torque.

Other use: as a 2-DOF precision joint, put motor A on the eccentric (both outputs together, z_c reduction) and motor B on ring 1 (difference between outputs, about 1:1, so it needs its own reduction, e.g. the belt). Precision would also mean near-zero clearance and preloaded bearings.

## Next

- Add the CAD (Fusion .f3d/.f3z exports, plus STEP/STL for printing) under `cad/`.
- Connector piece on hub 2 so the relative motion o2 - o1 (the blade opening) can be used.
- Pick disc material / stall strategy from the force numbers above, then print and test.
- One Fusion nonlinear static run at the worst angle to check the force model.
- Belt drive, cover and miniaturised version (section above).

## Prior art (quick search, not a patent search)

- Cycloidal vehicle differentials (e.g. US10359099, US10563729, US10359098): a pair of cycloid drives arranged to let the left and right wheels turn independently. One input, two outputs, so it's the open-differential job, not two decoupled inputs.
- Two-stage "differential" cycloid reducers (ITRI US9005065, Blagojevic et al. 2011): stages compounded for a high ratio, one input and one output.
- US10670119 (pure rolling cycloids) mentions that the outputs of a differential cycloid pair "might be harvested independently".
- 2-DOF robot joints that pool two motors usually use bevel, spur or cable differentials.

How to search properly: Google Patents / Espacenet / Lens, by CPC class plus keywords, then follow citations, and read claims not abstracts. Classes: F16H 1/32 (cycloid / orbital gearing), F16H 48 (differentials), B25J 9/102 (robot reduction gears), B25J 17/0258 (2-DOF wrist joints). If filing is ever on the table, talk to UPM's tech transfer office before publishing.

Nothing found with this exact layout (shared eccentric, servo-driven pin ring, fixed second ring, decoupled relative output for a reconfigurable wheel), but that's a few searches, not a proper patent search.
