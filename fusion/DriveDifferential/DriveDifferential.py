"""DriveDifferential: plays the two-stage cycloid wheg differential in Fusion by setting every joint angle from the
kinematic equations each frame. No motion links needed (delete or suppress them, they'd fight the script).

Inputs, same idea as cycloidal_drive_sim.py:
    i1 = locomotion motor, drives hub 1 (wheel):            o1 = i1
    i2 = servo, drives ring 1 through Q (N_Q / N_R1e):       R1 = -(N_Q / N_R1e) * i2
Each cycloid stage:  (disc - E) = (zp / zc) * (ring - E),   hub = disc
    stage 1:  o1 - E = k (R1 - E)          ->  E  = zp*R1 - zc*o1
    stage 2:  o2 - E = k (0 - E)  (ring 2 fixed)  ->  o2 = -E / zc
    so        o2 - o1 = -k * R1            the blade opening only follows the servo

Joints: JOINTS below lists each revolute or cylindrical joint (only the rotation is driven) by its browser name as (moving part, part it's measured from).
Each joint gets set to angle(moving) - angle(reference), so joints can hang off the ground, a ring or the sleeve.
Part angles: R1 ring 1, R2 ring 2 (fixed, 0), E sleeve, O1 hub 1 = disc 1, O2 hub 2 = disc 2, G ground/shaft (0).
All angles are 0 at the as-built position, so build the joints with the parts where the script put them
(stage 2 already turned 180 deg). Ring 2 and the main shaft stay grounded / rigid.

Fusion picks each joint's positive direction from how it was made, so if a part turns the wrong way (lobes cut
into pins, output pins drift in their holes), flip its sign in SIGN and run again. It puts every joint back to 0
at the end.

Install like CycloidStage: Utilities > Add-Ins > Scripts and Add-Ins, "+", pick this folder, Run, with the
assembly open.
"""
import math
import time
import traceback

import adsk.core
import adsk.fusion

# ------------------------------------------------------------------ settings (edit these)
ZP = 11                 # ring pins per stage (same in both stages, that's what makes it decouple)
NQ, NR1E = 50, 50       # servo gear Q and ring 1 external teeth
JOINTS = {              # joint name in your browser: (moving part, part it's measured from)
    'Ring 1 to Shaft':  ('R1', 'G'),
    'Sleeve to Ring 1': ('E',  'R1'),
    'Disk to Sleeve':   ('O1', 'E'),
    'Hub 1 to Ring':    ('O1', 'R1'),
    'Disk 2 to Sleeve': ('O2', 'E'),
    'Hub 2 to Ring 2':  ('O2', 'R2'),
}
SIGN = {name: 1 for name in JOINTS}   # flip any to -1 if that part turns the wrong way, e.g. SIGN['Hub 1 to Ring'] = -1

DURATION = 14.0         # seconds of playback
FPS = 30
WHEEL_SPEED = 0.12      # hub 1 speed while driving, rev/s (slowed down so you can see it)
SERVO_DEG = 120.0       # servo travel to open the blades


def smoothstep(t, t0, t1):
    s = min(max((t - t0) / (t1 - t0), 0.0), 1.0)
    return s * s * (3 - 2 * s)


def input_profiles(frames, servo_on):
    """Same storyline as the Python sim: drive, open the blades while driving, hold, slow and reverse with the
    blades held, close them while reversing. Time runs 0..14 s scaled onto DURATION."""
    i1s, i2s, i1 = [], [], 0.0
    dt = 14.0 / frames
    for f in range(frames + 1):
        u = f * dt
        i1s.append(i1)
        i1 += WHEEL_SPEED * 2 * math.pi * (1 - 2.2 * smoothstep(u + dt / 2, 7.5, 9.0)) * dt
        i2s.append(math.radians(SERVO_DEG) * (smoothstep(u, 2.0, 4.5) - smoothstep(u, 10.0, 12.5)) if servo_on else 0.0)
    return i1s, i2s


def angles(i1, i2):
    zc = ZP - 1
    k = ZP / zc
    o1 = i1
    r1 = -(NQ / NR1E) * i2
    e = ZP * r1 - zc * o1
    o2 = -e / zc
    assert abs((o1 - e) - k * (r1 - e)) < 1e-9 and abs((o2 - e) - k * (0 - e)) < 1e-9
    return {'G': 0.0, 'R1': r1, 'R2': 0.0, 'E': e, 'O1': o1, 'O2': o2}


def find_joints(root):
    found = {}
    pools = [root.joints, root.asBuiltJoints]
    for name in JOINTS:
        for pool in pools:
            j = pool.itemByName(name)
            if j:
                found[name] = j
                break
    return found


def run(context):
    ui = None
    try:
        app = adsk.core.Application.get()
        ui = app.userInterface
        design = adsk.fusion.Design.cast(app.activeProduct)
        if not design:
            ui.messageBox('Open the assembly first.')
            return
        root = design.rootComponent
        js = find_joints(root)
        missing = [n for n in JOINTS if n not in js]
        if missing:
            names = [j.name for j in root.joints] + [j.name for j in root.asBuiltJoints]
            ui.messageBox('Missing joints: ' + ', '.join(missing) + '\n\nJoints in this design:\n' + '\n'.join(names)
                          + '\n\nRename yours or edit JOINTS at the top of DriveDifferential.py.')
            return
        # revolute, cylindrical and pin-slot joints all have a rotation value; only that is driven, any slide is left alone
        turning = (adsk.fusion.JointTypes.RevoluteJointType, adsk.fusion.JointTypes.CylindricalJointType,
                   adsk.fusion.JointTypes.PinSlotJointType)
        bad = [j.name for j in js.values() if j.jointMotion.jointType not in turning]
        if bad:
            ui.messageBox('These need to be revolute, cylindrical or pin-slot joints: ' + ', '.join(bad))
            return

        def apply(a):
            for name, j in js.items():
                moving, ref = JOINTS[name]
                j.jointMotion.rotationValue = SIGN[name] * (a[moving] - a[ref])

        frames = int(DURATION * FPS)
        i1s, i2s = input_profiles(frames, True)
        t0 = time.time()
        for f in range(frames + 1):
            t = f / FPS
            apply(angles(i1s[f], i2s[f]))
            app.activeViewport.refresh()
            adsk.doEvents()
            lag = t - (time.time() - t0)
            if lag > 0:
                time.sleep(lag)
        a = angles(0.0, 0.0)
        apply(a)
        app.activeViewport.refresh()
        ui.messageBox('Done. Blade opening o2 - o1 followed only the servo the whole time.')
    except Exception:
        if ui:
            ui.messageBox('DriveDifferential failed:\n{}'.format(traceback.format_exc()))
