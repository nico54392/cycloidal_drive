"""DriveDifferential: plays the two-stage cycloid wheg differential in Fusion by setting every joint angle from the
kinematic equations each frame. No motion links needed (delete or suppress them, they'd fight the script).

Inputs, same idea as cycloidal_drive_sim.py:
    i1 = locomotion motor, drives hub 1 (wheel):            o1 = i1
    i2 = servo, drives ring 1 through Q (N_Q / N_R1e):       R1 = -(N_Q / N_R1e) * i2
Each cycloid stage:  (disc - E) = (zp / zc) * (ring - E),   hub = disc
    stage 1:  o1 - E = k (R1 - E)          ->  E  = zp*R1 - zc*o1
    stage 2:  o2 - E = k (0 - E)  (ring 2 fixed)  ->  o2 = -E / zc
    so        o2 - o1 = -k * R1            the blade opening only follows the servo

Joints it expects (revolute, rename yours or edit JOINTS below). All angles are 0 at the as-built position, so
build the joints with the parts where the script put them (stage 2 already turned 180 deg).
    Ring 1 to Shaft      ring 1 about the centre axis               R1
    Sleeve to Shaft      eccentric sleeve about the centre axis     E
    Disk to Sleeve       disc 1 on cam 1                            o1 - E
    Hub 1 to Shaft       hub 1 about the centre axis                o1
    Disk 2 to Sleeve     disc 2 on cam 2                            o2 - E
    Hub 2 to Shaft       hub 2 about the centre axis                o2
Ring 2 and the main shaft stay grounded / rigid.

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
JOINTS = {              # role -> joint name in your browser
    'R1': 'Ring 1 to Shaft',
    'E':  'Sleeve to Shaft',
    'D1': 'Disk to Sleeve',
    'O1': 'Hub 1 to Shaft',
    'D2': 'Disk 2 to Sleeve',
    'O2': 'Hub 2 to Shaft',
}
SIGN = {'R1': 1, 'E': 1, 'D1': 1, 'O1': 1, 'D2': 1, 'O2': 1}   # flip any to -1 if that part turns the wrong way
OPTIONAL = {'R1'}       # without a Ring 1 joint the servo stays at 0 and only the motor side plays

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
    return {'R1': r1, 'E': e, 'D1': o1 - e, 'O1': o1, 'D2': o2 - e, 'O2': o2}


def find_joints(root):
    found = {}
    pools = [root.joints, root.asBuiltJoints]
    for role, name in JOINTS.items():
        for pool in pools:
            j = pool.itemByName(name)
            if j:
                found[role] = j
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
        missing = [JOINTS[r] for r in JOINTS if r not in js and r not in OPTIONAL]
        if missing:
            names = [j.name for j in root.joints] + [j.name for j in root.asBuiltJoints]
            ui.messageBox('Missing joints: ' + ', '.join(missing) + '\n\nJoints in this design:\n' + '\n'.join(names)
                          + '\n\nRename yours or edit JOINTS at the top of DriveDifferential.py.')
            return
        bad = [j.name for j in js.values() if j.jointMotion.jointType != adsk.fusion.JointTypes.RevoluteJointType]
        if bad:
            ui.messageBox('These need to be revolute joints: ' + ', '.join(bad))
            return

        def apply(a):
            for role, j in js.items():
                j.jointMotion.rotationValue = SIGN[role] * a[role]

        frames = int(DURATION * FPS)
        i1s, i2s = input_profiles(frames, 'R1' in js)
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
        held = '' if 'R1' in js else '\n(No Ring 1 joint found, so the servo stayed at 0: motor side only.)'
        ui.messageBox('Done. Blade opening o2 - o1 followed only the servo the whole time.' + held)
    except Exception:
        if ui:
            ui.messageBox('DriveDifferential failed:\n{}'.format(traceback.format_exc()))
