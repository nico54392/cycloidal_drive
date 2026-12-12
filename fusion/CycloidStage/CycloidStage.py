"""CycloidStage: builds one cycloid drive stage in Fusion 360 from user parameters.

What it makes (millimetres, ring centre on the origin, eccentric at 0 deg so the disc centre sits at (+e, 0)):
    Cycloid disc      profile from the closed-form equations (same as cycloidal_drive_sim.py), centre bore, output holes
    Ring              housing with the z_p ring pins joined into it (one grounded body)
    Output hub        flange plate just above the disc with the output pins joined to it (one body); the pins
                      reach down through the disc holes. Centre hole clears the input shaft.
    Main shaft        plain centre shaft running through everything
    Eccentric sleeve  hollow sleeve riding on the main shaft, with the stage's cam joined to it (one body). The cam
                      sits in the disc bore, offset by e: it's the cycloid's stand-in for the sun. The sleeve runs
                      on past the hub by cyc_ecc_ext so it can drive the next stage; with cyc_cam2 = 1 it also gets
                      that stage's cam, 180 deg round, at its far end.

How to change it: Modify > Change Parameters, edit the cyc_* values, then run the script again. It deletes only
the components it made itself (tagged with an attribute) and rebuilds them. Disc and pin thickness follow
cyc_b live, without re-running.

Hand edits: every part is its own component, so you can activate one and edit its sketches and features like
any Fusion part. Re-running the script throws those edits away, unless you put "(keep)" in the component's
name: then the script leaves that component alone and doesn't rebuild it.

Install: Utilities > Add-Ins > Scripts and Add-Ins, "+" next to My Scripts, pick this CycloidStage folder, Run.
No numpy needed (Fusion's Python has only the standard library).
"""
import math
import traceback

import adsk.core
import adsk.fusion

TAG_GROUP, TAG_NAME = 'CycloidStage', 'generated'

# name: (default expression, unit, comment)
PARAMS = {
    'cyc_zp':     ('11',     '',   'Ring pins (disc lobes = zp - 1)'),
    'cyc_R':      ('19 mm',  'mm', 'Pin circle radius'),
    'cyc_rpin':   ('2 mm',   'mm', 'Ring pin radius'),
    'cyc_e':      ('1 mm',   'mm', 'Eccentricity'),
    'cyc_b':      ('8 mm',   'mm', 'Disc thickness'),
    'cyc_bore':   ('4 mm',   'mm', 'Disc centre bore radius (eccentric bearing seat)'),
    'cyc_nout':   ('6',      '',   'Number of output pins'),
    'cyc_rout':   ('2 mm',   'mm', 'Output pin radius (holes = this + e)'),
    'cyc_Rout':   ('9 mm',   'mm', 'Output pin circle radius'),
    'cyc_wall':   ('1.5 mm', 'mm', 'Housing wall outside the pins'),
    'cyc_gap':    ('0.5 mm', 'mm', 'Axial gap between disc and output hub'),
    'cyc_hub_t':  ('3 mm',   'mm', 'Output hub thickness'),
    'cyc_hub_R':  ('cyc_Rout + cyc_rout + 3 mm', 'mm', 'Output hub outer radius'),
    'cyc_rshaft': ('2 mm',   'mm', 'Input shaft radius'),
    'cyc_clear':  ('0.1 mm', 'mm', 'Radial clearance: cam in disc bore, shaft in hub hole'),
    'cyc_ext':    ('5 mm',   'mm', 'Shaft stick-out below the disc and above the hub'),
    'cyc_rsleeve':('cyc_rshaft + cyc_clear + 0.75 mm', 'mm', 'Eccentric sleeve outer radius'),
    'cyc_ecc_ext':('20 mm',  'mm', 'How far the eccentric sleeve runs on past the output hub'),
    'cyc_cam2':   ('1',      '',   '1 = put the next stage cam (180 deg round) at the end of the sleeve, 0 = none'),
    'cyc_pclear': ('0.1 mm',  'mm', 'Disc clearance to ring pins and output pins (contact needs a gap at the start)'),
}


def cycloid_points(R, Rr, E, N, n=180):
    """Disc profile in the disc frame (same equations as the Python sim). Units: whatever R, Rr, E are in."""
    pts = []
    for k in range(n):
        t = 2 * math.pi * k / n
        psi = math.atan2(math.sin((1 - N) * t), R / (E * N) - math.cos((1 - N) * t))
        x = R * math.cos(t) - Rr * math.cos(t + psi) - E * math.cos(N * t)
        y = -R * math.sin(t) + Rr * math.sin(t + psi) + E * math.sin(N * t)
        pts.append((x, y))
    return pts


def param(design, name):
    p = design.userParameters.itemByName(name)
    if p is None:
        expr, unit, comment = PARAMS[name]
        p = design.userParameters.add(name, adsk.core.ValueInput.createByString(expr), unit, comment)
    return p


def new_component(root, key, name, dx_cm=0.0, fixed=False):
    m = adsk.core.Matrix3D.create()
    m.translation = adsk.core.Vector3D.create(dx_cm, 0, 0)
    occ = root.occurrences.addNewComponent(m)
    # Fusion grounds new components to their parent by default; free the moving parts so joints/contact can move them
    occ.isGroundToParent = fixed
    occ.isGrounded = fixed
    comp = occ.component
    comp.name = name
    comp.attributes.add(TAG_GROUP, TAG_NAME, key)
    return comp


def extrude(comp, profiles, height_expr, op=adsk.fusion.FeatureOperations.NewBodyFeatureOperation):
    ext = comp.features.extrudeFeatures
    inp = ext.createInput(profiles, op)
    inp.setDistanceExtent(False, adsk.core.ValueInput.createByString(height_expr))
    return ext.add(inp)


def offset_plane(comp, offset_expr):
    inp = comp.constructionPlanes.createInput()
    inp.setByOffset(comp.xYConstructionPlane, adsk.core.ValueInput.createByString(offset_expr))
    return comp.constructionPlanes.add(inp)


def annulus(sketch):
    """The profile with an inner and outer loop (a ring), not the filled inner circle."""
    return next(p for p in sketch.profiles if p.profileLoops.count == 2)


def all_profiles(sketch):
    col = adsk.core.ObjectCollection.create()
    for p in sketch.profiles:
        col.add(p)
    return col


def circles_sketch(comp, centers_radii, plane=None):
    sk = comp.sketches.add(plane or comp.xYConstructionPlane)
    for (x, y), r in centers_radii:
        sk.sketchCurves.sketchCircles.addByCenterRadius(adsk.core.Point3D.create(x, y, 0), r)
    return sk


def run(context):
    ui = None
    try:
        app = adsk.core.Application.get()
        ui = app.userInterface
        design = adsk.fusion.Design.cast(app.activeProduct)
        if not design:
            ui.messageBox('Open or create a Fusion design first.')
            return
        design.designType = adsk.fusion.DesignTypes.ParametricDesignType
        root = design.rootComponent

        # Values: Fusion stores lengths in cm internally
        v = {name: param(design, name).value for name in PARAMS}
        zp, nout = int(round(v['cyc_zp'])), int(round(v['cyc_nout']))
        R, rpin, e, bore = v['cyc_R'], v['cyc_rpin'], v['cyc_e'], v['cyc_bore']
        rout, Rout, wall = v['cyc_rout'], v['cyc_Rout'], v['cyc_wall']
        hubR, rs, clear = v['cyc_hub_R'], v['cyc_rshaft'], v['cyc_clear']
        cam = bore - clear
        rsl, cam2 = v['cyc_rsleeve'], int(round(v['cyc_cam2']))
        rin = rs + clear                                        # sleeve bore on the main shaft
        pclear = v['cyc_pclear']

        # Same checks as the sim
        problems = []
        K1 = e * zp / R
        if not K1 < 1:
            problems.append(f'K1 = e*zp/R = {K1:.2f} must be below 1 (lower cyc_e or raise cyc_R).')
        if 2 * rpin >= 2 * R * math.sin(math.pi / zp):
            problems.append('Ring pins overlap (lower cyc_rpin or cyc_zp).')
        if Rout - (rout + e + pclear) < bore + 0.1:
            problems.append('Output holes cut into the centre bore (raise cyc_Rout or lower cyc_bore).')
        if rsl <= rin + 0.03:
            problems.append('Eccentric sleeve has no wall: raise cyc_rsleeve or lower cyc_rshaft.')
        if rsl + e > cam + 1e-6:
            problems.append('Sleeve pokes out of the cam: need cyc_rsleeve + cyc_e <= cyc_bore - cyc_clear '
                            '(lower cyc_rsleeve / cyc_rshaft, or raise cyc_bore).')
        if cam2 and v['cyc_ecc_ext'] < v['cyc_b'] + v['cyc_gap'] - 1e-6:
            problems.append('cyc_ecc_ext must be at least cyc_b + cyc_gap so the second cam clears the hub.')
        if Rout - rout < rsl + clear + 0.05:
            problems.append('Output pins hit the hub centre hole (raise cyc_Rout or lower cyc_rsleeve).')
        if hubR < Rout + rout + 0.05:
            problems.append('Output hub is smaller than the output pin circle (raise cyc_hub_R).')
        if pclear <= 0:
            problems.append('cyc_pclear must be above 0, or the disc starts touching the pins and contact ignores them.')
        if problems:
            ui.messageBox('Not built:\n\n' + '\n'.join(problems))
            return

        # Remove what this script built last time (only tagged components), except ones renamed with "(keep)"
        kept = set()
        for occ in [o for o in root.occurrences if o.component.attributes.itemByName(TAG_GROUP, TAG_NAME)]:
            if '(keep)' in occ.component.name:
                kept.add(occ.component.attributes.itemByName(TAG_GROUP, TAG_NAME).value)
            else:
                occ.deleteMe()

        if 'disc' not in kept:
            build_disc(root, zp, R, rpin, pclear, e, bore, nout, Rout, rout)
        if 'ring' not in kept:
            build_ring(root, zp, R, rpin, wall)
        if 'hub' not in kept:
            build_hub(root, nout, Rout, rout, hubR, rsl + clear)
        if 'shaft' not in kept:
            build_shaft(root, rs)
        if 'sleeve' not in kept:
            build_sleeve(root, e, cam, rin, rsl, cam2)

        msg = (f'Built: disc ({zp - 1} lobes, K1 {K1:.2f}), ring (housing + {zp} pins), output hub ({nout} pins),\n'
               f'main shaft R {rs * 10:.2f} mm, eccentric sleeve R {rin * 10:.2f}-{rsl * 10:.2f} mm with cam R {cam * 10:.2f} mm, '
               f'e {e * 10:.2f} mm' + (' + second cam at 180 deg' if cam2 else '') + '.')
        if kept:
            msg += '\nLeft alone (keep): ' + ', '.join(sorted(kept))
        ui.messageBox(msg + '\nChange the cyc_* parameters and run again to rebuild.')
    except Exception:
        if ui:
            ui.messageBox('CycloidStage failed:\n{}'.format(traceback.format_exc()))



# ---- disc: profile + bore + output holes in one sketch; the largest profile is the disc with its holes
def build_disc(root, zp, R, rpin, pclear, e, bore, nout, Rout, rout):
    disc = new_component(root, 'disc', f'Cycloid disc ({zp - 1} lobes)', dx_cm=e)
    sk = disc.sketches.add(disc.xYConstructionPlane)
    sk.isComputeDeferred = True
    fit = adsk.core.ObjectCollection.create()
    for x, y in cycloid_points(R, rpin + pclear, e, zp):
        fit.add(adsk.core.Point3D.create(x, y, 0))
    spline = sk.sketchCurves.sketchFittedSplines.add(fit)
    spline.isClosed = True
    circles = sk.sketchCurves.sketchCircles
    circles.addByCenterRadius(adsk.core.Point3D.create(0, 0, 0), bore)
    for j in range(nout):
        a = 2 * math.pi * j / nout
        circles.addByCenterRadius(adsk.core.Point3D.create(Rout * math.cos(a), Rout * math.sin(a), 0), rout + e + pclear)
    sk.isComputeDeferred = False
    disc_profile = max(sk.profiles, key=lambda p: p.areaProperties().area)
    extrude(disc, disc_profile, 'cyc_b')


# ---- ring: housing with the pins joined into it, one grounded body (ring frame: origin).
# The housing wall sits at R + rpin/2 so each pin is partly buried in it instead of just touching it;
# one solid ring is also what Fusion's contact handles best.
def build_ring(root, zp, R, rpin, wall):
    ring = new_component(root, 'ring', f'Ring (housing + {zp} pins)', fixed=True)
    skh = circles_sketch(ring, [((0, 0), R + rpin / 2), ((0, 0), R + rpin + wall)])
    extrude(ring, annulus(skh), 'cyc_b')
    skp = circles_sketch(ring, [((R * math.cos(2 * math.pi * j / zp), R * math.sin(2 * math.pi * j / zp)), rpin) for j in range(zp)])
    extrude(ring, all_profiles(skp), 'cyc_b', op=adsk.fusion.FeatureOperations.JoinFeatureOperation)


# ---- output hub: plate above the disc, pins joined to it and running down through the disc holes
def build_hub(root, nout, Rout, rout, hubR, hole):
    hub = new_component(root, 'hub', f'Output hub + {nout} pins')
    hub_plane = offset_plane(hub, 'cyc_b + cyc_gap')
    skh2 = circles_sketch(hub, [((0, 0), hubR), ((0, 0), hole)], plane=hub_plane)
    extrude(hub, annulus(skh2), 'cyc_hub_t')
    sko = circles_sketch(hub, [((Rout * math.cos(2 * math.pi * j / nout), Rout * math.sin(2 * math.pi * j / nout)), rout) for j in range(nout)])
    extrude(hub, all_profiles(sko), 'cyc_b + cyc_gap + cyc_hub_t', op=adsk.fusion.FeatureOperations.JoinFeatureOperation)


# ---- main shaft: plain, through everything
def build_shaft(root, rs):
    shaft = new_component(root, 'shaft', 'Main shaft')
    sks = circles_sketch(shaft, [((0, 0), rs)], plane=offset_plane(shaft, '-1 * cyc_ext'))
    extrude(shaft, sks.profiles.item(0), 'cyc_ext + cyc_b + cyc_gap + cyc_hub_t + cyc_ecc_ext + cyc_ext')


# ---- eccentric sleeve on the main shaft: tube + this stage's cam (+e) + optional next-stage cam (-e) at the far end
def build_sleeve(root, e, cam, rin, rsl, cam2):
    sl = new_component(root, 'sleeve', 'Eccentric sleeve' + (' (2 cams)' if cam2 else ''))
    skt = circles_sketch(sl, [((0, 0), rin), ((0, 0), rsl)])
    extrude(sl, annulus(skt), 'cyc_b + cyc_gap + cyc_hub_t + cyc_ecc_ext')
    skc = circles_sketch(sl, [((e, 0), cam), ((0, 0), rin)])
    extrude(sl, annulus(skc), 'cyc_b', op=adsk.fusion.FeatureOperations.JoinFeatureOperation)
    if cam2:
        pl = offset_plane(sl, 'cyc_gap + cyc_hub_t + cyc_ecc_ext')      # top of the sleeve minus one cam
        skc2 = circles_sketch(sl, [((-e, 0), cam), ((0, 0), rin)], plane=pl)
        extrude(sl, annulus(skc2), 'cyc_b', op=adsk.fusion.FeatureOperations.JoinFeatureOperation)
