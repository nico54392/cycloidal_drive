"""
Two-input differential for the transformable wheel: planetary (as built) vs cycloidal (proposed variant).

Both transmissions take the same two inputs
    i1 = locomotion motor (drives output o1 = wheel)
    i2 = reconfiguration servo (drives ring 1 through gear Q)
and should give
    o1 = i1
    o2 - o1 = K * i2          (blade opening depends only on the servo)

Planetary (Bravo Algaba, del Cerro, Barrientos, Machines draft, Eqs. 5-19):
    shared sun S, stage 1 = S / P1 on C1 (= o1) / R1 (internal 38, external 50 driven by Q),
    stage 2 = S / P2 on C2 (= o2) / R2 fixed.  Decoupling needs N_R2 = N_R1i.
    K = N_R / (N_R + N_s) * N_Q / N_R1e

Cycloidal variant (same topology, each epicyclic stage replaced by a cycloid stage):
    shared eccentric E (plays the sun), stage 1 = pin ring 1 (driven by Q) + disc 1 -> flange o1,
    stage 2 = fixed pin ring 2 + disc 2 -> flange o2.  Per stage:
        (w_disc - w_E) / (w_ring - w_E) = z_p / z_c,   z_c = z_p - 1
    Decoupling needs z_c1 = z_c2, and then
        K_cyc = z_p / z_c * N_Q / N_R1e
    Stage 2's eccentric lobe sits 180 deg from stage 1's so the two discs partly balance each other.

What the script does
    1. Integrates both transmissions from the same input profiles (positions, since everything is linear).
    2. Checks itself every frame:
         planetary  - both meshes of every planet roll without slip (Willis on each mesh);
         cycloid    - every ring pin stays tangent to the closed-form disc profile (no gap, no cut),
                      which independently confirms the cycloid kinematic relation above.
    3. Animates both side by side with the relative output angle o2 - o1 plotted against K * servo angle.

Usage
    python cycloidal_drive_sim.py                  # opens a window with the animation (loops)
    python cycloidal_drive_sim.py --save           # writes cycloidal_drive.mp4 instead
    python cycloidal_drive_sim.py --save --gif     # MP4 and a GIF
    python cycloidal_drive_sim.py --speed 3          # play the whole run 3x faster
    python cycloidal_drive_sim.py --dxf stage.dxf    # 2D layout of one cycloid stage for CAD (mm), then exits
    python cycloidal_drive_sim.py --forces           # pin / bearing contact forces and Hertz stress for one stage
    python cycloidal_drive_sim.py --hand-calc        # step-by-step plastic disc failure checks, numbers filled in
    python cycloidal_drive_sim.py --forces --torque 3 --clear 0.05 --disc-E 200 --disc-nu 0.3   # steel disc
    python cycloidal_drive_sim.py --zp 15 --ecc 0.8

Speeds in the animation are slowed down so the motion is visible; every ratio is the real one.
Needs numpy and matplotlib (ffmpeg for MP4, pillow for GIF).
"""
import argparse
import numpy as np
import cycloid_forces
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle
from matplotlib.animation import FuncAnimation

TAU = 2 * np.pi

# ----------------------------------------------------------------------------------------------- parameters
# Planetary, from the paper's Table 1 (m = 1 mm)
M = 1.0
NS, NP, NR, NR1E, NQ = 16, 11, 38, 50, 50
assert (NS + NR) % 3 == 0 and NR == NS + 2 * NP, 'planetary assembly / closure'


def parse():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--zp', type=int, default=11, help='cycloid ring pins per stage (disc lobes = zp - 1)')
    p.add_argument('--pin-circle', type=float, default=19.0, help='cycloid pin circle radius R, mm (same size as the 38T ring)')
    p.add_argument('--pin-radius', type=float, default=2.0, help='ring pin radius, mm')
    p.add_argument('--ecc', type=float, default=1.0, help='eccentricity e, mm')
    p.add_argument('--fps', type=int, default=25)
    p.add_argument('--speed', type=float, default=1.0, help='playback speed: 2 = twice as fast (skips frames, same motion)')
    p.add_argument('--duration', type=float, default=14.0, help='seconds of animation')
    p.add_argument('--wheel', type=float, default=0.12, help='wheel speed while driving, rev/s (animation speed, slowed down)')
    p.add_argument('--servo', type=float, default=120.0, help='servo travel to open the blades, degrees')
    p.add_argument('--dxf', help='write a DXF (mm) of one cycloid stage for CAD import and exit')
    p.add_argument('--bore', type=float, default=4.0, help='disc centre bore radius (eccentric / its bearing), mm')
    p.add_argument('--output-pins', type=int, default=6, help='number of output pins')
    p.add_argument('--output-pin-radius', type=float, default=2.0, help='output pin radius, mm')
    p.add_argument('--output-pin-circle', type=float, default=9.0, help='output pin circle radius, mm')
    p.add_argument('--save', action='store_true', help='write a video file instead of opening a window')
    p.add_argument('--out', default='cycloidal_drive.mp4', help='video file name (with --save)')
    p.add_argument('--gif', action='store_true', help='with --save: also write a GIF')
    p.add_argument('--forces', action='store_true', help='contact force estimate for one cycloid stage (see cycloid_forces.py), then exit')
    cycloid_forces.add_args(p)
    return p.parse_args()


# ----------------------------------------------------------------------------------------------- inputs
def smoothstep(t, t0, t1):
    s = np.clip((t - t0) / (t1 - t0), 0, 1)
    return s * s * (3 - 2 * s)


def input_profiles(t, wheel_rev_s, servo_deg):
    """Locomotion speed changes while the servo holds, and the servo moves while the wheel drives."""
    w1 = wheel_rev_s * TAU * (1 - 2.2 * smoothstep(t, 7.5, 9.0))          # drive, then slow and reverse at 7.5-9 s
    th_i1 = np.concatenate([[0], np.cumsum((w1[1:] + w1[:-1]) / 2 * np.diff(t))])
    th_i2 = np.radians(servo_deg) * (smoothstep(t, 2.0, 4.5) - smoothstep(t, 10.0, 12.5))   # open, hold, close
    phase = np.where(t < 2, 'Driving, servo still: blades stay put',
             np.where(t < 4.5, 'Driving + servo opening the blades',
             np.where(t < 7.5, 'Driving, servo holding: opening stays fixed',
             np.where(t < 10, 'Wheel slows and reverses, servo holding: opening still fixed',
             np.where(t < 12.5, 'Reversing + servo closing the blades', 'Reversing, blades closed')))))
    return th_i1, th_i2, phase


# ----------------------------------------------------------------------------------------------- kinematics
def planetary(th_i1, th_i2):
    th_r1 = -(NQ / NR1E) * th_i2                                    # Eq. 6
    th_c1 = th_i1                                                   # Eq. 5
    th_s = (NS + NR) / NS * th_c1 - NR / NS * th_r1                 # Eq. 10
    th_c2 = NS / (NR + NS) * th_s                                   # Eq. 14 (R2 fixed)
    th_p1 = th_c1 - NS / NP * (th_s - th_c1)                        # planet spin from the sun mesh
    th_p2 = th_c2 - NS / NP * (th_s - th_c2)
    K = NR / (NR + NS) * NQ / NR1E
    # self-check: the ring mesh of each planet must give the same planet spin (Willis on the second mesh)
    err = max(np.max(np.abs((th_p1 - th_c1) - NR / NP * (th_r1 - th_c1))),
              np.max(np.abs((th_p2 - th_c2) - NR / NP * (0 - th_c2))))
    return dict(r1=th_r1, c1=th_c1, s=th_s, c2=th_c2, p1=th_p1, p2=th_p2, q=th_i2, K=K, mesh_err=err)


def cycloid(th_i1, th_i2, zp):
    zc = zp - 1
    th_r1 = -(NQ / NR1E) * th_i2
    o1 = th_i1
    th_e = zp * th_r1 - zc * o1                     # stage 1: disc1 - ring1 = -(E - ring1)/zc, disc1 = o1
    o2 = -(th_e + np.pi) / zc                       # stage 2: ring fixed, lobe at E + 180 deg
    K = zp / zc * NQ / NR1E
    return dict(r1=th_r1, o1=o1, o2=o2, e=th_e, q=th_i2, K=K, zc=zc)


# ----------------------------------------------------------------------------------------------- geometry
def rot(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s], [s, c]])


def gear_outline(z, m=M, internal=False):
    """Simple trapezoidal teeth on the pitch circle; tooth k is centred on angle 2*pi*k/z."""
    r = m * z / 2
    tip, root = (r - m, r + 1.25 * m) if internal else (r + m, r - 1.25 * m)
    p = TAU / z
    pts = []
    for k in range(z):
        c = k * p
        for rad, da in ((root, -0.32 * p), (tip, -0.14 * p), (tip, 0.14 * p), (root, 0.32 * p)):
            pts.append((rad * np.cos(c + da), rad * np.sin(c + da)))
    return np.array(pts)


def mesh_phase_external(za, phi_a, alpha, zb):
    """Initial angle of gear B (external mesh with A along direction alpha from A) so teeth interleave."""
    # invariant: za*(alpha - phi_a) + zb*(alpha + pi - phi_b) = pi (mod 2 pi)
    return alpha + np.pi - (np.pi - za * (alpha - phi_a)) / zb


def mesh_phase_internal(zring, phi_ring, alpha, zb):
    """Initial angle of planet B inside a ring (planet centre at direction alpha from the ring centre)."""
    # invariant: zring*(alpha - phi_ring) - zb*(alpha - phi_b) = pi (mod 2 pi)  -> solve for phi_ring given planet
    return alpha - (zring * (alpha - phi_ring) - np.pi) / zb


def ring_phase_for_planet(zring, alpha, zb, phi_b):
    return alpha - (np.pi + zb * (alpha - phi_b)) / zring


def cycloid_profile(R, Rr, E, N, n=1500):
    t = np.linspace(0, TAU, n, endpoint=False)
    psi = np.arctan2(np.sin((1 - N) * t), R / (E * N) - np.cos((1 - N) * t))
    x = R * np.cos(t) - Rr * np.cos(t + psi) - E * np.cos(N * t)
    y = -R * np.sin(t) + Rr * np.sin(t + psi) + E * np.sin(N * t)
    return np.c_[x, y]


def pin_contact_error(profile, R, Rr, E, N, ecc_angle, disc_rel_angle, ring_angle=0.0):
    """Largest |distance pin-surface - Rr| over all pins, in the disc frame. 0 = every pin tangent."""
    ang = ring_angle + TAU * np.arange(N) / N
    pins = np.c_[R * np.cos(ang), R * np.sin(ang)]
    c = E * np.array([np.cos(ecc_angle), np.sin(ecc_angle)])
    pd = (pins - c) @ rot(-(disc_rel_angle + ring_angle)).T
    d = np.min(np.linalg.norm(profile[None] - pd[:, None], axis=2), axis=1) - Rr
    return np.max(np.abs(d))


# ----------------------------------------------------------------------------------------------- DXF export
def write_dxf(path, R, Rr, E, zp, bore, Rw, rop, nw, wall=1.5):
    """Plain DXF R12 (opens in Fusion, SolidWorks, Onshape, FreeCAD, LibreCAD), millimetres, one stage at the
    eccentric's 0° position: ring centre at the origin, disc centre at (+e, 0). Layers keep the parts apart."""
    out = ['0', 'SECTION', '2', 'HEADER', '9', '$INSUNITS', '70', '4', '0', 'ENDSEC', '0', 'SECTION', '2', 'ENTITIES']
    def circle(layer, x, y, r):
        out.extend(['0', 'CIRCLE', '8', layer, '10', f'{x:.6f}', '20', f'{y:.6f}', '30', '0', '40', f'{r:.6f}'])
    def polyline(layer, pts):
        out.extend(['0', 'POLYLINE', '8', layer, '66', '1', '70', '1', '10', '0', '20', '0', '30', '0'])
        for x, y in pts:
            out.extend(['0', 'VERTEX', '8', layer, '10', f'{x:.6f}', '20', f'{y:.6f}', '30', '0'])
        out.extend(['0', 'SEQEND', '8', layer])
    prof = cycloid_profile(R, Rr, E, zp, n=720) + np.array([E, 0.0])          # disc frame → ring frame
    polyline('DISC_PROFILE', prof)
    circle('DISC_BORE', E, 0, bore)                                            # eccentric bearing seat
    for j in range(nw):
        a = TAU * j / nw
        circle('DISC_OUTPUT_HOLES', E + Rw * np.cos(a), Rw * np.sin(a), rop + E)
        circle('OUTPUT_PINS', Rw * np.cos(a), Rw * np.sin(a), rop)
    for j in range(zp):
        a = TAU * j / zp
        circle('RING_PINS', R * np.cos(a), R * np.sin(a), Rr)
    circle('HOUSING', 0, 0, R + Rr + wall)
    circle('PIN_CIRCLE_REF', 0, 0, R)
    circle('ECCENTRIC_PATH_REF', 0, 0, E)
    out.extend(['0', 'ENDSEC', '0', 'EOF'])
    with open(path, 'w', newline='\r\n') as f:
        f.write('\n'.join(out) + '\n')


# ----------------------------------------------------------------------------------------------- main
def main():
    a = parse()
    zp, Rpin, Rr, E = a.zp, a.pin_circle, a.pin_radius, a.ecc
    zc = zp - 1
    K1 = E * zp / Rpin
    if not K1 < 1:
        raise SystemExit(f'K1 = e*zp/R = {K1:.2f} must be < 1: lower --ecc or raise --pin-circle')
    if 2 * Rr >= 2 * Rpin * np.sin(np.pi / zp):
        raise SystemExit('Pins overlap: lower --pin-radius or --zp')

    hole_r = a.output_pin_radius + E
    if a.output_pin_circle - hole_r < a.bore + 1.0:
        raise SystemExit('Output holes cut into the centre bore: raise --output-pin-circle or lower --bore')
    if a.forces or a.hand_calc:
        cycloid_forces.run(a, Rpin, Rr, E, zp, a.output_pin_circle, a.output_pin_radius, a.output_pins, a.bore)
        return
    if a.dxf:
        write_dxf(a.dxf, Rpin, Rr, E, zp, a.bore, a.output_pin_circle, a.output_pin_radius, a.output_pins)
        print(f'saved {a.dxf}  (mm; ring centre at origin, disc centre at (+{E}, 0); layers: DISC_PROFILE, DISC_BORE, DISC_OUTPUT_HOLES, OUTPUT_PINS, RING_PINS, HOUSING, *_REF)')
        return
    t = np.arange(0, a.duration, 1 / a.fps)
    th_i1, th_i2, phase = input_profiles(t, a.wheel, a.servo)
    P = planetary(th_i1, th_i2)
    C = cycloid(th_i1, th_i2, zp)

    # ---- self-checks
    prof = cycloid_profile(Rpin, Rr, E, zp, n=4000)
    err1 = err2 = 0.0
    for k in range(0, len(t), max(1, len(t) // 120)):
        # stage 1: disc relative to ring 1 = o1 - r1, eccentric relative to ring 1 = e - r1
        err1 = max(err1, pin_contact_error(prof, Rpin, Rr, E, zp, C['e'][k], C['o1'][k] - C['r1'][k], C['r1'][k]))
        err2 = max(err2, pin_contact_error(prof, Rpin, Rr, E, zp, C['e'][k] + np.pi, C['o2'][k], 0.0))
    rel_p = (P['c2'] - P['c1']) - (P['c2'][0] - P['c1'][0])
    rel_c = (C['o2'] - C['o1']) - (C['o2'][0] - C['o1'][0])
    dec_p = np.max(np.abs(rel_p - P['K'] * th_i2))
    dec_c = np.max(np.abs(rel_c - C['K'] * th_i2))
    w_e = np.gradient(C['e'], t) / TAU
    w_s = np.gradient(P['s'], t) / TAU
    w_1 = np.gradient(th_i1, t) / TAU
    print('Planetary   K = %.4f   planet mesh check %.1e rad   o2-o1 vs K*i2 %.1e rad' % (P['K'], P['mesh_err'], dec_p))
    print('Cycloid     K = %.4f   pin contact check %.1e / %.1e mm   o2-o1 vs K*i2 %.1e rad' % (C['K'], err1, err2, dec_c))
    print('            zp %d, zc %d, e %.2f mm, R %.1f mm, pin r %.1f mm, K1 %.2f' % (zp, zc, E, Rpin, Rr, K1))
    print('Peak speeds over the run, relative to peak wheel speed (servo motion included): sun %.2fx, eccentric %.1fx' % (np.max(np.abs(w_s)) / np.max(np.abs(w_1)), np.max(np.abs(w_e)) / np.max(np.abs(w_1))))
    assert P['mesh_err'] < 1e-9 and dec_p < 1e-9 and dec_c < 1e-9, 'kinematic self-check failed'
    assert max(err1, err2) < 1e-3, 'cycloid pins left the disc profile: kinematics or profile is wrong'

    # ---- figure
    matplotlib.rcParams.update({'font.size': 9})
    fig = plt.figure(figsize=(15, 8.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.35, 0.95, 1.2], hspace=0.28, wspace=0.12)
    axP1, axP2, axC1, axC2 = (fig.add_subplot(gs[r, c]) for r, c in ((0, 0), (0, 1), (1, 0), (1, 1)))
    axIn, axRel = fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[1, 2])
    title = fig.suptitle('', fontsize=12, fontweight='bold')
    for ax, name in ((axP1, 'Planetary stage 1\nsun · planets on C1 (= o1, wheel) · ring R1 driven by Q'),
                     (axP2, 'Planetary stage 2\nsun · planets on C2 (= o2, blades) · R2 fixed'),
                     (axC1, f'Cycloid stage 1\neccentric · disc ({zc} lobes) → flange o1 · pin ring 1 driven by Q'),
                     (axC2, f'Cycloid stage 2\neccentric (+180°) · disc → flange o2 · pin ring 2 fixed')):
        ax.set_aspect('equal'); ax.axis('off'); ax.set_title(name, fontsize=9)
        ax.set_xlim(-30, 30); ax.set_ylim(-30, 30)
    for ax in (axP1, axC1):
        ax.set_xlim(-30, 78)

    col = dict(sun='#d98c1f', planet='#4a7fb5', ring='#7a7a7a', ringd='#555', q='#8e5ab5', o1='#2a9d55', o2='#d1495b', disc='#4a7fb5', ecc='#d98c1f')
    rc = NR / 2 * M
    alphas = np.array([0, TAU / 3, 2 * TAU / 3]) + np.pi / 2

    # initial tooth phases so the teeth interleave (exact: the invariants hold under the kinematics above)
    phi_s0 = 0.0
    phi_p0 = np.array([mesh_phase_external(NS, phi_s0, al, NP) for al in alphas])
    phi_r0 = ring_phase_for_planet(NR, alphas[0], NP, phi_p0[0])
    q_center = np.array([(NR1E + NQ) / 2 * M + 0.0, 0.0])
    phi_r1e0 = 0.0
    phi_q0 = mesh_phase_external(NR1E, phi_r1e0, 0.0, NQ)

    sun_xy, pl_xy = gear_outline(NS), gear_outline(NP)
    ring_xy, ring_ext_xy, q_xy = gear_outline(NR, internal=True), gear_outline(NR1E), gear_outline(NQ)

    def poly(ax, xy, **kw):
        p = Polygon(xy, closed=True, **kw); ax.add_patch(p); return p

    # planetary artists
    art = {}
    for ax, st in ((axP1, 1), (axP2, 2)):
        if st == 1:
            art['r1e'] = poly(ax, ring_ext_xy, fc='#e8e8e8', ec=col['ring'], lw=0.8)
            art['q'] = poly(ax, q_xy + q_center, fc='#efe3f6', ec=col['q'], lw=0.8)
            art['qmark'], = ax.plot([], [], color=col['q'], lw=2)
            ax.text(q_center[0], -31, 'Q (servo)', ha='center', color=col['q'])
        art[f'ring{st}'] = poly(ax, ring_xy, fc='white' if st == 1 else '#f2f2f2', ec=col['ring'], lw=0.8, hatch=None if st == 1 else '////')
        art[f'sun{st}'] = poly(ax, sun_xy, fc='#fbe5c8', ec=col['sun'], lw=0.8, zorder=3)
        art[f'pl{st}'] = [poly(ax, pl_xy, fc='#dce8f5', ec=col['planet'], lw=0.8, alpha=0.9, zorder=3) for _ in range(3)]
        art[f'car{st}'], = ax.plot([], [], color=col['o1' if st == 1 else 'o2'], lw=2.5, marker='o', ms=5, zorder=5)
        art[f'rmark{st}'], = ax.plot([], [], color=col['ringd'], lw=2)
        art[f'smark{st}'], = ax.plot([], [], color=col['sun'], lw=2, zorder=4)

    # cycloid artists
    hole_r, opin_r, Rw, nw = a.output_pin_radius + E, a.output_pin_radius, a.output_pin_circle, a.output_pins
    ring_pin_ext = gear_outline(NR1E)                  # external teeth on pin ring 1 -> Q
    for ax, st in ((axC1, 1), (axC2, 2)):
        if st == 1:
            art['c_r1e'] = poly(ax, ring_pin_ext, fc='#e8e8e8', ec=col['ring'], lw=0.8)
            art['c_q'] = poly(ax, q_xy + q_center, fc='#efe3f6', ec=col['q'], lw=0.8)
            art['c_qmark'], = ax.plot([], [], color=col['q'], lw=2)
            ax.text(q_center[0], -31, 'Q (servo)', ha='center', color=col['q'])
        ax.add_patch(Circle((0, 0), Rpin + Rr + 1.5, fc='white' if st == 1 else '#f2f2f2', ec=col['ring'], lw=0.8, hatch=None if st == 1 else '////'))
        art[f'c_pins{st}'] = [ax.add_patch(Circle((0, 0), Rr, fc='#bbbbbb', ec='#555', lw=0.6)) for _ in range(zp)]
        art[f'c_disc{st}'] = poly(ax, prof, fc='#dce8f5', ec=col['disc'], lw=0.8, alpha=0.95)
        art[f'c_holes{st}'] = [ax.add_patch(Circle((0, 0), hole_r, fc='white', ec=col['disc'], lw=0.6)) for _ in range(nw)]
        art[f'c_opins{st}'] = [ax.add_patch(Circle((0, 0), opin_r, fc=col['o1' if st == 1 else 'o2'], ec='k', lw=0.4)) for _ in range(nw)]
        art[f'c_ecc{st}'] = ax.add_patch(Circle((0, 0), a.bore, fc='#fbe5c8', ec=col['ecc'], lw=0.8))
        art[f'c_shaft{st}'] = ax.add_patch(Circle((0, 0), 1.6, fc=col['ecc'], ec='k', lw=0.4))
        art[f'c_flange{st}'], = ax.plot([], [], color=col['o1' if st == 1 else 'o2'], lw=2.5)
        art[f'c_rmark{st}'], = ax.plot([], [], color=col['ringd'], lw=2)

    # plots
    axIn.plot(t, np.degrees(th_i1), color=col['o1'], label='locomotion input i1 = wheel o1 (deg)')
    axIn.plot(t, np.degrees(th_i2), color=col['q'], label='servo input i2 (deg)')
    axIn.set_title('Inputs (same for both transmissions)'); axIn.legend(loc='upper left', fontsize=8); axIn.grid(alpha=0.3)
    axRel.plot(t, np.degrees(P['K'] * th_i2), color=col['o2'], lw=6, alpha=0.18, label='target K·i2 (each line under its result)')
    axRel.plot(t, np.degrees(C['K'] * th_i2), color=col['disc'], lw=6, alpha=0.18)
    axRel.plot(t, np.degrees(rel_p), color=col['o2'], label=f'planetary  o2 − o1   (K = {P["K"]:.3f})')
    axRel.plot(t, np.degrees(rel_c), color=col['disc'], ls='--', label=f'cycloid    o2 − o1   (K = {C["K"]:.3f})')
    axRel.set_title('Blade opening = relative output angle o2 − o1'); axRel.set_xlabel('time (s, slowed down)')
    axRel.set_ylabel('deg'); axRel.legend(loc='upper left', fontsize=8); axRel.grid(alpha=0.3)
    cur1 = axIn.axvline(0, color='k', lw=0.8); cur2 = axRel.axvline(0, color='k', lw=0.8)

    def place(patch, base, angle, offset=(0, 0)):
        patch.set_xy(base @ rot(angle).T + np.asarray(offset))

    def frame(k):
        title.set_text(f't = {t[k]:4.1f} s   ·   {phase[k]}')
        # planetary
        place(art['r1e'], ring_ext_xy, phi_r1e0 + P['r1'][k])
        place(art['q'], q_xy, phi_q0 + P['q'][k], q_center)
        qa = phi_q0 + P['q'][k]; art['qmark'].set_data([q_center[0], q_center[0] + 20 * np.cos(qa)], [0, 20 * np.sin(qa)])
        for st, carrier, planets, ringang in ((1, P['c1'][k], P['p1'][k], P['r1'][k]), (2, P['c2'][k], P['p2'][k], 0.0)):
            place(art[f'ring{st}'], ring_xy, phi_r0 + ringang)
            place(art[f'sun{st}'], sun_xy, phi_s0 + P['s'][k])
            centers = []
            for j, al in enumerate(alphas):
                cxy = (NS + NP) / 2 * M * np.array([np.cos(al + carrier), np.sin(al + carrier)])
                centers.append(cxy)
                place(art[f'pl{st}'][j], pl_xy, phi_p0[j] + planets, cxy)
            cx = sum(([0.0, c[0], np.nan] for c in centers), []); cy = sum(([0.0, c[1], np.nan] for c in centers), [])
            art[f'car{st}'].set_data(cx, cy)                      # carrier = three spokes to the planet pins
            ra = phi_r0 + ringang; art[f'rmark{st}'].set_data([(rc + 2) * np.cos(ra), (rc + 5.5) * np.cos(ra)], [(rc + 2) * np.sin(ra), (rc + 5.5) * np.sin(ra)])
            sa = phi_s0 + P['s'][k]; art[f'smark{st}'].set_data([0, 6 * np.cos(sa)], [0, 6 * np.sin(sa)])
        # cycloid
        place(art['c_r1e'], ring_pin_ext, C['r1'][k])
        place(art['c_q'], q_xy, phi_q0 + C['q'][k], q_center)
        qa = phi_q0 + C['q'][k]; art['c_qmark'].set_data([q_center[0], q_center[0] + 20 * np.cos(qa)], [0, 20 * np.sin(qa)])
        for st, ecc, out, ringang, disc_rel in ((1, C['e'][k], C['o1'][k], C['r1'][k], C['o1'][k] - C['r1'][k]),
                                                (2, C['e'][k] + np.pi, C['o2'][k], 0.0, C['o2'][k])):
            for j, pin in enumerate(art[f'c_pins{st}']):
                ang = ringang + TAU * j / zp; pin.center = (Rpin * np.cos(ang), Rpin * np.sin(ang))
            cxy = E * np.array([np.cos(ecc), np.sin(ecc)])
            disc_abs = disc_rel + ringang if st == 1 else disc_rel
            place(art[f'c_disc{st}'], prof, disc_abs, cxy)
            for j in range(nw):
                ha = out + TAU * j / nw
                art[f'c_holes{st}'][j].center = (cxy[0] + Rw * np.cos(ha), cxy[1] + Rw * np.sin(ha))
                art[f'c_opins{st}'][j].center = (Rw * np.cos(ha), Rw * np.sin(ha))
            art[f'c_ecc{st}'].center = tuple(cxy)
            art[f'c_flange{st}'].set_data([0, (Rw + 6) * np.cos(out)], [0, (Rw + 6) * np.sin(out)])
            ra = ringang; art[f'c_rmark{st}'].set_data([(Rpin + Rr + 1.5) * np.cos(ra), (Rpin + Rr + 5) * np.cos(ra)], [(Rpin + Rr + 1.5) * np.sin(ra), (Rpin + Rr + 5) * np.sin(ra)])
        cur1.set_xdata([t[k]]); cur2.set_xdata([t[k]])
        return []

    fig.text(0.01, 0.01, 'Green = o1 (wheel, carrier C1 / flange 1)   Red = o2 (blade mechanism, carrier C2 / flange 2)   '
             'Purple = servo gear Q   Orange = sun / eccentric.   Speeds slowed for viewing; all ratios are the real ones. '
             f'Self-checks passed: planet meshes {P["mesh_err"]:.0e} rad, cycloid pin contact {max(err1, err2):.0e} mm.', fontsize=8, color='#444')
    # Faster playback: step through the precomputed motion in bigger strides (drawing, not physics, is the slow part).
    step = max(1, round(a.speed))
    frames = range(0, len(t), step)
    anim = FuncAnimation(fig, frame, frames=frames, interval=1000 / a.fps * step / a.speed, blit=False)
    if not a.save:
        if matplotlib.get_backend().lower() in ('agg', 'pdf', 'svg', 'ps', 'cairo'):
            raise SystemExit('No GUI backend available for a window. Install Tk (or PyQt) for matplotlib, or run with --save to write a video.')
        plt.show(); return
    anim.save(a.out, fps=a.fps, dpi=110, writer='ffmpeg')
    print('saved', a.out)
    if a.gif:
        gif = a.out.rsplit('.', 1)[0] + '.gif'
        anim.save(gif, fps=min(a.fps, 15), dpi=70, writer='pillow')
        print('saved', gif)


if __name__ == '__main__':
    main()
