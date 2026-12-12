"""
Contact forces in one cycloid stage (ring fixed, eccentric turning, torque taken off the output pins).

Two estimates, both quasi-static and frictionless:

  rigid    The classic one (Malhotra & Parameswaran 1983; Blanche & Yang 1989; Gorla et al. 2008; Sensinger 2010):
           perfect profile, no clearance, every pin equally stiff. Each pin's share is proportional to its
           lever arm about the disc centre, about half the pins carry load, and the peak is close to
               F_max = 4 T / (K1 * z_c * R)
  elastic  Loaded tooth contact analysis in the style of Li et al. (Machines 2022): the disc is given its real
           clearance to the pins (the same equidistant offset cyc_pclear uses in the Fusion script), every pin
           contact is a nonlinear Hertz line-contact spring, and the disc rotation that balances the torque
           is solved for. With clearance, fewer pins share the load and the peak goes up.

For every eccentric angle it works out the ring pin forces, Hertz contact pressure at each pin (using the disc's
local radius of curvature there), output pin forces (rigid sharing), the eccentric bearing load and the input
torque. The input torque must come out as T / z_c in the rigid case: that's the self-check.

T is the torque on the output flange of the stage. The default 7.65 N*m is the stall case of the wheg
differential: motor stall torque, which ends up on the blade carrier (C2) at stall in the planetary analysis.

What it leaves out: friction, pin rotation, bearing and housing stiffness, disc bending, profile errors.
Treat the output as a first estimate; FEA or a test settles the real numbers.

Usage
    python cycloid_forces.py                     # defaults: 11 pins, R 19, e 1, PA12 disc on steel pins
    python cycloid_forces.py --clear 0 --disc-E 200 --disc-nu 0.3
    python cycloidal_drive_sim.py --forces       # same thing from the sim, with its geometry arguments
    python cycloid_forces.py --hand-calc         # show-work printout of the plastic-disc failure checks
"""
import argparse
import numpy as np

TAU = 2 * np.pi


def profile(R, Rr, E, N, n=20000):
    """Disc profile in the disc frame (same equations as the sim and the Fusion script), with its derivatives."""
    t = np.linspace(0, TAU, n, endpoint=False)
    psi = np.arctan2(np.sin((1 - N) * t), R / (E * N) - np.cos((1 - N) * t))
    x = R * np.cos(t) - Rr * np.cos(t + psi) - E * np.cos(N * t)
    y = -R * np.sin(t) + Rr * np.sin(t + psi) + E * np.sin(N * t)
    P = np.c_[x, y]
    d1 = (np.roll(P, -1, 0) - np.roll(P, 1, 0)) / 2
    d2 = np.roll(P, -1, 0) - 2 * P + np.roll(P, 1, 0)
    sp = np.linalg.norm(d1, axis=1)
    T = d1 / sp[:, None]
    kvec = (d2 - (d2 * T).sum(1)[:, None] * T) / sp[:, None] ** 2     # curvature vector, points to centre of curvature
    return P, kvec


def rot(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s], [s, c]])


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def line_contact_approach(F, b, R1, R2, E1, nu1, E2, nu2):
    """Approach of two cylinders under line load F over length b (Johnson, Contact Mechanics, 5.4). mm, N, MPa."""
    Es = 1 / ((1 - nu1 ** 2) / E1 + (1 - nu2 ** 2) / E2)
    Rs = 1 / (1 / R1 + 1 / R2)
    a = np.sqrt(4 * F * Rs / (np.pi * b * Es)) + 1e-12
    return (2 * F / (np.pi * b)) * ((1 - nu1 ** 2) / E1 * (np.log(4 * R1 / a) - 0.5) + (1 - nu2 ** 2) / E2 * (np.log(4 * R2 / a) - 0.5))


def force_from_approach(d, b, R1, R2, E1, nu1, E2, nu2):
    """Invert the approach law by bisection (it's monotonic in F)."""
    d = np.atleast_1d(d)
    F = np.zeros_like(d)
    for k, dk in enumerate(d):
        if dk <= 0:
            continue
        lo, hi = 0.0, 1.0
        while line_contact_approach(hi, b, R1[k], R2[k], E1, nu1, E2, nu2) < dk:
            hi *= 2
        for _ in range(60):
            mid = (lo + hi) / 2
            if line_contact_approach(mid, b, R1[k], R2[k], E1, nu1, E2, nu2) < dk:
                lo = mid
            else:
                hi = mid
        F[k] = (lo + hi) / 2
    return F


def hertz_pmax(F, b, Rs, Es):
    return np.sqrt(np.maximum(F, 0) * Es / (np.pi * b * Rs))


def stage_forces(theta, g, T, mode='elastic'):
    """Forces at eccentric angle theta (rad). g = geometry/material dict. Returns a dict of results (N, MPa, mm)."""
    R, Rr, E, zp, b = g['R'], g['Rr'], g['e'], g['zp'], g['b']
    zc = zp - 1
    clear = g['clear'] if mode == 'elastic' else 0.0
    P, kvec = g['profiles'][clear]
    c = E * np.array([np.cos(theta), np.sin(theta)])
    a_disc = -theta / zc                                            # disc rotation with the ring fixed
    ang = TAU * np.arange(zp) / zp
    pins = np.c_[R * np.cos(ang), R * np.sin(ang)]
    pd = (pins - c) @ rot(-a_disc).T                                # pin centres in the disc frame
    dist = np.linalg.norm(P[None] - pd[:, None], axis=2)
    idx = np.argmin(dist, axis=1)
    q = P[idx]                                                      # contact points on the disc
    gap = dist[np.arange(zp), idx] - Rr
    n = (pd - q) / np.linalg.norm(pd - q, axis=1)[:, None]          # disc surface -> pin centre
    arm = cross(q, n)                                               # pin approach per unit disc rotation

    # disc radius of curvature at contact; convex (curving away from the pin) or concave (cradling it)
    kv = kvec[idx]
    kappa = np.linalg.norm(kv, axis=1)
    convex = (kv * n).sum(1) < 0
    rho = 1 / np.maximum(kappa, 1e-9)
    inv_Rs = 1 / Rr + np.where(convex, kappa, -kappa)
    Rs = 1 / np.maximum(inv_Rs, 1e-9)
    Es = 1 / ((1 - g['nu_d'] ** 2) / g['E_d'] + (1 - g['nu_p'] ** 2) / g['E_p'])

    if mode == 'rigid':
        load = arm > 0
        F = np.where(load, T * 1e3 * arm / np.sum(arm[load] ** 2), 0.0)
        delta = np.nan
    else:
        Rd = np.minimum(rho, R)        # disc compliance radius: local curvature, capped at the disc size
        def moment(dl):
            return np.sum(force_from_approach(dl * arm - gap, b, np.full(zp, Rr), Rd, g['E_p'], g['nu_p'], g['E_d'], g['nu_d']) * arm)
        lo, hi = 0.0, 1e-4
        while moment(hi) < T * 1e3:
            hi *= 2
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if moment(mid) < T * 1e3 else (lo, mid)
        delta = (lo + hi) / 2
        F = force_from_approach(delta * arm - gap, b, np.full(zp, Rr), Rd, g['E_p'], g['nu_p'], g['E_d'], g['nu_d'])

    p = hertz_pmax(F, b, Rs, Es)
    F_ring = (-(n * F[:, None])) @ rot(a_disc).T                    # pin forces on the disc, ring frame

    # output pins: holes are pin radius + e, so every hole pushes on its pin along the eccentric direction;
    # rigid equal sharing by lever arm (same as the classic analysis)
    u = np.array([np.cos(theta), np.sin(theta)])
    beta = TAU * np.arange(g['nw']) / g['nw'] + a_disc
    wp = g['Rw'] * np.c_[np.cos(beta), np.sin(beta)]               # output pins (they turn with the disc)
    # moment of a unit force along -u about the disc centre (same as about the hub centre, since c is along u)
    m = cross(wp, -u[None])
    loadw = m > 0
    Q = np.where(loadw, T * 1e3 * m / np.sum(m[loadw] ** 2), 0.0)
    Q_vec = -u[None] * Q[:, None]
    Rs_w = 1 / (1 / g['rw'] - 1 / (g['rw'] + E))                    # pin inside a hole one e bigger: conformal
    p_w = hertz_pmax(Q, b, Rs_w, 1 / ((1 - g['nu_d'] ** 2) / g['E_d'] + (1 - g['nu_p'] ** 2) / g['E_p']))

    Fb = -(F_ring.sum(0) + Q_vec.sum(0))                            # eccentric bearing force on the disc
    T_in = abs(cross(c, -Fb)) / 1e3                                 # torque the eccentric needs, N*m
    return dict(F=F, p=p, gap=gap, rho=rho, convex=convex, arm=arm, Q=Q, p_w=p_w, Fb=np.linalg.norm(Fb),
                T_in=T_in, n_contact=int(np.sum(F > 1e-6)), delta=delta, pins=pins, c=c, a_disc=a_disc,
                F_ring=F_ring, wp=wp, Q_vec=Q_vec)


def build(R, Rr, e, zp, b, clear, E_d, nu_d, E_p, nu_p, Rw, rw, nw):
    g = dict(R=R, Rr=Rr, e=e, zp=zp, b=b, clear=clear, E_d=E_d, nu_d=nu_d, E_p=E_p, nu_p=nu_p, Rw=Rw, rw=rw, nw=nw)
    g['profiles'] = {0.0: profile(R, Rr, e, zp)}
    g['profiles'][clear] = profile(R, Rr + clear, e, zp)
    return g


def sweep(g, T, steps=360):
    th = np.linspace(0, TAU, steps, endpoint=False)
    out = {m: [stage_forces(t, g, T, m) for t in th] for m in ('rigid', 'elastic')}
    return th, out


def report(g, T, th, out):
    R, e, zp, Rr = g['R'], g['e'], g['zp'], g['Rr']
    zc, K1 = zp - 1, e * zp / R
    F_classic = 4 * T * 1e3 / (K1 * zc * R)
    lines = [f'Cycloid stage: {zp} pins on R {R:g} mm, pin r {Rr:g}, e {e:g}, K1 {K1:.3f}, disc {g["b"]:g} mm thick, '
             f'{g["nw"]} output pins r {g["rw"]:g} on R {g["Rw"]:g}',
             f'Disc E {g["E_d"] / 1e3:g} GPa nu {g["nu_d"]}, pins E {g["E_p"] / 1e3:g} GPa nu {g["nu_p"]}; '
             f'output torque {T:g} N*m, clearance (elastic case) {g["clear"]:g} mm',
             '']
    lines.append(f'{"":34s}{"rigid":>12s}{"elastic":>12s}')
    def row(label, key, fmt='{:12.1f}', agg=max):
        vals = [agg(r[key] if np.isscalar(r[key]) else np.max(r[key]) for r in out[m]) for m in ('rigid', 'elastic')]
        lines.append(f'{label:34s}' + ''.join(fmt.format(v) for v in vals))
    row('peak ring pin force, N', 'F')
    row('peak Hertz pressure at a pin, MPa', 'p')
    lines.append(f'{"pins in contact (min-max)":34s}' + ''.join(
        f'{min(r["n_contact"] for r in out[m]):>8d}-{max(r["n_contact"] for r in out[m]):<3d}' for m in ('rigid', 'elastic')))
    row('peak output pin force, N', 'Q')
    row('peak output pin Hertz, MPa', 'p_w')
    row('peak eccentric bearing load, N', 'Fb')
    row('input torque (max), N*m', 'T_in', '{:12.3f}')
    lines.append('')
    tin = [r['T_in'] for r in out['rigid']]
    lines.append(f'check: classic F_max = 4T/(K1 zc R) = {F_classic:.1f} N; rigid input torque {min(tin):.3f}-{max(tin):.3f} N*m '
                 f'vs T/zc = {T / zc:.3f}')
    d = [r['delta'] for r in out['elastic']]
    lines.append(f'elastic disc rotation under load: {np.degrees(min(d)):.3f}-{np.degrees(max(d)):.3f} deg '
                 f'(clearance alone takes {np.degrees(g["clear"] / np.max(out["elastic"][0]["arm"])):.3f})')
    return '\n'.join(lines)


def plot(g, T, th, out, path=None):
    import matplotlib
    if path:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon, Circle
    fig = plt.figure(figsize=(13, 6.2))
    ax0 = fig.add_subplot(1, 2, 1)
    worst = int(np.argmax([np.max(r['F']) for r in out['elastic']]))
    r = out['elastic'][worst]
    P = g['profiles'][g['clear']][0] @ rot(r['a_disc']).T + r['c']
    ax0.add_patch(Polygon(P, closed=True, fc='#dbe8f5', ec='#2a5d8f', lw=1))
    Fmax = max(np.max(r['F']), np.max(r['Q']), 1e-9)
    L = 0.45 * g['R'] / Fmax
    for k, pc in enumerate(r['pins']):
        ax0.add_patch(Circle(pc, g['Rr'], fc='#c9c9c9', ec='k', lw=0.6))
        if r['F'][k] > 1e-6:
            v = r['F_ring'][k] / r['F'][k]
            start = pc - v * (g['Rr'] + r['F'][k] * L)
            ax0.annotate('', xy=pc - v * g['Rr'], xytext=start, arrowprops=dict(arrowstyle='->', color='#c0392b', lw=1.6))
            ax0.text(*(start - v * 1.2), f'{r["F"][k]:.0f}', color='#c0392b', fontsize=8, ha='center', va='center')
    for k, wp in enumerate(r['wp']):
        ax0.add_patch(Circle(wp, g['rw'], fc='#f3d9a4', ec='k', lw=0.6))
        if r['Q'][k] > 1e-6:
            v = r['Q_vec'][k] / r['Q'][k]
            ax0.annotate('', xy=wp + v * g['rw'], xytext=wp + v * (g['rw'] + r['Q'][k] * L),
                         arrowprops=dict(arrowstyle='->', color='#8e44ad', lw=1.4))
    lim = g['R'] + g['Rr'] + 6
    ax0.set_xlim(-lim, lim); ax0.set_ylim(-lim, lim); ax0.set_aspect('equal'); ax0.axis('off')
    ax0.set_title(f'Worst angle (elastic), eccentric at {np.degrees(th[worst]):.0f} deg\n'
                  f'red: ring pin forces on the disc, N   purple: output pin forces', fontsize=10)

    ax1 = fig.add_subplot(2, 2, 2)
    ax2 = fig.add_subplot(2, 2, 4, sharex=ax1)
    deg = np.degrees(th)
    for m, ls in (('rigid', '--'), ('elastic', '-')):
        ax1.plot(deg, [np.max(x['F']) for x in out[m]], ls, color='#c0392b', label=f'peak ring pin force ({m})')
        ax1.plot(deg, [x['Fb'] for x in out[m]], ls, color='#2c3e50', label=f'eccentric bearing ({m})')
        ax2.plot(deg, [np.max(x['p']) for x in out[m]], ls, color='#d35400', label=f'peak pin Hertz ({m})')
    ax1.set_ylabel('N'); ax1.legend(fontsize=8, loc='upper right'); ax1.grid(alpha=0.3)
    ax2.set_ylabel('MPa'); ax2.set_xlabel('eccentric angle, deg'); ax2.legend(fontsize=8, loc='upper right'); ax2.grid(alpha=0.3)
    ax1.set_title(f'Output torque {T:g} N*m', fontsize=10)
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=130)
        print(f'saved {path}')
    else:
        plt.show()


def hand_calc(g, T, th, out, Y, Y_src, bore):
    """Show-work printout of the plastic-disc failure checks, numbers substituted, worst case over the turn.
    Elastic Hertz only: past first yield the numbers are no longer real stresses, they just say it yields."""
    R, Rr, e, zp, b = g['R'], g['Rr'], g['e'], g['zp'], g['b']
    zc, K1 = zp - 1, e * zp / R
    E_d, nu_d, E_p, nu_p = g['E_d'], g['nu_d'], g['E_p'], g['nu_p']
    Tn = T * 1e3
    L = []
    w = L.append
    def verdict(S):
        return 'OK' if S >= 1.0 else 'FAILS (yields)'

    w('HAND CALC: plastic disc, one cycloid stage at stall')
    w('=' * 72)
    w(f'Output torque T = {T:g} N*m = {Tn:.0f} N*mm')
    w(f'Ring pins z_p = {zp}, disc lobes z_c = {zc}, pin circle R = {R:g} mm, pin radius r_p = {Rr:g} mm, e = {e:g} mm')
    w(f'Disc thickness b = {b:g} mm, clearance (elastic case) c = {g["clear"]:g} mm')
    w(f'Disc E_d = {E_d:.0f} MPa, nu_d = {nu_d}; pins E_p = {E_p:.0f} MPa, nu_p = {nu_p}')
    w(f'Disc strength Y = {Y:g} MPa ({Y_src})')
    w('')

    # 1. ring pin force
    F_classic = 4 * Tn / (K1 * zc * R)
    iel = max(range(len(th)), key=lambda i: np.max(out['elastic'][i]['p']))
    rel = out['elastic'][iel]
    k = int(np.argmax(rel['p']))
    irg = max(range(len(th)), key=lambda i: np.max(out['rigid'][i]['p']))
    rrg = out['rigid'][irg]
    kr = int(np.argmax(rrg['p']))
    w('1. Ring pin force')
    w(f'   K1 = e z_p / R = {e:g} x {zp} / {R:g} = {K1:.3f}')
    w(f'   rigid, textbook: F_max = 4T / (K1 z_c R) = 4 x {Tn:.0f} / ({K1:.3f} x {zc} x {R:g}) = {F_classic:.1f} N')
    Fr = max(np.max(r['F']) for r in out['rigid'])
    Fe = max(np.max(r['F']) for r in out['elastic'])
    nr = [r['n_contact'] for r in out['rigid']]
    ne = [r['n_contact'] for r in out['elastic']]
    w(f'   rigid, from the pins (sum F_i l_i = T, F_i ~ l_i): peak {Fr:.1f} N over the turn, {min(nr)}-{max(nr)} pins loaded')
    w(f'   elastic, {g["clear"]:g} mm clearance: peak {Fe:.1f} N over the turn, {min(ne)}-{max(ne)} pins loaded')
    w('   (the Hertz checks below use the pin and angle with the highest contact pressure, which is not always')
    w('    the highest force, because the disc curvature changes along the lobe)')
    w('')

    # 2. Hertz at the ring pin
    Es = 1 / ((1 - nu_d ** 2) / E_d + (1 - nu_p ** 2) / E_p)
    def hertz_block(label, F, rho, convex):
        inv = 1 / Rr + (1 / rho if convex else -1 / rho)
        Rs = 1 / inv
        p0 = np.sqrt(F * Es / (np.pi * b * Rs))
        a = np.sqrt(4 * F * Rs / (np.pi * b * Es))
        py = 1.67 * Y
        S = py / p0
        sign = '+' if convex else '-'
        w(f'   {label}: F = {F:.1f} N, disc radius of curvature rho = {rho:.2f} mm ({"convex" if convex else "concave"})')
        w(f'     1/R* = 1/r_p {sign} 1/rho = 1/{Rr:g} {sign} 1/{rho:.2f}  ->  R* = {Rs:.3f} mm')
        w(f'     p0 = sqrt(F E* / (pi b R*)) = sqrt({F:.1f} x {Es:.0f} / (pi x {b:g} x {Rs:.3f})) = {p0:.1f} MPa')
        w(f'     a  = sqrt(4 F R* / (pi b E*)) = {a:.3f} mm (contact half-width)')
        w(f'     tau_max = 0.30 p0 = {0.30 * p0:.1f} MPa, at depth 0.78 a = {0.78 * a:.3f} mm below the disc surface')
        w(f'     first yield (Tresca): 0.30 p0 = Y/2  ->  p0,y = 1.67 Y = {py:.1f} MPa')
        w(f'     S = p0,y / p0 = {py:.1f} / {p0:.1f} = {S:.2f}   {verdict(S)}')
        return S
    w('2. Contact stress, disc vs ring pin (Hertz line contact, Johnson, Contact Mechanics ch. 4)')
    w(f'   E* = 1 / ((1 - nu_d^2)/E_d + (1 - nu_p^2)/E_p) = 1 / ((1 - {nu_d}^2)/{E_d:.0f} + (1 - {nu_p}^2)/{E_p:.0f}) = {Es:.0f} MPa')
    S_rg = hertz_block(f'rigid, pin {kr + 1} at eccentric {np.degrees(th[irg]):.0f} deg', rrg['F'][kr], rrg['rho'][kr], rrg['convex'][kr])
    S_el = hertz_block(f'elastic, pin {k + 1} at eccentric {np.degrees(th[iel]):.0f} deg', rel['F'][k], rel['rho'][k], rel['convex'][k])
    w('')

    # 3. output pin in its hole
    rw, Rw, nw = g['rw'], g['Rw'], g['nw']
    Q_classic = 4 * Tn / (nw * Rw)
    Q = max(np.max(r['Q']) for r in out['rigid'])
    Rs_w = 1 / (1 / rw - 1 / (rw + e))
    p0w = np.sqrt(Q * Es / (np.pi * b * Rs_w))
    S_w = 1.67 * Y / p0w
    pproj = Q / (2 * rw * b)
    S_wp = Y / pproj
    w('3. Output pin in its disc hole (hole radius r_w + e)')
    w(f'   Q_max = 4T / (z_w R_w) = 4 x {Tn:.0f} / ({nw} x {Rw:g}) = {Q_classic:.1f} N   (from the pins: {Q:.1f} N)')
    w(f'   conformal: 1/R* = 1/r_w - 1/(r_w + e) = 1/{rw:g} - 1/{rw + e:g}  ->  R* = {Rs_w:.2f} mm')
    w(f'   p0 = sqrt(Q E* / (pi b R*)) = sqrt({Q:.1f} x {Es:.0f} / (pi x {b:g} x {Rs_w:.2f})) = {p0w:.1f} MPa')
    w(f'   S = 1.67 Y / p0 = {1.67 * Y:.1f} / {p0w:.1f} = {S_w:.2f}   {verdict(S_w)}')
    w(f'   projected bearing pressure Q / (2 r_w b) = {Q:.1f} / ({2 * rw:g} x {b:g}) = {pproj:.1f} MPa, '
      f'S = Y / p = {S_wp:.2f}   {verdict(S_wp)}')
    w('')

    # 4. eccentric bearing seat in the disc
    Fb = max(r['Fb'] for r in out['elastic'])
    pb = Fb / (2 * bore * b)
    S_b = Y / pb
    w('4. Disc bore on the eccentric bearing (projected pressure on the bore)')
    w(f'   F_b,max = {Fb:.0f} N (vector sum of all pin forces, elastic case)')
    w(f'   p = F_b / (D b) = {Fb:.0f} / ({2 * bore:g} x {b:g}) = {pb:.1f} MPa, S = Y / p = {S_b:.2f}   {verdict(S_b)}')
    w('')

    checks = [('ring pin contact (rigid)', S_rg), ('ring pin contact (elastic)', S_el),
              ('output pin contact', S_w), ('output hole bearing', S_wp), ('bore bearing', S_b)]
    worst = min(checks, key=lambda c: c[1])
    w('Summary')
    for name, S in checks:
        w(f'   {name:28s} S = {S:5.2f}  {verdict(S)}')
    w(f'   governs: {worst[0]}. To pass, p0 has to drop by {max(0, 1 - worst[1]):.0%} or more '
      f'(p0 ~ sqrt(F / b), so ~{1 / max(worst[1], 1e-9) ** 2:.1f}x the width at the same force).')
    w('')
    w('Not in this: creep and long-term allowables (lower than the short-term datasheet value), temperature, '
      'friction heating, moisture (PA12 absorbs a little), fatigue, profile errors. Datasheet tensile strength '
      'is used as Y; printed parts vary with build direction and print profile.')
    return '\n'.join(L)


def add_args(p):
    p.add_argument('--torque', type=float, default=7.65, help='output flange torque of the stage, N*m (7.65 = stall case)')
    p.add_argument('--width', type=float, default=8.0, help='disc thickness = contact length, mm')
    p.add_argument('--clear', type=float, default=0.1, help='disc-to-pin clearance for the elastic case, mm (cyc_pclear)')
    p.add_argument('--disc-E', type=float, default=1.8, help="disc Young's modulus, GPa (1.8 ~ printed PA12; steel 200)")
    p.add_argument('--disc-nu', type=float, default=0.4, help="disc Poisson's ratio")
    p.add_argument('--pin-E', type=float, default=200.0, help="pin Young's modulus, GPa (steel dowels)")
    p.add_argument('--pin-nu', type=float, default=0.3, help="pin Poisson's ratio")
    p.add_argument('--forces-png', help='save the force figure to this PNG instead of opening a window')
    p.add_argument('--hand-calc', action='store_true', help='print the plastic-disc failure hand calc (no plot)')
    p.add_argument('--yield', dest='yield_mpa', type=float, default=48.0,
                   help='disc strength used as yield, MPa (48 = HP MJF PA12 tensile strength, max load)')


def run(a, R, Rr, e, zp, Rw, rw, nw, bore=4.0):
    g = build(R, Rr, e, zp, a.width, a.clear, a.disc_E * 1e3, a.disc_nu, a.pin_E * 1e3, a.pin_nu, Rw, rw, nw)
    th, out = sweep(g, a.torque)
    if a.hand_calc:
        src = ('HP MJF PA12 datasheet, tensile strength at max load, XY and Z' if a.yield_mpa == 48.0
               else 'set with --yield')
        print(hand_calc(g, a.torque, th, out, a.yield_mpa, src, bore))
        return
    print(report(g, a.torque, th, out))
    plot(g, a.torque, th, out, a.forces_png)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--zp', type=int, default=11)
    p.add_argument('--pin-circle', type=float, default=19.0)
    p.add_argument('--pin-radius', type=float, default=2.0)
    p.add_argument('--ecc', type=float, default=1.0)
    p.add_argument('--output-pins', type=int, default=6)
    p.add_argument('--output-pin-radius', type=float, default=2.0)
    p.add_argument('--output-pin-circle', type=float, default=9.0)
    p.add_argument('--bore', type=float, default=4.0, help='disc bore radius (eccentric bearing seat), mm')
    add_args(p)
    a = p.parse_args()
    run(a, a.pin_circle, a.pin_radius, a.ecc, a.zp, a.output_pin_circle, a.output_pin_radius, a.output_pins, a.bore)
