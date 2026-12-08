#!/usr/bin/env python3
"""Compare the solver with reference solutions computed here, apart from it.

    python3 tools/independent.py --exe build/bin/yuzen --workdir /tmp/ind
    python3 tools/independent.py --exe build/bin/yuzen --workdir /tmp/ind --long

The problems of analytic.py are uniform films, small sinusoids and steady
states. Here the solution has structure in space, and the reference is built
by other means than the solver's: characteristics, shooting, a similarity
solution. Each reference is the same model's answer (or, marked, a limit of
it), so the difference is the solver's error and must fall with the grid.

    spinoff_*      a film of 10 um, uniform at first, spinning about the axis
                   of a 2-D square (Outlet edges, no capillary pressure):
                   with a generalized Newtonian viscosity it thins faster
                   where the stress is larger, away from the axis. Without
                   capillarity the axisymmetric equation is hyperbolic,
                       h_t + (1/r) d(r q)/dr = 0,  q = int_0^h z gdot(G z) dz,
                   G = rho w^2 r, and is solved here along its
                   characteristics, dr/dt = h gdot(G h), dh/dt =
                   -(rho w^2 dq/dG + q/r), by RK4 (Ellis: q in closed form;
                   Carreau: q = Phi(tau_w)/G^2, Phi = int_0^tau_w tau gdot
                   dtau taken in gdot, where tau(gdot) is explicit). The error
                   (relative to the thinning) away from the axis, r in
                   [0.2 L, 0.75 L], falls at second order in dx (and dt); on
                   the axis, an extremum, the limiter of the convection
                   scheme is first order. _ctrl: the Newtonian reference
                   misses the Ellis run by far more.
    gravity_*      a planar gravity current of fixed volume, no capillary
                   pressure, from the similarity solution of the power-law
                   thin-film equation, written into a restart file at the
                   time its front is at 1.5 mm, to the time it is at 3 mm:
                       h = t^-b f(x t^-b), b = n/(2n + 3),
                       f = [A (e_f^(n+1) - e^(n+1))]^(1/(n+2)),
                       A = (n+2)/(n+1) (b/C)^n, C = n/(2n+1) (rho g/K)^(1/n)
                   (n = 1: Huppert's). _newton: the Newtonian liquid, the
                   largest error over x < 0.9 x_f at second order in dx (its
                   front is vertical, of h ~ (x_f - x)^(1/3)). _carreau: the
                   Carreau liquid (n = 0.5) against the power law it tends
                   to at high shear, K = mu0 lambda^(n-1): close, and closer
                   for the larger lambda (the crest, where the shear
                   vanishes, keeps a Newtonian core).
    drop2d_*       (--long) a quarter drop at rest under the full curvature
                   and the disjoining pressure (contact angle 60 and 80 deg)
                   against the axisymmetric equilibrium of the same model,
                   K = lambda - Bs Pi(F), shot from the apex in arclength
                   (r, F, psi), its precursor matched to the run's volume:
                   the largest |h - F(r)| over the cells, at second order in
                   dx; _linear: how far the drop of the linear curvature is.
                   About 5 to 40 minutes a run; needs numpy and scipy.

--long adds the drops and finer grids of the rest (spinoff at 160 cells,
gravity_newton at 1600, gravity_carreau at 800).
"""

import argparse
import glob
import math
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analytic as A                                  # noqa: E402
from concz_vs_wm import edit_toml                     # noqa: E402
from equivalence import read_field, arr, fixed_steps, run  # noqa: E402

RHO, MU = A.RHO, A.MU


# --------------------------------------------------------------------------
#  Spin-off about the axis
# --------------------------------------------------------------------------
SO_W, SO_H0, SO_L, SO_T = 500.0, 1e-5, 5e-3, 2.0
SO_PAR = {"Ellis": {"HalfStress": 3.0, "Alpha": 2.5},
          "Carreau": {"TimeConstant": 0.1, "PowerIndex": 0.5, "InfiniteViscosity": 0.0},
          "Newtonian": {}}



def toml_path(p):
    """p for a TOML basic string: "/" whatever the OS, as the backslash of a
    Windows path would start an escape ("\\a" is refused)."""
    return p.replace("\\", "/")

def _gl(n):
    return A._gl(n)


_GL8 = _gl(8)


def carreau_tau(g, p):
    """tau(gdot) and dtau/dgdot of the Carreau law (explicit)."""
    lam, n, mi = p["TimeConstant"], p["PowerIndex"], p["InfiniteViscosity"]
    w = 1.0 + (lam * g) ** 2
    mu = mi + (MU - mi) * w ** ((n - 1) / 2)
    dmu = (MU - mi) * (n - 1) * lam * lam * g * w ** ((n - 3) / 2)
    return mu * g, mu + g * dmu


def carreau_gdot(tau, p):
    """gdot(tau): Newton on tau(gdot) = tau, kept in a bracket."""
    if tau <= 0:
        return 0.0
    lo, hi = 0.0, tau / MU
    while carreau_tau(hi, p)[0] < tau:
        lo, hi = hi, 2.0 * hi
    g = 0.5 * (lo + hi)
    for _ in range(200):
        t, dt = carreau_tau(g, p)
        if t < tau:
            lo = g
        else:
            hi = g
        gn = g - (t - tau) / dt
        if not lo < gn < hi:
            gn = 0.5 * (lo + hi)
        if abs(gn - g) <= 1e-15 * g:
            return gn
        g = gn
    return g


def carreau_phi(gw, p, panels=12):
    """Phi = int_0^tau_w tau gdot dtau = int_0^gw tau(g) g tau'(g) dg, by
    Gauss panels graded geometrically towards g = 0 (where the knee of the
    law is, at g ~ 1/lambda)."""
    if gw <= 0:
        return 0.0
    xs, ws = _GL8
    r = 0.5
    edges = [gw * r ** k for k in range(panels)] + [0.0]
    edges = edges[::-1]
    s = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        for x, w in zip(xs, ws):
            g = a + (b - a) * x
            t, dt = carreau_tau(g, p)
            s += w * (b - a) * t * g * dt
    return s


def so_flux(G, h, model):
    """q, dq/dG and gdot at the wall."""
    p = SO_PAR[model]
    if model == "Newtonian":
        return G * h ** 3 / (3 * MU), h ** 3 / (3 * MU), G * h / MU
    if model == "Ellis":
        th, a = p["HalfStress"], p["Alpha"]
        tw = G * h
        q = G * h ** 3 / (3 * MU) + G ** a * h ** (a + 2) / (MU * th ** (a - 1) * (a + 2))
        dq = h ** 3 / (3 * MU) + a * G ** (a - 1) * h ** (a + 2) / (MU * th ** (a - 1) * (a + 2))
        return q, dq, tw / MU * (1 + (tw / th) ** (a - 1))
    tw = G * h
    gw = carreau_gdot(tw, p)
    Phi = carreau_phi(gw, p)
    q = Phi / (G * G)
    #  q = Phi(G h)/G^2: dq/dG = -2 q/G + h tau_w gdot_w / G^2
    return q, -2.0 * q / G + h * tw * gw / (G * G), gw


def so_rhs(y, model):
    r, h = y
    G = RHO * SO_W * SO_W * r
    q, dq, gw = so_flux(G, h, model)
    return (h * gw, -(RHO * SO_W * SO_W * dq + q / r))


def so_reference(model, times, n=80, steps=1000):
    """h(r) at the times: characteristics from r0 in (0, 1.2 L], RK4 in
    `steps` steps over the last time, and the axis."""
    T = times[-1]
    dt = T / steps
    marks = {int(round(t / dt)): k for k, t in enumerate(times)}
    out = [([], []) for _ in times]
    for i in range(1, n + 1):
        y = (1.2 * SO_L * i / n, SO_H0)
        for s in range(1, steps + 1):
            k1 = so_rhs(y, model)
            k2 = so_rhs((y[0] + 0.5 * dt * k1[0], y[1] + 0.5 * dt * k1[1]), model)
            k3 = so_rhs((y[0] + 0.5 * dt * k2[0], y[1] + 0.5 * dt * k2[1]), model)
            k4 = so_rhs((y[0] + dt * k3[0], y[1] + dt * k3[1]), model)
            y = (y[0] + dt * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6,
                 y[1] + dt * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6)
            if s in marks:
                out[marks[s]][0].append(y[0])
                out[marks[s]][1].append(y[1])
    #  the axis: the stress vanishes there, so the film thins as the
    #  Newtonian one does (Emslie, Bonner and Peck)
    for (rr, hh), t in zip(out, times):
        rr.insert(0, 0.0)
        hh.insert(0, SO_H0 / math.sqrt(1.0 + 4.0 * RHO * SO_W * SO_W * SO_H0 * SO_H0 * t / (3.0 * MU)))
        if any(b <= a for a, b in zip(rr, rr[1:])):
            raise RuntimeError("characteristics crossed")
    return out


def interp(x, xs, ys):
    """Piecewise cubic (Catmull-Rom on the nodes) value at x; ys[0] below xs[0]."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        m = (lo + hi) // 2
        if xs[m] <= x:
            lo = m
        else:
            hi = m
    i = lo
    t = (x - xs[i]) / (xs[i + 1] - xs[i])

    def slope(j):
        a, b = max(j - 1, 0), min(j + 1, len(xs) - 1)
        return (ys[b] - ys[a]) / (xs[b] - xs[a])
    d0, d1 = slope(i) * (xs[i + 1] - xs[i]), slope(i + 1) * (xs[i + 1] - xs[i])
    t2, t3 = t * t, t * t * t
    return ((2 * t3 - 3 * t2 + 1) * ys[i] + (t3 - 2 * t2 + t) * d0
            + (-2 * t3 + 3 * t2) * ys[i + 1] + (t3 - t2) * d1)


_SO_REF = {}
_SO_RUN = {}


def so_run(workdir, exe, model, nx, dt):
    key = (model, nx, dt)
    if key in _SO_RUN:
        return _SO_RUN[key]
    s = A.quiet(A.case("leveling_2d_reg"), twoD=True, periodic=False)
    s = A.wave_film(s, 1.0, 0.0, 1.0, 1.0)
    ex = {"Grid": {"Dimension": '"xyh"', "Xmin": repr(-SO_L), "Xmax": repr(SO_L), "Nx": str(nx),
                   "Ymin": repr(-SO_L), "Ymax": repr(SO_L), "Ny": str(nx)},
          "Substrate": {"TotalHeight": "0.0"},
          "Initial.SurfaceShape": {"TotalHeight": repr(SO_H0)},
          "Physics.LaplacePressure": {"Enable": "false"},
          "Physics.ConcField": {"Model": '"None"'},
          "Fluid.Viscosity": {"BaseValue": repr(MU), "Exponent": "0.0"},
          "Physics.Centrifugal": {"Enable": "true", "RotationRate": repr(SO_W), "RotationAxis": arr(0.0, 0.0)},
          "Boundary.XminBC": {"Type": '"Outlet"'}, "Boundary.XmaxBC": {"Type": '"Outlet"'},
          "Boundary.YminBC": {"Type": '"Outlet"'}, "Boundary.YmaxBC": {"Type": '"Outlet"'}}
    if model != "Newtonian":
        ex["Fluid.Rheology"] = dict({"Model": '"%s"' % model},
                                    **{k: repr(v) for k, v in SO_PAR[model].items()})
    s = edit_toml(s, {}, ex)
    steps = int(round(SO_T / dt))
    s = fixed_steps(s, dt, steps, SO_T)
    d = os.path.join(workdir, "spinoff_%s_%d_%g" % (model, nx, dt))
    rc, log = run(exe, d, "a", s, 3600)
    if rc != 0:
        raise RuntimeError("run failed: " + log[-400:])
    _SO_RUN[key] = A.fields(os.path.join(d, "a"), SO_T)[-1]
    return _SO_RUN[key]


def check_spinoff(workdir, exe, model, nx, dt, ref_model=None):
    """(largest error on r <= 0.75 L, largest on 0.2 L <= r <= 0.75 L), both
    relative to the thinning h0 - h."""
    rm = ref_model or model
    if rm not in _SO_REF:
        _SO_REF[rm] = so_reference(rm, [SO_T])[-1]
    rr, hr = _SO_REF[rm]
    t, (f, _, _, _) = so_run(workdir, exe, model, nx, dt)
    worst, away = 0.0, 0.0
    for k in range(len(f["HH"])):
        x, y = f["xx"][k] * 1e-3, f["yy"][k] * 1e-3
        if abs(x) > SO_L or abs(y) > SO_L:
            continue
        r = math.hypot(x, y)
        if r > 0.75 * SO_L:
            continue
        href = interp(r, rr, hr)
        e = abs(f["HH"][k] * 1e-6 - href) / (SO_H0 - href)
        worst = max(worst, e)
        if r >= 0.2 * SO_L:
            away = max(away, e)
    return worst, away


# --------------------------------------------------------------------------
#  Gravity current
# --------------------------------------------------------------------------
GC_RHO, GC_G, GC_MU0 = 1000.0, 9.80665, 0.1
GC_VH, GC_XD, GC_HP = 1.0e-6, 6e-3, 2e-6     # half volume [m^2], domain [m], precursor [m]


class Similarity:
    """The similarity solution of the power-law thin-film equation."""

    def __init__(self, n, K):
        self.n, self.K = n, K
        self.b = n / (2 * n + 3)
        self.C = n / (2 * n + 1) * (GC_RHO * GC_G / K) ** (1 / n)
        self.A = (n + 2) / (n + 1) * (self.b / self.C) ** n
        a, bb = n + 1, 1 / (n + 2)                       # int_0^1 (1 - s^a)^bb ds = B(1/a, bb + 1)/a
        In = math.gamma(1 / a) * math.gamma(bb + 1) / (a * math.gamma(1 / a + bb + 1))
        self.ef = (GC_VH / (self.A ** (1 / (n + 2)) * In)) ** ((n + 2) / (2 * n + 3))

    def h(self, x, t):
        e = abs(x) * t ** -self.b
        v = self.ef ** (self.n + 1) - e ** (self.n + 1)
        return t ** -self.b * (self.A * v) ** (1 / (self.n + 2)) if v > 0 else 0.0

    def xf(self, t):
        return self.ef * t ** self.b

    def t_of(self, xf):
        return (xf / self.ef) ** (1 / self.b)


def gc_base(nx, rheo):
    s = A.quiet(A.case("leveling_1d_reg"), periodic=False)
    s = A.wave_film(s, 1.0, 0.0, 1.0)
    ex = {"Grid": {"Xmin": "0.0", "Xmax": repr(GC_XD), "Nx": str(nx)},
          "Substrate": {"TotalHeight": "0.0"},
          "Initial.SurfaceShape": {"TotalHeight": repr(GC_HP)},
          "Physics.LaplacePressure": {"Enable": "false"},
          "Physics.VerticalGravity": {"Enable": "true", "Acceleration": repr(GC_G)},
          "Physics.ConcField": {"Model": '"None"'},
          "Fluid.Density": {"Value": repr(GC_RHO)},
          "Fluid.Viscosity": {"BaseValue": repr(GC_MU0), "Exponent": "0.0"},
          "Boundary.XminBC": {"Type": '"Symmetry"'}, "Boundary.XmaxBC": {"Type": '"Symmetry"'}}
    if rheo:
        ex["Fluid.Rheology"] = rheo
    return edit_toml(s, {}, ex)


def gc_initial(sim, t0, xs, smooth):
    """The similarity profile at the cell centres; smoothed over `smooth`
    cells (a Gaussian) where its front is too steep for the shear-thinning
    runs to start from."""
    if smooth <= 0:
        return [sim.h(x, t0) for x in xs]
    sw = smooth * (xs[2] - xs[1])
    out = []
    for x in xs:
        num = den = 0.0
        for k in range(-200, 201):
            xx = x + 4.0 * sw * k / 200
            w = math.exp(-0.5 * (4.0 * k / 200) ** 2)
            num += w * sim.h(xx, t0)
            den += w
        out.append(num / den)
    return out


def check_gravity(workdir, exe, nx, newton, lam=None, smooth=0.0, crit=1e-3):
    """(largest |h - h_sim| over x < 0.9 x_f relative to the apex, relative
    error of the front at 1 % of the apex)."""
    if newton:
        sim, rheo, tag = Similarity(1.0, GC_MU0), None, "newton"
    else:
        n = 0.5
        sim = Similarity(n, GC_MU0 * lam ** (n - 1))
        rheo = {"Model": '"Carreau"', "TimeConstant": repr(lam), "PowerIndex": repr(n),
                "InfiniteViscosity": "0.0"}
        tag = "carreau_l%g" % lam
    t0, t1 = sim.t_of(1.5e-3), sim.t_of(3e-3)
    d = os.path.join(workdir, "gravity_%s_%d" % (tag, nx))
    #  the field layout from a run of one step, the profile written into it
    rc, log = run(exe, d + "_layout", "a", fixed_steps(gc_base(nx, rheo), 1e-9, 1, 1e-9), 600)
    if rc != 0:
        raise RuntimeError("run failed: " + log[-400:])
    with open(sorted(glob.glob(d + "_layout/a/field*.dat"))[0], encoding="utf-8") as f:
        lines = f.read().splitlines()
    xs = [float(ln.split()[0]) * 1e-3 for ln in lines[1:]]
    h0 = gc_initial(sim, t0, xs, smooth)
    out = [lines[0]]
    for ln, hh in zip(lines[1:], h0):
        c = ln.split()
        c[1] = c[4] = "%.17e" % ((hh + GC_HP) * 1e6)       # HS, HH (SS = 0)
        out.append("\t".join(c))
    os.makedirs(d, exist_ok=True)
    init = os.path.join(os.path.abspath(d), "init.dat")
    with open(init, "w", encoding="utf-8") as f:
        f.write("\n".join(out) + "\n")
    s = fixed_steps(gc_base(nx, rheo), (t1 - t0) * 1e-6, 10 ** 7, t1 - t0)
    s = edit_toml(s, {}, {"Numerics": {"EndTime": repr(t1)},
                          "Numerics.TimeStepControl": {"Enable": "true", "Criterion": repr(crit)},
                          "Restart": {"Enable": "true", "FileName": '"%s"' % toml_path(init),
                                      "ASCII": "true", "RestartTime": repr(t0)}})
    rc, log = run(exe, d, "a", s, 3600)
    if rc != 0:
        raise RuntimeError("run failed: " + log[-400:])
    with open(os.path.join(d, "a", "History.dat"), encoding="utf-8") as f:
        hist = f.read().splitlines()
    t = float(hist[-1].split()[0])
    f = read_field(sorted(glob.glob(os.path.join(d, "a", "field*.dat")))[-1])[0]
    x = [v * 1e-3 for v in f["xx"]]
    h = [v * 1e-6 - GC_HP for v in f["HH"]]
    pts = [(xx, hh) for xx, hh in zip(x, h) if 0 < xx < GC_XD]
    hs = [sim.h(xx, t) for xx, _ in pts]
    hmax = max(hs)
    err = max(abs(hh - s_) for (xx, hh), s_ in zip(pts, hs) if xx < 0.9 * sim.xf(t)) / hmax
    lev = 0.01 * hmax

    def front(prof):
        for k in range(1, len(prof)):
            if prof[k][1] < lev <= prof[k - 1][1]:
                (xa, ha), (xb, hb) = prof[k - 1], prof[k]
                return xa + (ha - lev) / (ha - hb) * (xb - xa)
        return float("nan")
    xf = front(pts)
    xfs = front([(xx, s_) for (xx, _), s_ in zip(pts, hs)])
    return err, xf / xfs - 1.0


# --------------------------------------------------------------------------
#  The 2-D drop at rest (--long; numpy and scipy)
# --------------------------------------------------------------------------
def drop_reference(Vq, theta, full):
    """(Fmax, Ff, r, F) of the axisymmetric equilibrium whose quarter over
    [0, L/2]^2 holds the volume Vq."""
    import numpy as np
    from scipy.integrate import solve_ivp
    hs, L = A.CURV_HS, A.CURV_L
    th = math.radians(theta)
    Bs = 2 * (1 - math.cos(th)) / hs if full else th * th / hs
    pi_ = lambda F: (hs / F) ** 3 - (hs / F) ** 2

    def shoot(Fmax, Ff):
        lam = Bs * pi_(Ff)
        K = lambda F: lam - Bs * pi_(F)
        below = lambda s, y: y[1] - Ff
        below.terminal = True
        if full:
            def f(s, y):
                r, F, psi = y
                k = K(F)
                return [math.cos(psi), math.sin(psi), k - (math.sin(psi) / r if r > 0 else 0.5 * k)]
            turn = lambda s, y: y[2]
            s0, k0 = 1e-9, K(Fmax)
            y0 = [s0, Fmax + 0.25 * k0 * s0 * s0, 0.5 * k0 * s0]
        else:
            def f(s, y):
                #  (r, F, F') in r itself
                return [1.0, y[2], K(y[1]) - y[2] / y[0]]
            turn = lambda s, y: y[2]
            s0, k0 = 1e-9, K(Fmax)
            y0 = [s0, Fmax + 0.25 * k0 * s0 * s0, 0.5 * k0 * s0]
        turn.terminal = True
        turn.direction = 1
        return solve_ivp(f, (s0, 1e-2), y0, rtol=1e-11, atol=1e-18, events=[below, turn],
                         max_step=L / 2000)

    def drop(Ff):
        high = lambda Fm: len(shoot(Fm, Ff).t_events[0]) > 0
        lo = Ff * 1.5
        hi = lo * 1.5
        while not high(hi):
            lo, hi = hi, hi * 1.5
        while hi - lo > 1e-13 * hi:
            mid = 0.5 * (lo + hi)
            if high(mid):
                hi = mid
            else:
                lo = mid
        sol = shoot(lo, Ff)
        return lo, np.asarray(sol.y[0]), np.asarray(sol.y[1])

    Aq = (L / 2) ** 2

    def g(Ff):
        _, r, F = drop(Ff)
        return math.log(Ff * Aq + 0.25 * np.trapezoid((F - Ff) * 2 * math.pi * r, r)) - math.log(Vq)
    a, b = hs * 1.01, hs * 1.03
    ga, gb = g(a), g(b)
    for _ in range(30):
        c = min(max(b - gb * (b - a) / (gb - ga), hs * (1 + 1e-6)), hs * 1.5)
        a, ga, b = b, gb, c
        gb = g(b)
        if abs(gb) < 1e-12:
            break
    Fmax, r, F = drop(b)
    return Fmax, b, r, F


_DROP = {}


def check_drop2d(workdir, exe, nx, theta):
    """(largest |h - F(r)| / Fmax over the cells, |apex error| / Fmax, how far
    the linear-curvature drop's apex is / Fmax)."""
    import numpy as np
    key = (nx, theta)
    if key in _DROP:
        return _DROP[key]
    d = os.path.join(workdir, "drop2d_n%d_t%g" % (nx, theta))
    rc, log = run(exe, d, "a", A.curv_drop_src(nx, theta, True, twoD=True), 4 * 3600)
    if rc != 0:
        raise RuntimeError("run failed: " + log[-400:])
    f = read_field(sorted(glob.glob(os.path.join(d, "a", "field*.dat")))[-1])[0]
    L = A.CURV_L
    x = np.array(f["xx"]) * 1e-3
    y = np.array(f["yy"]) * 1e-3
    h = np.array(f["HH"]) * 1e-6
    m = (x > 0) & (x < L / 2) & (y > 0) & (y < L / 2)
    x, y, h = x[m], y[m], h[m]
    dx = (L / 2) / nx
    Vq = h.sum() * dx * dx
    Fmax, Ff, r, F = drop_reference(Vq, theta, True)
    Fo, _, _, _ = drop_reference(Vq, theta, False)
    rc_ = np.hypot(x, y)
    hr = np.interp(rc_, r, F, right=Ff)
    k = np.argmin(rc_)
    _DROP[key] = (float(np.max(np.abs(h - hr)) / Fmax), float(abs(h[k] - hr[k]) / Fmax),
                  abs(Fo - Fmax) / Fmax)
    return _DROP[key]


# --------------------------------------------------------------------------
def order(e_coarse, e_fine, ratio=2.0):
    return math.log(e_coarse / e_fine) / math.log(ratio)


def plan(W, X, long_):
    """(name, what, function returning the measured value, lower, upper)."""
    P = []
    for model in ("Ellis", "Carreau"):
        def so_order(model=model):
            a = check_spinoff(W, X, model, 40, 0.02)[1]
            b = check_spinoff(W, X, model, 80, 0.01)[1]
            return order(a, b)
        P.append(("spinoff_%s" % model.lower(),
                  "%s spin-off about the axis, error away from the axis, order in dx (40, 80)" % model,
                  so_order, 1.4, 2.6))
        P.append(("spinoff_%s_80" % model.lower(),
                  "... the largest error at 80 cells, the axis included",
                  lambda model=model: check_spinoff(W, X, model, 80, 0.01)[0], 0.0, 8e-3))
    P.append(("spinoff_ctrl", "the Ellis run against the Newtonian reference (must miss)",
              lambda: check_spinoff(W, X, "Ellis", 80, 0.01, ref_model="Newtonian")[1], 0.2, 1e9))
    P.append(("spinoff_newton", "the Newtonian run against its reference (uniform, EBP)",
              lambda: check_spinoff(W, X, "Newtonian", 40, 0.02)[0], 0.0, 1e-4))

    def gn_order():
        a = check_gravity(W, X, 400, True)[0]
        b = check_gravity(W, X, 800, True)[0]
        return order(a, b)
    P.append(("gravity_newton", "Newtonian gravity current against Huppert's, order in dx (400, 800)",
              gn_order, 1.6, 2.6))
    P.append(("gravity_newton_front", "... the front at 800 cells, relative error",
              lambda: abs(check_gravity(W, X, 800, True)[1]), 0.0, 0.05))
    P.append(("gravity_carreau", "Carreau (lambda 10 s, n 0.5) against the power law, at 400 cells",
              lambda: check_gravity(W, X, 400, False, 10.0, smooth=3.0, crit=1e-2)[0], 0.0, 8e-3))
    P.append(("gravity_carreau_l1", "... lambda 1 s: the Newtonian core at the crest, a larger gap",
              lambda: check_gravity(W, X, 400, False, 1.0, smooth=3.0, crit=1e-2)[0], 8e-3, 3e-2))
    if long_:
        for model in ("Ellis", "Carreau"):
            def so_order2(model=model):
                a = check_spinoff(W, X, model, 80, 0.01)[1]
                b = check_spinoff(W, X, model, 160, 0.005)[1]
                return order(a, b)
            P.append(("spinoff_%s_fine" % model.lower(), "... order in dx (80, 160)", so_order2, 1.4, 2.6))

        def gn_order2():
            a = check_gravity(W, X, 800, True)[0]
            b = check_gravity(W, X, 1600, True)[0]
            return order(a, b)
        P.append(("gravity_newton_fine", "... order in dx (800, 1600)", gn_order2, 1.2, 2.6))
        P.append(("gravity_carreau_800", "Carreau (lambda 10 s) at 800 cells",
                  lambda: check_gravity(W, X, 800, False, 10.0, smooth=3.0, crit=1e-2)[0], 0.0, 6e-3))
        for theta in (60.0, 80.0):
            P.append(("drop2d_%g" % theta, "2-D drop at %g deg, largest |h - F(r)| / Fmax at 64 cells" % theta,
                      lambda theta=theta: check_drop2d(W, X, 64, theta)[0], 0.0, 4e-3))
            P.append(("drop2d_%g_linear" % theta, "... the linear-curvature drop's apex, how far (/ Fmax)",
                      lambda theta=theta: check_drop2d(W, X, 64, theta)[2], 1e-2, 1.0))

        def drop_order():
            a = check_drop2d(W, X, 64, 60.0)[0]
            b = check_drop2d(W, X, 96, 60.0)[0]
            return order(a, b, 96.0 / 64.0)
        P.append(("drop2d_60_order", "... order in dx (64, 96)", drop_order, 1.6, 2.6))
    return P


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--only", action="append", help="run only this check (repeatable)")
    ap.add_argument("--long", action="store_true", help="the drops and the finer grids too")
    args = ap.parse_args()
    X = os.path.abspath(args.exe)
    W = args.workdir
    shutil.rmtree(W, ignore_errors=True)
    bad = 0
    for name, what, fn, lo, hi in plan(W, X, args.long):
        if args.only and name not in args.only:
            continue
        try:
            v = fn()
        except Exception as e:
            print("FAIL %-22s %s: %s" % (name, what, e))
            bad += 1
            continue
        ok = lo <= v <= hi
        bad += not ok
        print("%s %-22s %-70s %.3g  (allowed %g .. %g)" % ("ok  " if ok else "FAIL", name, what, v, lo, hi),
              flush=True)
    print("%d failure(s)" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
