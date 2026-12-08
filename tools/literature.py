#!/usr/bin/env python3
"""Comparison with published results (the numbers of validation.md §9.3).

    python3 tools/literature.py --exe build/bin/yuzen --workdir /tmp/lit [--only NAME ...]

Three problems from the literature, each against a reference built here
apart from the solver and checked against the paper:

  jenekhe   Jenekhe and Schuldt, Ind. Eng. Chem. Fundam. 23 (1984) 432:
            Carreau films spun off a disk without capillarity, De = 10,
            n = 0.95, 0.6, 0.2, uniform, Gaussian and sinusoidal initial
            films (their Figs 1-3), against the characteristics of the
            film equation (dr/dt = h gdot_w, dh/dt = -(rho w^2 dq/dG +
            q/r) along them, q the Carreau flux of the forcing G = rho w^2
            r). 2-D quarter of the disk, 96 x 96 cells (--nx); --nx 64
            as well gives the order.
  acrivos   Acrivos, Shah and Petersen, J. Appl. Phys. 31 (1960) 963: an
            initially uniform power-law film (their Figs 2, 3, n = 0.9 and
            0.5), the closed form of the film's height, against Carreau at
            De = 1000, which tends to the power law away from the axis.
  weidner   Weidner and Schwartz, Phys. Fluids 6 (1994) 3535: an Ellis
            film running down a vertical wall (B = 0.01, alpha = 2,
            tan theta_c^ = 1). Their eq (8), a contact line, is solved by
            shooting (their ridge heights); Yuzen's model of the contact
            line (a precursor h*/h1 = 0.02 and the disjoining pressure) has
            a travelling wave of its own, solved likewise, and Yuzen is run
            from it for four capillary lengths with a FreshInlet and an
            Outlet, 5250 cells (dx^ = 0.004).

Every film of the spin-off is the film the reference starts from, the
precursor (0.001 h0) included: the precursor thins with the film, and
subtracted afterwards it would leave an error of 1e-3.

numpy and scipy; the full run takes about two hours on two cores (jenekhe
most of it), the runs one at a time. The papers' figures are not
reproduced here; the tool prints numbers only.
"""
import argparse, glob, math, os, sys
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analytic as A                                   # noqa: E402
from concz_vs_wm import edit_toml                      # noqa: E402
from equivalence import read_field, arr, run           # noqa: E402


# ======================================================================
#  Spin-off of a Carreau film (Jenekhe and Schuldt; Acrivos et al.)
# ======================================================================
RHO, ETA0, H0, R0, W = 1000.0, 0.1, 1.0e-5, 5.0e-3, 500.0
PREC = 0.001                                       # the precursor, of h0
PROFILES = {"uniform": lambda R: 1.0 + 0 * R,
            "gauss": lambda R: np.exp(-R * R),
            "sine": lambda R: 1.0 + 0.15 * np.cos(9 * np.pi * R / 2)}



def toml_path(p):
    """p for a TOML basic string: "/" whatever the OS, as the backslash of a
    Windows path would start an escape ("\\a" is refused)."""
    return p.replace("\\", "/")

def spin_params(n, De):
    """(lambda, t0): De^n = lambda gN, gN the Newtonian wall shear rate at
    R = H = 1 (their eq 19); t0 the time scale of their eq 20."""
    gN = RHO * W * W * R0 * H0 / ETA0
    lam = De ** n / gN
    K = ETA0 * lam ** (n - 1)
    t0 = (2 * n + 1) / n * ((RHO * W * W / K) * R0 ** (1 - n) * H0 ** (n + 1)) ** (-1 / n)
    return lam, t0


class Carreau:
    def __init__(self, n, lam):
        self.n, self.lam = n, lam

    def tau(self, g):
        return ETA0 * (1 + (self.lam * g) ** 2) ** ((self.n - 1) / 2) * g

    def dtau(self, g):
        n, l = self.n, self.lam
        w = 1 + (l * g) ** 2
        return ETA0 * (w ** ((n - 1) / 2) + g * (n - 1) * l * l * g * w ** ((n - 3) / 2))

    def gdot(self, t):
        if t <= 0:
            return 0.0
        f = lambda lg: math.log(self.tau(math.exp(lg))) - math.log(t)
        lo = math.log(t / ETA0) - 1
        hi = lo + 2
        while f(hi) < 0:
            hi += 2
        return math.exp(brentq(f, lo, hi, xtol=1e-14, rtol=1e-15))

    def flux(self, G, h):
        """q, dq/dG and the wall shear rate of the forcing G on the film h"""
        tw = G * h
        gw = self.gdot(tw)
        Phi = quad(lambda g: self.tau(g) * g * self.dtau(g), 0, gw, epsabs=0, epsrel=1e-12, limit=200)[0]
        q = Phi / (G * G)
        return q, -2 * q / G + h * tw * gw / (G * G), gw


def characteristics(n, De, prof, times, m=240, Rmax=1.25):
    """The film along m characteristics from R in (0, Rmax], and on the axis
    (no stress there: Emslie's Newtonian thinning); [(R, H)] at each time."""
    lam, t0 = spin_params(n, De)
    c = Carreau(n, lam)
    w2 = RHO * W * W
    f0 = lambda R: float(PROFILES[prof](R)) + PREC

    def rhs(t, y):
        r, h = y
        q, dq, gw = c.flux(w2 * r, h)
        return [h * gw, -(w2 * dq + q / r)]
    out = [([], []) for _ in times]
    for i in range(1, m + 1):
        R = Rmax * i / m
        sol = solve_ivp(rhs, (0, times[-1] * t0), [R * R0, f0(R) * H0], t_eval=[T * t0 for T in times],
                        rtol=1e-10, atol=[1e-12, 1e-16], method="DOP853")
        for k in range(len(times)):
            out[k][0].append(sol.y[0][k] / R0)
            out[k][1].append(sol.y[1][k] / H0)
    for k, T in enumerate(times):
        h0 = f0(0.0) * H0
        out[k][0].insert(0, 0.0)
        out[k][1].insert(0, h0 / math.sqrt(1 + 4 * w2 * h0 * h0 * T * t0 / (3 * ETA0)) / H0)
        rr, hh = out[k]
        #  characteristics that crossed beyond the compared range (the front
        #  of a film thinning outward) are dropped
        for j in range(1, len(rr)):
            if rr[j] <= rr[j - 1]:
                if rr[j - 1] < 1.05:
                    raise RuntimeError("characteristics crossed: %s n=%g T=%g r=%g" % (prof, n, T, rr[j]))
                del rr[j - 1:], hh[j - 1:]
                break
    return out


def spin_run(exe, workdir, n, De, prof, nx, times):
    """Yuzen on the quarter [0, L]^2 of the disk (Symmetry on the axes,
    Outlet beyond), Carreau, no capillary pressure, from the film of
    PROFILES[prof] plus the precursor; (R, H) of every cell at each time."""
    lam, t0 = spin_params(n, De)
    #  a film thinning outward steepens into a front beyond R = 1: the domain
    #  ends before it, and beyond R = 1 the initial film is held at its value
    #  there (the film at R <= 1 depends on that at R <= 1 alone: no
    #  capillarity, every characteristic runs outward)
    L = (1.2 if prof == "uniform" else 1.05) * R0
    s = A.quiet(A.case("leveling_2d_reg"), twoD=True, periodic=False)
    s = A.wave_film(s, 1.0, 0.0, 1.0, 1.0)
    s = edit_toml(s, {}, {
        "Grid": {"Dimension": '"xyh"', "Xmin": "0.0", "Xmax": repr(L), "Nx": str(nx),
                 "Ymin": "0.0", "Ymax": repr(L), "Ny": str(nx)},
        "Substrate": {"TotalHeight": "0.0"},
        "Initial.SurfaceShape": {"TotalHeight": repr(H0), "PrecursorRatio": repr(PREC)},
        "Physics.LaplacePressure": {"Enable": "false"},
        "Physics.ConcField": {"Model": '"None"'},
        "Fluid.Density": {"Value": repr(RHO)},
        "Fluid.Viscosity": {"BaseValue": repr(ETA0), "Exponent": "0.0"},
        "Fluid.Rheology": {"Model": '"Carreau"', "TimeConstant": repr(lam), "PowerIndex": repr(n)},
        "Physics.Centrifugal": {"Enable": "true", "RotationRate": repr(W), "RotationAxis": arr(0.0, 0.0)},
        "Boundary.XminBC": {"Type": '"Symmetry"'}, "Boundary.XmaxBC": {"Type": '"Outlet"'},
        "Boundary.YminBC": {"Type": '"Symmetry"'}, "Boundary.YmaxBC": {"Type": '"Outlet"'}})
    d = os.path.join(workdir, "spin_%s_n%g_De%g_%d" % (prof, n, De, nx))

    def film(r):
        return (float(PROFILES[prof](min(r / R0, 1.0))) + PREC) * H0
    init = restart_file(exe, s, d, lambda c, hdr: film(math.hypot(float(c[hdr.index("xx[mm]")]),
                                                                 float(c[hdr.index("yy[mm]")])) * 1e-3))
    tt = [T * t0 for T in times]
    s = edit_toml(s, {}, {"Numerics": {"InitialDt": repr(tt[0] * 1e-4), "EndTime": repr(tt[-1]),
                                       "MaxSteps": "100000000", "SteadyStateCriterion": "-1.0"},
                          "Numerics.TimeStepControl": {"Enable": "true", "Criterion": "1e-4"},
                          "Output.FieldData": {"Times": arr(*tt), "ExactTimes": "true", "TimeInterval": "__DEL__"},
                          "Output.GeneralHistory": {"TimeInterval": repr(tt[-1] / 400)},
                          "Output.CalcInfo": {"TimeInterval": repr(tt[-1] / 400)},
                          "Output.ProbeList": {"TimeInterval": repr(tt[-1] / 400)},
                          "Restart": {"Enable": "true", "FileName": '"%s"' % toml_path(init), "ASCII": "true",
                                      "RestartTime": "0.0"}})
    s = "\n".join(l for l in s.split("\n") if "__DEL__" not in l)
    rc, log = run(exe, d, "a", s, 14400)
    if rc != 0:
        raise RuntimeError(log[-800:])
    res = []
    for p in sorted(glob.glob(os.path.join(d, "a", "field*.dat")))[1:len(times) + 1]:
        f = read_field(p)[0]
        res.append((np.hypot(np.array(f["xx"]), np.array(f["yy"])) * 1e-3 / R0,
                    np.array(f["HH"]) * 1e-6 / H0))
    return res


def restart_file(exe, s, d, film):
    """A restart file of the grid of s whose film is film(columns, header) [m]."""
    lay = edit_toml(s, {}, {"Numerics": {"InitialDt": "1e-9", "MaxSteps": "1", "EndTime": "1e-9"},
                             "Numerics.TimeStepControl": {"Enable": "false"}})
    rc, log = run(exe, d + "_layout", "a", lay, 600)
    if rc != 0:
        raise RuntimeError(log[-500:])
    lines = open(sorted(glob.glob(d + "_layout/a/field*.dat"))[0], encoding="utf-8").read().splitlines()
    hdr = lines[0].split()
    ihs, ihh = hdr.index("HS[um]"), hdr.index("HH[um]")
    out = [lines[0]]
    for ln in lines[1:]:
        c = ln.split()
        c[ihs] = c[ihh] = "%.17e" % (film(c, hdr) * 1e6)
        out.append("\t".join(c))
    os.makedirs(d, exist_ok=True)
    init = os.path.join(os.path.abspath(d), "init.dat")
    open(init, "w", encoding="utf-8").write("\n".join(out) + "\n")
    return init


def check_jenekhe(workdir, exe, nx=96):
    De, times = 10.0, [0.05, 0.2, 0.8, 3.2]
    print("Jenekhe & Schuldt: Carreau, De = 10, %d x %d cells; max |H - H_char| at T = %s"
          % (nx, nx, ", ".join("%g" % t for t in times)))
    for prof in ("uniform", "gauss", "sine"):
        for n in (0.95, 0.6, 0.2):
            ref = characteristics(n, De, prof, times)
            yz = spin_run(exe, workdir, n, De, prof, nx, times)
            errs = []
            for k in range(len(times)):
                r, h = yz[k]
                sel = (r <= (1.0 if prof == "uniform" else 0.95)) & (r > 0)
                errs.append(float(np.max(np.abs(h[sel] - np.interp(r[sel], ref[k][0], ref[k][1])))))
            print("  %-8s n = %-5g %s" % (prof, n, "  ".join("%.2e" % e for e in errs)), flush=True)


def power_law_H(n, T, R):
    """Acrivos et al. in the variables of Jenekhe and Schuldt (their eq 20):
    T R^((1-n)/n) = n/(3n+1) [H^-(n+1)/n - H^-(2n+1)(1-n)/(n(n+1))]"""
    a, b = (n + 1) / n, (2 * n + 1) * (1 - n) / (n * (n + 1))
    lhs = T * R ** ((1 - n) / n) * (3 * n + 1) / n
    return brentq(lambda H: H ** -a - H ** -b - lhs, 1e-6, 1.0)


def check_acrivos(workdir, exe, nx=96):
    De, times = 1000.0, [0.2, 2.0]
    #  the closed form at the abscissae of the paper's Fig 3 (n = 1/2:
    #  x = 5 T R = 1 and 10)
    print("Acrivos et al.: closed form H(x = 1) = %.3f, H(x = 10) = %.3f (n = 1/2)"
          % (power_law_H(0.5, 0.2, 1.0), power_law_H(0.5, 2.0, 1.0)))
    print("  Carreau at De = 1000, %d x %d cells, against the power law: max |H - H_pl|" % (nx, nx))
    for n in (0.5, 0.9):
        yz = spin_run(exe, workdir, n, De, "uniform", nx, times)
        for k, T in enumerate(times):
            r, h = yz[k]
            sel = (r >= 0.1) & (r <= 1.0)
            #  the film from H(0) = 1 + PREC: T scaled with t0 ~ h0^-(n+1)/n
            e = 1.0 + PREC
            hp = np.array([e * power_law_H(n, T * e ** ((n + 1) / n), R) for R in r[sel]])
            dd = np.abs(h[sel] - hp)
            print("  n = %g T = %g: %.2e over R in [0.1, 1], %.2e over R in [0.5, 1]"
                  % (n, T, dd.max(), dd[r[sel] >= 0.5].max()), flush=True)


# ======================================================================
#  An Ellis film down a vertical wall (Weidner and Schwartz)
# ======================================================================
G, SIG, H1 = 9.80665, 0.03, 1.0e-5
LU = (SIG * H1 / (RHO * G)) ** (1 / 3)              # the length of x^
TANC = (RHO * G * H1 * H1 / SIG) ** (1 / 3)         # tan theta_c for tan theta_c^ = 1


def ws_hppp(h, B, al):
    """h''' from their eq (8): s h^3 [1 + 3/(a+2) |s B h|^(a-1)] = h C, s = h''' + 1"""
    C = 1 + 3 / (al + 2) * B ** (al - 1)
    rhs = C / (h * h)
    f = lambda s: s * (1 + 3 / (al + 2) * abs(s * B * h) ** (al - 1)) - rhs
    hi = max(rhs, 1e-300)
    while f(hi) < 0:
        hi *= 2
    return brentq(f, 0.0, hi, xtol=1e-15 * hi, rtol=1e-15) - 1


def ws_shoot(a, B, al, x0=-12.0, hstop=1e-6):
    """From their upstream linearization (eq 12) to h = 0."""
    D = (al * (2 + 3 * B) + 4 + 3 * B) / (al * (1 + 3 * B) + 2)
    k = D ** (1 / 3)
    z = complex(k / 2, math.sqrt(3) * k / 2)
    e = math.exp(k * x0 / 2)
    ph = complex(math.cos(math.sqrt(3) * k * x0 / 2), math.sin(math.sqrt(3) * k * x0 / 2))
    v = [a * (e * ph * z ** j).real for j in range(3)]
    y0 = [1 + v[0], v[1], v[2]]

    def hit(x, y): return y[0] - hstop
    hit.terminal, hit.direction = True, -1

    def big(x, y): return y[0] - 20.0
    big.terminal = True
    sol = solve_ivp(lambda x, y: [y[1], y[2], ws_hppp(max(y[0], 1e-9), B, al)], (x0, 400.0), y0,
                    events=[hit, big], rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    if sol.status != 1 or len(sol.t_events[0]) == 0:
        return None
    return sol, sol.t_events[0][0], sol.y_events[0][0]


def ws_contact_line(B, al, tanc=1.0, x0=-12.0):
    """The front of their eq (8) with the contact slope -tanc: the largest h."""
    def slope(la):
        r = ws_shoot(math.exp(la), B, al, x0)
        return None if r is None else -r[2][1] - tanc
    las = list(np.linspace(-14, -14 + 2 * math.pi / math.sqrt(3) + 0.5, 60))
    vals = [slope(l) for l in las]
    #  refine next to where the profiles stop reaching h = 0
    for i in range(len(las) - 1):
        if (vals[i] is None) != (vals[i + 1] is None):
            a_, b_ = las[i], las[i + 1]
            good_right = vals[i + 1] is not None
            for _ in range(30):
                m = 0.5 * (a_ + b_)
                if (slope(m) is not None) == good_right:
                    b_ = m
                else:
                    a_ = m
            edge, far = (b_, las[i + 1]) if good_right else (a_, las[i])
            for l in np.linspace(edge, far, 25)[1:-1]:
                las.append(l)
                vals.append(slope(l))
    order = np.argsort(las)
    las = [las[k] for k in order]
    vals = [vals[k] for k in order]
    for i in range(len(las) - 1):
        if vals[i] is not None and vals[i + 1] is not None and vals[i] * vals[i + 1] < 0:
            la = brentq(slope, las[i], las[i + 1], xtol=1e-13)
            sol, xe, _ = ws_shoot(math.exp(la), B, al, x0)
            return float(sol.sol(np.linspace(x0, xe, 4000))[0].max())
    raise RuntimeError("no shooting parameter found")


def ws_travelling_wave(B, al, ratio, tanc_hat=1.0):
    """The travelling wave of Yuzen's model: the precursor h* = ratio and
    the disjoining pressure Pi = sigma theta^2/h* [(h*/h)^3 - (h*/h)^2],
    linear curvature; in the hats F(G, h) = U h + K with G = 1 + h''' +
    P'(h) h', P = tanc_hat^2/h* [(h*/h)^3 - (h*/h)^2]. Shot from the
    decaying modes at h = 1 to the precursor. Returns (x, h, hmax, U)."""
    c = 3.0 / (al + 2)
    hs = ratio
    Pfac = tanc_hat ** 2 / hs
    dP = lambda h: Pfac * (-3 * hs ** 3 / h ** 4 + 2 * hs ** 2 / h ** 3)
    F = lambda G, h: G * h ** 3 * (1 + c * abs(G * B * h) ** (al - 1))
    FG = lambda G, h: h ** 3 * (1 + c * al * abs(G * B * h) ** (al - 1))
    Fh = lambda G, h: G * h ** 2 * (3 + c * (al + 2) * abs(G * B * h) ** (al - 1))
    U = (F(1.0, 1.0) - F(1.0, hs)) / (1 - hs)
    K = F(1.0, 1.0) - U

    def Gof(h):
        f = lambda G: F(G, h) - (U * h + K)
        lo, hi = -1.0, 1.0
        while f(lo) > 0:
            lo *= 2
        while f(hi) < 0:
            hi *= 2
        return brentq(f, lo, hi, xtol=1e-14, rtol=1e-14)

    def rhs(x, y):
        h = max(y[0], 1e-6 * hs)
        return [y[1], y[2], Gof(h) - 1 - dP(h) * y[1]]
    lam = np.roots([1.0, 0.0, dP(1.0), (Fh(1, 1) - U) / FG(1, 1)])
    z = [l for l in lam if l.real > 0 and abs(l.imag) > 0][0]

    def shoot(la, x0=-12.0):
        a = math.exp(la)
        y0 = [1 + (a * np.exp(z * x0)).real, (a * z * np.exp(z * x0)).real, (a * z * z * np.exp(z * x0)).real]

        def under(x, y): return y[0] - 0.5 * hs
        under.terminal, under.direction = True, -1

        def up(x, y): return y[1] if y[0] < 3 * hs else -1.0
        up.terminal, up.direction = True, 1
        sol = solve_ivp(rhs, (x0, 60.0), y0, events=[under, up], rtol=1e-10, atol=1e-12 * hs,
                        method="LSODA", dense_output=True)
        if len(sol.t_events[0]):
            return -1, sol
        if len(sol.t_events[1]):
            return 1, sol
        return 0, sol
    las = np.linspace(-16, -16 + 2 * math.pi / abs(z.imag) + 0.3, 160)
    sg = [shoot(l)[0] for l in las]
    best = None
    for i in range(len(las) - 1):
        if sg[i] * sg[i + 1] < 0:
            lo, hi, slo = las[i], las[i + 1], sg[i]
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if shoot(mid)[0] == slo:
                    lo = mid
                else:
                    hi = mid
            _, sol = shoot(lo)
            x = np.linspace(sol.t[0], sol.t[-1], 6000)
            h = sol.sol(x)[0]
            k = np.argmax(h)
            after = np.where((np.arange(len(h)) > k) & (h < hs * 1.01))[0]
            if len(after):
                x, h = x[:after[0] + 200], h[:after[0] + 200]
            if 1.0 < h.max() < 10.0 and (best is None or h.max() < best[2]):
                best = (x, h, float(h.max()))
    if best is None:
        raise RuntimeError("no bracket")
    return best[0], best[1], best[2], U


def front(x, h, level=0.5):
    """The last descending crossing of h = level."""
    for k in range(int(np.argmax(h)), len(h) - 1):
        if h[k] >= level > h[k + 1]:
            return x[k] + (h[k] - level) / (h[k] - h[k + 1]) * (x[k + 1] - x[k])
    return float("nan")


def wall_run(exe, workdir, B, al, ratio, nx, xt, ht, travel=4.0, Lx=21.0, x0=14.0, nout=8):
    """Yuzen from the travelling wave (its h = 0.5 crossing at x^ = x0; the
    inlet 14 capillary lengths upstream, where the wave's oscillation has
    decayed to 3e-4), a FreshInlet at x = 0 and an Outlet at Lx, run for
    travel capillary lengths; [(t, x^, h^)] at nout + 1 times, and U."""
    th = RHO * G * H1 / B
    qf = lambda h: RHO * G * h ** 3 / (3 * ETA0) + (RHO * G) ** al * h ** (al + 2) / ((al + 2) * ETA0 * th ** (al - 1))
    U = (qf(H1) - qf(ratio * H1)) / (H1 - ratio * H1)
    tend = travel * LU / U
    s = A.quiet(A.case("leveling_1d_reg"), periodic=False)
    s = A.wave_film(s, 1.0, 0.0, 1.0)
    s = edit_toml(s, {}, {
        "Grid": {"Xmin": "0.0", "Xmax": repr(Lx * LU), "Nx": str(nx)},
        "Substrate": {"TotalHeight": "0.0"},
        "Initial.SurfaceShape": {"TotalHeight": repr(H1), "PrecursorRatio": repr(ratio)},
        "Physics.LaplacePressure": {"Enable": "true"},
        "Physics.HorizontalGravity": {"Enable": "true", "Acceleration": arr(G, 0.0)},
        "Physics.ConcField": {"Model": '"None"'},
        "Fluid.Density": {"Value": repr(RHO)},
        "Fluid.SurfaceTension": {"BaseValue": repr(SIG), "Coef": "0.0"},
        "Fluid.Viscosity": {"BaseValue": repr(ETA0), "Exponent": "0.0"},
        "Fluid.Rheology": {"Model": '"Ellis"', "HalfStress": repr(th), "Alpha": repr(al)},
        "Boundary.XminBC": {"Type": '"FreshInlet"'}, "Boundary.XmaxBC": {"Type": '"Outlet"'}})
    s += ("\n[Physics.DisjoiningPressure]\nEnable = true\nContactAngle = %r\nExponentN = 3.0\nExponentM = 2.0\n"
          % math.degrees(math.atan(TANC)))
    d = os.path.join(workdir, "wall_B%g_a%g_r%g_n%d" % (B, al, ratio, nx))
    xs = xt - front(xt, ht)
    spl = CubicSpline(xs, ht)

    def film(c, hdr):
        xh = float(c[hdr.index("xx[mm]")]) * 1e-3 / LU - x0
        if xh < xs[0]:
            return float(ht[0]) * H1
        if xh <= xs[-1]:
            return float(spl(xh)) * H1
        #  beyond the end of the wave, into the precursor
        return (ratio + (ht[-1] - ratio) * math.exp(-(xh - xs[-1]) / 0.1)) * H1
    init = restart_file(exe, s, d, film)
    s = edit_toml(s, {}, {"Numerics": {"InitialDt": repr(tend * 1e-7), "EndTime": repr(tend),
                                       "MaxSteps": "100000000", "SteadyStateCriterion": "-1.0"},
                          "Numerics.TimeStepControl": {"Enable": "true", "Criterion": "1e-4"},
                          "Output.FieldData": {"TimeInterval": repr(tend / nout)},
                          "Output.GeneralHistory": {"TimeInterval": repr(tend / 100)},
                          "Output.CalcInfo": {"TimeInterval": repr(tend / 100)},
                          "Output.ProbeList": {"TimeInterval": repr(tend / 100)},
                          "Restart": {"Enable": "true", "FileName": '"%s"' % toml_path(init), "ASCII": "true",
                                      "RestartTime": "0.0"}})
    rc, log = run(exe, d, "a", s, 14400)
    if rc != 0:
        raise RuntimeError(log[-800:])
    res = []
    for k, p in enumerate(sorted(glob.glob(os.path.join(d, "a", "field*.dat")))[:nout + 1]):
        f = read_field(p)[0]
        res.append((k * tend / nout, np.array(f["xx"]) * 1e-3 / LU, np.array(f["HH"]) * 1e-6 / H1))
    return res, U


def check_weidner(workdir, exe, nx=5250):
    B, al, ratio = 0.01, 2.0, 0.02
    print("Weidner & Schwartz, eq (8), tan theta_c^ = 1, alpha = 2: ridge height (theirs about 2.26, 2.03, 1.60)")
    print("  B = 0.001, 0.01, 10: %s" % ", ".join("%.3f" % ws_contact_line(b, al) for b in (0.001, 0.01, 10.0)))
    xt, ht, hm, _ = ws_travelling_wave(B, al, ratio)
    print("Yuzen's model, B = %g, h*/h1 = %g: travelling wave, ridge height %.5f" % (B, ratio, hm))
    res, U = wall_run(exe, workdir, B, al, ratio, nx, np.asarray(xt), np.asarray(ht))
    xr05 = front(xt, ht)
    (t1, x1, h1), (t2, x2, h2) = res[-2], res[-1]
    f1, f2 = front(x1, h1), front(x2, h2)
    xs = x2 - f2
    sel = (xs > xt[0] - xr05 + 0.5) & (xs < 0.0)
    shape = np.max(np.abs(h2[sel] - np.interp(xs[sel], np.asarray(xt) - xr05, ht)))
    steady = np.max(np.abs(h2[sel] - np.interp(xs[sel], x1 - f1, h1)))
    print("  Yuzen from it over 4 capillary lengths, %d cells: ridge height %.5f, speed %.5f U,"
          " shape %.1e, last two outputs %.1e" % (nx, h2.max(), (f2 - f1) * LU / (t2 - t1) / U, shape, steady))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--only", action="append", choices=["jenekhe", "acrivos", "weidner"])
    ap.add_argument("--nx", type=int, default=96, help="cells along each side of the spin-off runs")
    args = ap.parse_args()
    exe = os.path.abspath(args.exe)
    os.makedirs(args.workdir, exist_ok=True)
    for name in args.only or ["jenekhe", "acrivos", "weidner"]:
        if name == "jenekhe":
            check_jenekhe(args.workdir, exe, args.nx)
        elif name == "acrivos":
            check_acrivos(args.workdir, exe, args.nx)
        else:
            check_weidner(args.workdir, exe)
    return 0


if __name__ == "__main__":
    sys.exit(main())
