#!/usr/bin/env python3
"""Generate yuzen/src/model/ManufacturedSourceTerms.inc with SymPy.

    python3 tools/mms_generate.py            # rewrite the file
    python3 tools/mms_generate.py --check    # fail if it is out of date

The method of manufactured solutions needs h_t + div Q and the corresponding
residual of the concentration equation for a film, a concentration and a
substrate given in closed form. With every term of the well-mixed model in
play -- capillary pressure over a substrate, both gravities, the centrifugal
term, the disjoining pressure, the Marangoni flux and properties that depend
on the concentration -- the fourth derivatives are too long to write out by
hand without a mistake, and a mistake in the source would look exactly like
a mistake in the solver. So they are derived here, symbolically, from the
equations as the manual states them (theory.md, section 1), and written out
as C++. SymPy is needed only to regenerate the file; the build and the tests
use the generated file as it stands.

Everything is dimensional (SI). The equations:

    h_t + div Q = S_h - E
    Q = h^3/(3 mu) [ cap sigma grad lap(h + s) - rho g grad(h + s)
                     + P grad Pi(h) + rho g_par + rho Om^2 (r - axis)
                     - rho dOm e_z x (r - axis) ]
        + ms h^2/(2 mu) sigma_c grad c

(and with a Navier slip length lam, MmsHeightResidualSlip and
MmsConcResidualSlip: h^3/3 + lam h^2 for h^3/3 and h^2/2 + lam h for h^2/2;
with the arm frozen at (r0x, r0y), MmsHeightResidualArm[Slip] and
MmsConcResidualArm[Slip]: r - axis -> (r0x, r0y) and the spin-off sink
2 rho Om^2 h^3/(3 mu) added to h_t + div Q; with the Coriolis factors,
MmsHeightResidual[Arm]Cor and MmsConcResidual[Arm]Cor, see build_cor();
with a generalized Newtonian viscosity, MmsHeightResidual[Arm]Rheo and
MmsConcResidual[Arm]Rheo, see build_rheo(); with the full curvature of
the free surface, div(grad f / sqrt(1 + |grad f|^2)) for lap f, the same
names with Full appended, see curvature())
    c_t + conv (Q/h) . grad c - diff (1/h) div(D h grad c) = S_c + E c / h

    sigma = sig0 + ms sigma_c (c - c0s),   mu = mu0 exp(mue (c - c0m)),
    D = D0 exp(De (c - c0D)),              Pi = (hs/h)^pn - (hs/h)^pm

and, for ConcZ, whose concentration c(x, y, zeta, t) lives through the
film (zeta = (z - s)/h), see build_cz(). There the manufactured c also varies
through the thickness, the viscosity mu(c(zeta)) with it, and neither the
flux nor the velocity profile has a closed form: what is generated is the
integrand of each depth integral, closed-form in (x, y, s, t), and
ManufacturedSource.cpp integrates them by Gauss-Legendre quadrature.

The generated functions return h_t + div Q and the left-hand side of the
concentration equation without its evaporation term; the evaporation is
added in ManufacturedSource.cpp, where it needs no derivatives. In 1-D the
same expressions are used with every y wave number set to 0 and y = 0: the
y-derivative of the centrifugal flux then leaves rho Om^2 h^3/(3 mu), which
is the sideways outflow the 1-D model accounts for.

Copyright 2017-2026 Suguru Shiratori, Tokyo City University
SPDX-License-Identifier: Apache-2.0
"""
import argparse
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "yuzen", "src", "model", "ManufacturedSourceTerms.inc")

PARAMS = ("M A w kx ky CM CA cw ckx cky cph CB bw bkx bky SB SA skx sky "
          "rho sig0 sigc c0s mu0 mue c0m D0 De c0D g gx gy Om2 ax ay "
          "P hs pn pm cap ms conv diff lam r0x r0y dOm").split()


def curvature(f, x, y, full):
    """The curvature of the surface z = f(x, y): lap f, or with full the
    curvature of the surface itself, div(grad f / sqrt(1 + |grad f|^2))
    (Physics.LaplacePressure.Curvature = "full"; dimensional, so no eps)."""
    if not full:
        return sp.diff(f, x, 2) + sp.diff(f, y, 2)
    fx, fy = sp.diff(f, x), sp.diff(f, y)
    w = 1 / sp.sqrt(1 + fx ** 2 + fy ** 2)
    return sp.diff(fx * w, x) + sp.diff(fy * w, y)


def build(slip=False, frozen=False, full=False):
    """The well-mixed model; slip: with the Navier slip length lam [m] at
    the substrate (mobility h^3/3 + lam h^2, shear mobility h^2/2 + lam h).
    The no-slip expressions are generated without lam, so that they stay
    what they were.

    frozen: the centrifugal arm frozen at (r0x, r0y) (Physics.Centrifugal.Arm,
    the local model of a patch at radius r0): the body force is
    rho Om^2 (r0x, r0y) and the spin-off sink 2 rho Om^2 m, m the mobility
    (h^3/(3 mu), or with slip), is added to h_t + div Q, in 1-D and 2-D
    alike. The sink takes the liquid at the cell's concentration, so the
    concentration residual has no term of it (only u = Q/h changes)."""
    x, y, t = sp.symbols("x y t", real=True)
    p = {n: sp.Symbol("p." + n, real=True) for n in PARAMS}
    h = p["M"] + p["A"] * sp.cos(p["kx"] * x - p["w"] * t) * sp.cos(p["ky"] * y)
    c = p["CM"] + p["CA"] * sp.cos(p["ckx"] * x - p["cw"] * t + p["cph"]) * sp.cos(p["cky"] * y)
    s = p["SB"] + p["SA"] * sp.cos(p["skx"] * x) * sp.cos(p["sky"] * y)

    sig = p["sig0"] + p["ms"] * p["sigc"] * (c - p["c0s"])
    mu = p["mu0"] * sp.exp(p["mue"] * (c - p["c0m"]))
    D = p["D0"] * sp.exp(p["De"] * (c - p["c0D"]))
    Pi = (p["hs"] / h) ** p["pn"] - (p["hs"] / h) ** p["pm"]

    f = h + s
    lap = curvature(f, x, y, full)
    mob = (h ** 3 / 3 + p["lam"] * h ** 2) / mu if slip else h ** 3 / (3 * mu)
    armx = p["r0x"] if frozen else (x - p["ax"])
    army = p["r0y"] if frozen else (y - p["ay"])
    #  The Euler force of a changing rate, -dOm e_z x r = dOm (r_y, -r_x)
    bx = (p["cap"] * sig * sp.diff(lap, x) - p["rho"] * p["g"] * sp.diff(f, x)
          + p["P"] * sp.diff(Pi, x) + p["rho"] * p["gx"] + p["rho"] * p["Om2"] * armx
          + p["rho"] * p["dOm"] * army)
    by = (p["cap"] * sig * sp.diff(lap, y) - p["rho"] * p["g"] * sp.diff(f, y)
          + p["P"] * sp.diff(Pi, y) + p["rho"] * p["gy"] + p["rho"] * p["Om2"] * army
          - p["rho"] * p["dOm"] * armx)
    mar = (p["ms"] * (h ** 2 / 2 + p["lam"] * h) / mu * p["sigc"] if slip
           else p["ms"] * h ** 2 / (2 * mu) * p["sigc"])
    Qx = mob * bx + mar * sp.diff(c, x)
    Qy = mob * by + mar * sp.diff(c, y)

    Sh = sp.diff(h, t) + sp.diff(Qx, x) + sp.diff(Qy, y)
    if frozen:
        Sh = Sh + 2 * p["rho"] * p["Om2"] * mob
    #  In 1-D the flux in y is not part of the velocity (it is the sideways
    #  outflow); with ky = cky = 0, grad c has no y component, so u_y . c_y
    #  vanishes by itself.
    ux, uy = Qx / h, Qy / h
    Sc = (sp.diff(c, t)
          + p["conv"] * (ux * sp.diff(c, x) + uy * sp.diff(c, y))
          - p["diff"] / h * (sp.diff(D * h * sp.diff(c, x), x) + sp.diff(D * h * sp.diff(c, y), y)))

    return x, y, t, Sh, Sc



def build_cor(frozen=False, explicit=None, full=False):
    """The well-mixed model with the Coriolis factors (Physics.Centrifugal.
    Coriolis; CoriolisProfile.h, Mobility.h). The flux is

        Q = [mr b + mi e_z x b]/mu + ms [sr sigc grad c + si e_z x sigc grad c]/mu

    with b the bracket of build() and the mobilities of the film height
    mr = h^3 Re phi/3, mi = sign(w) h^3 Im phi/3, sr = h^2 Re psi/2,
    si = sign(w) h^2 Im psi/2 (x = h/delta). They have no closed form SymPy
    could differentiate usefully, so they enter as functions of h, and the
    generated code takes their values and first derivatives by h at the
    point (MmsCor m: m.mr, m.dmr, ...), which ManufacturedSource.cpp forms
    from CoriolisProfile.h. Only the first derivatives appear: the flux
    carries no derivative of the mobilities, and its divergence one.

    frozen: the arm frozen at (r0x, r0y), with the sink 2 rho (Om2 mr +
    dOm mi)/mu (the centrifugal force and the Euler force turned outwards;
    CoriolisBodyKernel.h). The viscosity is mu0 here (the Coriolis factors
    need Fluid.Viscosity.Exponent = 0)."""
    x, y, t = sp.symbols("x y t", real=True)
    p = {n: sp.Symbol("p." + n, real=True) for n in PARAMS}
    h = p["M"] + p["A"] * sp.cos(p["kx"] * x - p["w"] * t) * sp.cos(p["ky"] * y)
    c = p["CM"] + p["CA"] * sp.cos(p["ckx"] * x - p["cw"] * t + p["cph"]) * sp.cos(p["cky"] * y)
    s = p["SB"] + p["SA"] * sp.cos(p["skx"] * x) * sp.cos(p["sky"] * y)

    sig = p["sig0"] + p["ms"] * p["sigc"] * (c - p["c0s"])
    mu = p["mu0"]
    D = p["D0"] * sp.exp(p["De"] * (c - p["c0D"]))
    Pi = (p["hs"] / h) ** p["pn"] - (p["hs"] / h) ** p["pm"]
    F = {n: sp.Function(n) for n in ("Mr", "Mi", "Sr", "Si")}

    f = h + s
    lap = curvature(f, x, y, full)
    armx = p["r0x"] if frozen else (x - p["ax"])
    army = p["r0y"] if frozen else (y - p["ay"])
    bx = (p["cap"] * sig * sp.diff(lap, x) - p["rho"] * p["g"] * sp.diff(f, x)
          + p["P"] * sp.diff(Pi, x) + p["rho"] * p["gx"] + p["rho"] * p["Om2"] * armx
          + p["rho"] * p["dOm"] * army)
    by = (p["cap"] * sig * sp.diff(lap, y) - p["rho"] * p["g"] * sp.diff(f, y)
          + p["P"] * sp.diff(Pi, y) + p["rho"] * p["gy"] + p["rho"] * p["Om2"] * army
          - p["rho"] * p["dOm"] * armx)
    #  explicit: closed-form mobilities {name: f(h)} in place of the
    #  functions (a way to check at_point against a direct derivation)
    if explicit:
        mr, mi, sr, si = (explicit[n](h) for n in ("Mr", "Mi", "Sr", "Si"))
    else:
        mr, mi, sr, si = (F[n](h) for n in ("Mr", "Mi", "Sr", "Si"))
    gx, gy = p["sigc"] * sp.diff(c, x), p["sigc"] * sp.diff(c, y)
    #  e_z x (vx, vy) = (-vy, vx)
    Qx = (mr * bx - mi * by + p["ms"] * (sr * gx - si * gy)) / mu
    Qy = (mr * by + mi * bx + p["ms"] * (sr * gy + si * gx)) / mu

    Sh = sp.diff(h, t) + sp.diff(Qx, x) + sp.diff(Qy, y)
    if frozen:
        Sh = Sh + 2 * p["rho"] * (p["Om2"] * mr + p["dOm"] * mi) / mu
    ux, uy = Qx / h, Qy / h
    Sc = (sp.diff(c, t)
          + p["conv"] * (ux * sp.diff(c, x) + uy * sp.diff(c, y))
          - p["diff"] / h * (sp.diff(D * h * sp.diff(c, x), x) + sp.diff(D * h * sp.diff(c, y), y)))

    #  The mobilities and their derivatives at the point, as symbols
    m = {n: sp.Symbol("m." + n, real=True) for n in ("mr", "dmr", "mi", "dmi", "sr", "dsr", "si", "dsi")}
    def at_point(e):
        e = sp.expand_func(e).doit()
        for fn, v, dv in (("Mr", "mr", "dmr"), ("Mi", "mi", "dmi"), ("Sr", "sr", "dsr"), ("Si", "si", "dsi")):
            e = e.replace(lambda q: isinstance(q, sp.Subs) and q.expr.func == sp.Derivative
                          and q.expr.expr.func == F[fn], lambda q: m[dv])
            e = e.subs(F[fn](h), m[v])
        assert not e.atoms(sp.Subs) and not e.atoms(sp.Derivative), e.atoms(sp.Derivative)
        assert not any(e.has(F[n]) for n in F)
        return e
    if explicit:
        return x, y, t, Sh, Sc
    return x, y, t, at_point(Sh), at_point(Sc)


def build_rheo(frozen=False, full=False):
    """The well-mixed model with a generalized Newtonian viscosity
    ([Fluid.Rheology]; Rheology.h). With the stress across the film
    tau = T + G zeta, G the bracket b of build() and T = ms sigc grad c, the
    flux is exactly

        Q = h^3 fG/(3 mu) G + h^2 fT/(2 mu) T,

    fG and fT the factors of Rheology.h, functions of h, G and T. They enter
    as symbols with their first partial derivatives (m.fG, m.fG_h, m.fG_Gx,
    m.fG_Gy, m.fG_Tx, m.fG_Ty and the same for fT), which
    ManufacturedSource.cpp forms from the solver's Rheology.h at the point,
    with G and T from MmsRheoG and MmsRheoT generated here; the divergence
    takes them by the chain rule. The viscosity is mu(c) as in build() (the
    Carreau factors are taken at mu0(c) = mu0: the cases keep the viscosity
    uniform).

    frozen: the arm frozen at (r0x, r0y), the body force rho Om2 r0 + Euler,
    and the sink q_r/r0 + (dq_r/dG) . dG/dr, dG/dr = rho (Om2 e_r - dOm e_theta),
    q_r = e_r . Q (RheologyKernel.h)."""
    x, y, t = sp.symbols("x y t", real=True)
    p = {n: sp.Symbol("p." + n, real=True) for n in PARAMS}
    h = p["M"] + p["A"] * sp.cos(p["kx"] * x - p["w"] * t) * sp.cos(p["ky"] * y)
    c = p["CM"] + p["CA"] * sp.cos(p["ckx"] * x - p["cw"] * t + p["cph"]) * sp.cos(p["cky"] * y)
    s = p["SB"] + p["SA"] * sp.cos(p["skx"] * x) * sp.cos(p["sky"] * y)
    sig = p["sig0"] + p["ms"] * p["sigc"] * (c - p["c0s"])
    mu = p["mu0"] * sp.exp(p["mue"] * (c - p["c0m"]))
    D = p["D0"] * sp.exp(p["De"] * (c - p["c0D"]))
    Pi = (p["hs"] / h) ** p["pn"] - (p["hs"] / h) ** p["pm"]
    f = h + s
    lap = curvature(f, x, y, full)
    armx = p["r0x"] if frozen else (x - p["ax"])
    army = p["r0y"] if frozen else (y - p["ay"])
    Gx = (p["cap"] * sig * sp.diff(lap, x) - p["rho"] * p["g"] * sp.diff(f, x)
          + p["P"] * sp.diff(Pi, x) + p["rho"] * p["gx"] + p["rho"] * p["Om2"] * armx
          + p["rho"] * p["dOm"] * army)
    Gy = (p["cap"] * sig * sp.diff(lap, y) - p["rho"] * p["g"] * sp.diff(f, y)
          + p["P"] * sp.diff(Pi, y) + p["rho"] * p["gy"] + p["rho"] * p["Om2"] * army
          - p["rho"] * p["dOm"] * armx)
    Tx = p["ms"] * p["sigc"] * sp.diff(c, x)
    Ty = p["ms"] * p["sigc"] * sp.diff(c, y)
    m = {n: sp.Symbol("m." + n, real=True) for n in
         ("fG", "fG_h", "fG_Gx", "fG_Gy", "fG_Tx", "fG_Ty", "fT", "fT_h", "fT_Gx", "fT_Gy", "fT_Tx", "fT_Ty")}
    def dF(F, v):
        return (m[F + "_h"] * sp.diff(h, v) + m[F + "_Gx"] * sp.diff(Gx, v) + m[F + "_Gy"] * sp.diff(Gy, v)
                + m[F + "_Tx"] * sp.diff(Tx, v) + m[F + "_Ty"] * sp.diff(Ty, v))
    A2 = h ** 3 / (3 * mu)
    A1 = h ** 2 / (2 * mu)
    div = 0
    for v, Gv, Tv in ((x, Gx, Tx), (y, Gy, Ty)):
        div += (sp.diff(A2, v) * m["fG"] * Gv + A2 * dF("fG", v) * Gv + A2 * m["fG"] * sp.diff(Gv, v)
                + sp.diff(A1, v) * m["fT"] * Tv + A1 * dF("fT", v) * Tv + A1 * m["fT"] * sp.diff(Tv, v))
    Sh = sp.diff(h, t) + div
    if frozen:
        r0 = sp.sqrt(p["r0x"] ** 2 + p["r0y"] ** 2)
        erx, ery = p["r0x"] / r0, p["r0y"] / r0
        dGx = p["rho"] * (p["Om2"] * erx + p["dOm"] * ery)      # Om2 e_r - dOm e_theta, e_theta = (-ery, erx)
        dGy = p["rho"] * (p["Om2"] * ery - p["dOm"] * erx)
        Gr, Tr = erx * Gx + ery * Gy, erx * Tx + ery * Ty
        K2, K1 = A2 * m["fG"], A1 * m["fT"]
        dK2 = {"x": A2 * m["fG_Gx"], "y": A2 * m["fG_Gy"]}
        dK1 = {"x": A1 * m["fT_Gx"], "y": A1 * m["fT_Gy"]}
        tangent = ((K2 * erx + Gr * dK2["x"] + Tr * dK1["x"]) * dGx
                   + (K2 * ery + Gr * dK2["y"] + Tr * dK1["y"]) * dGy)
        Sh = Sh + K2 * p["rho"] * p["Om2"] + tangent
    ux = (A2 * m["fG"] * Gx + A1 * m["fT"] * Tx) / h
    uy = (A2 * m["fG"] * Gy + A1 * m["fT"] * Ty) / h
    Sc = (sp.diff(c, t)
          + p["conv"] * (ux * sp.diff(c, x) + uy * sp.diff(c, y))
          - p["diff"] / h * (sp.diff(D * h * sp.diff(c, x), x) + sp.diff(D * h * sp.diff(c, y), y)))
    return x, y, t, Sh, Sc, (Gx, Gy, Tx, Ty)


def build_cz(frozen=False):
    """ConcZ. The concentration lives on (x, y, zeta), zeta = (z - s)/h in
    [0, 1], and the manufactured one varies through the thickness:

        c = CM + CA cos(ckx x - cw t + cph) cos(cky y)
               + CB cos(bkx x - bw t) cos(bky y) cos(pi zeta),

    with dc/dzeta = 0 at the substrate and at the surface -- the conditions
    ConcZ imposes there without evaporation. The surface value c_s = c(zeta
    = 1) sets the surface tension and drives the Marangoni stress; the
    viscosity is mu(c) at each height. The lubrication velocity is then

        u(zeta) = int_0^zeta K(s) ds,  K(s) = [h^2 (1 - s) b + h tau] / mu(c(s)),
        b = cap sigma(c_s) grad lap(h + s) - rho g grad(h + s) + rho g_par
            + rho Om^2 (r - axis),       tau = ms sigma_c grad c_s,

    and the film-height equation carries its depth integral,

        Q = h int_0^1 u dzeta = int_0^1 (1 - s) h K(s) ds,
        h_t + div Q = h_t + int_0^1 (1 - s) Dv(s) ds,  Dv = div(h K)

    (the divergence at fixed s). The concentration equation, as
    CZ_ConcEquation_2D writes it on the moving zeta grid, is

        c_t + u c_x + v c_y + Omega c_zeta - L c = S_c(zeta),

    all derivatives at fixed zeta, with the zeta velocity of the mapping

        Omega = -[div(h int_0^zeta u) + zeta h_t] / h
              = -[int_0^zeta (zeta - s) Dv(s) ds + zeta h_t] / h,

    and the diffusion at fixed z mapped onto zeta,

        L c = (d_x - A d_zeta)[D (c_x - A c_zeta)] + (the same in y)
              + d_zeta(D c_zeta) / h^2,     A = (zeta h_x + s_x) / h.

    Returned: the integrands Kx, Ky and Dv at s, h_t, and the closed-form
    part of the concentration residual, c_t - L c - zeta h_t c_zeta / h,
    with c_x, c_y and c_zeta for the rest.

    frozen: the arm frozen at (r0x, r0y) (Physics.Centrifugal.Arm): the
    body force rho Om^2 r0 (and the Euler force) uniform, and the spin-off
    of the column, 2 rho Om^2 h^3 (1 - s) m added to Dv as the divergence it
    is (in the film height and in Omega, as ConcZ counts it in its column
    and in its vertical velocity). Only Kx, Ky and Dv change."""
    x, y, t = sp.symbols("x y t", real=True)
    zeta, sv = sp.symbols("zeta s", real=True)
    p = {n: sp.Symbol("p." + n, real=True) for n in PARAMS}
    h = p["M"] + p["A"] * sp.cos(p["kx"] * x - p["w"] * t) * sp.cos(p["ky"] * y)
    sub = p["SB"] + p["SA"] * sp.cos(p["skx"] * x) * sp.cos(p["sky"] * y)

    def conc(z):
        return (p["CM"] + p["CA"] * sp.cos(p["ckx"] * x - p["cw"] * t + p["cph"]) * sp.cos(p["cky"] * y)
                + p["CB"] * sp.cos(p["bkx"] * x - p["bw"] * t) * sp.cos(p["bky"] * y) * sp.cos(sp.pi * z))
    c, cs = conc(zeta), conc(1)
    sig = p["sig0"] + p["ms"] * p["sigc"] * (cs - p["c0s"])
    m = sp.exp(-p["mue"] * (conc(sv) - p["c0m"])) / p["mu0"]
    D = p["D0"] * sp.exp(p["De"] * (c - p["c0D"]))

    f = h + sub
    lap = sp.diff(f, x, 2) + sp.diff(f, y, 2)
    armx = p["r0x"] if frozen else (x - p["ax"])
    army = p["r0y"] if frozen else (y - p["ay"])
    bx = (p["cap"] * sig * sp.diff(lap, x) - p["rho"] * p["g"] * sp.diff(f, x)
          + p["rho"] * p["gx"] + p["rho"] * p["Om2"] * armx + p["rho"] * p["dOm"] * army)
    by = (p["cap"] * sig * sp.diff(lap, y) - p["rho"] * p["g"] * sp.diff(f, y)
          + p["rho"] * p["gy"] + p["rho"] * p["Om2"] * army - p["rho"] * p["dOm"] * armx)
    Kx = (h ** 2 * (1 - sv) * bx + h * p["ms"] * p["sigc"] * sp.diff(cs, x)) * m
    Ky = (h ** 2 * (1 - sv) * by + h * p["ms"] * p["sigc"] * sp.diff(cs, y)) * m
    #  In 1-D (ky = cky = bky = 0, y = 0) d/dy of h Ky leaves the sideways
    #  centrifugal outflow rho Om^2 h^3 (1 - s) m, which ConcZ counts in the
    #  film height and in its vertical velocity.
    Dv = sp.diff(h * Kx, x) + sp.diff(h * Ky, y)
    if frozen:
        Dv = Dv + 2 * p["rho"] * p["Om2"] * h ** 3 * (1 - sv) * m
    Ht = sp.diff(h, t)

    A_x = (zeta * sp.diff(h, x) + sp.diff(sub, x)) / h
    A_y = (zeta * sp.diff(h, y) + sp.diff(sub, y)) / h
    cz = sp.diff(c, zeta)
    Fx = D * (sp.diff(c, x) - A_x * cz)
    Fy = D * (sp.diff(c, y) - A_y * cz)
    Lc = (sp.diff(Fx, x) - A_x * sp.diff(Fx, zeta) + sp.diff(Fy, y) - A_y * sp.diff(Fy, zeta)
          + sp.diff(D * cz, zeta) / h ** 2)
    Loc = sp.diff(c, t) - Lc - zeta * Ht / h * cz
    return {"Kx": Kx, "Ky": Ky, "Dv": Dv, "Ht": Ht, "Loc": Loc,
            "cx": sp.diff(c, x), "cy": sp.diff(c, y), "cz": cz}

def ccode(name, expr, args="double x, double y, double t"):
    reps, (red,) = sp.cse(expr, symbols=sp.numbered_symbols("q"), optimizations="basic")
    lines = ["inline double %s(const MmsParams &p, %s)" % (name, args), "{"]
    for sym, e in reps:
        lines.append("\tconst double %s = %s;" % (sym, sp.ccode(e)))
    lines.append("\treturn %s;" % sp.ccode(red))
    lines.append("}")
    return "\n".join(lines)


def text():
    x, y, t, Sh, Sc = build()
    _, _, _, ShS, ScS = build(slip=True)
    _, _, _, ShF, ScF = build(frozen=True)
    _, _, _, ShFS, ScFS = build(slip=True, frozen=True)
    z = build_cz()
    za = build_cz(frozen=True)
    _, _, _, ShC, ScC = build_cor()
    _, _, _, ShCF, ScCF = build_cor(frozen=True)
    _, _, _, ShR, ScR, GT = build_rheo()
    _, _, _, ShRF, ScRF, GTF = build_rheo(frozen=True)
    # The head of the generated file, license header included. The SPDX tag
    # below is text written to that file, not a tag of this one, so `reuse
    # lint` is told to skip it: REUSE-IgnoreStart
    head = ("//  Generated by tools/mms_generate.py -- do not edit by hand.\n"
            "//  h_t + div Q and the concentration residual without evaporation of\n"
            "//  the well-mixed model; for ConcZ the integrands of the depth\n"
            "//  integrals and the closed-form part of the concentration residual\n"
            "//  (see that script and ManufacturedSource.h).\n"
            "//\n"
            "//  Copyright 2017-2026 Suguru Shiratori, Tokyo City University\n"
            "//  SPDX-License-Identifier: Apache-2.0\n")
    # REUSE-IgnoreEnd
    fs = "double x, double y, double s, double t"
    zs = "double x, double y, double zeta, double t"
    cs = "double x, double y, double t, const MmsCor &m"
    rs = "double x, double y, double t, const MmsRheo &m"
    parts = [ccode("MmsHeightResidual", Sh), ccode("MmsConcResidual", Sc),
             ccode("MmsCZKx", z["Kx"], fs), ccode("MmsCZKy", z["Ky"], fs), ccode("MmsCZDv", z["Dv"], fs),
             ccode("MmsCZHt", z["Ht"]), ccode("MmsCZLocal", z["Loc"], zs),
             ccode("MmsCZcx", z["cx"], zs), ccode("MmsCZcy", z["cy"], zs), ccode("MmsCZcz", z["cz"], zs),
             ccode("MmsHeightResidualSlip", ShS), ccode("MmsConcResidualSlip", ScS),
             ccode("MmsHeightResidualArm", ShF), ccode("MmsConcResidualArm", ScF),
             ccode("MmsHeightResidualArmSlip", ShFS), ccode("MmsConcResidualArmSlip", ScFS),
             ccode("MmsHeightResidualCor", ShC, cs), ccode("MmsConcResidualCor", ScC, cs),
             ccode("MmsHeightResidualArmCor", ShCF, cs), ccode("MmsConcResidualArmCor", ScCF, cs),
             ccode("MmsRheoGx", GT[0]), ccode("MmsRheoGy", GT[1]), ccode("MmsRheoTx", GT[2]), ccode("MmsRheoTy", GT[3]),
             ccode("MmsRheoGxArm", GTF[0]), ccode("MmsRheoGyArm", GTF[1]),
             ccode("MmsHeightResidualRheo", ShR, rs), ccode("MmsConcResidualRheo", ScR, rs),
             ccode("MmsHeightResidualArmRheo", ShRF, rs), ccode("MmsConcResidualArmRheo", ScRF, rs),
             ccode("MmsCZKxArm", za["Kx"], fs), ccode("MmsCZKyArm", za["Ky"], fs), ccode("MmsCZDvArm", za["Dv"], fs)]
    #  The same with the full curvature (Physics.LaplacePressure.Curvature)
    for slip in (False, True):
        for frozen in (False, True):
            _, _, _, a, b = build(slip=slip, frozen=frozen, full=True)
            tag = ("Arm" if frozen else "") + ("Slip" if slip else "") + "Full"
            parts += [ccode("MmsHeightResidual" + tag, a), ccode("MmsConcResidual" + tag, b)]
    for frozen in (False, True):
        _, _, _, a, b = build_cor(frozen=frozen, full=True)
        tag = ("Arm" if frozen else "") + "CorFull"
        parts += [ccode("MmsHeightResidual" + tag, a, cs), ccode("MmsConcResidual" + tag, b, cs)]
    for frozen in (False, True):
        _, _, _, a, b, g = build_rheo(frozen=frozen, full=True)
        arm = "Arm" if frozen else ""
        parts += [ccode("MmsRheoGx" + arm + "Full", g[0]), ccode("MmsRheoGy" + arm + "Full", g[1]),
                  ccode("MmsHeightResidual" + arm + "RheoFull", a, rs),
                  ccode("MmsConcResidual" + arm + "RheoFull", b, rs)]
    return head + "\n" + "\n\n".join(parts) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    new = text()
    if args.check:
        old = open(OUT, encoding="utf-8").read() if os.path.exists(OUT) else ""
        if old != new:
            print("%s is out of date: run tools/mms_generate.py" % OUT)
            return 1
        print("up to date")
        return 0
    with open(OUT, "w", encoding="utf-8") as f:
        f.write(new)
    print("wrote %s (%d lines)" % (OUT, new.count("\n")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
