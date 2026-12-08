#!/usr/bin/env python3
"""Compare the solver with problems whose answer is known in closed form.

    python3 tools/analytic.py --exe build/bin/yuzen --workdir /tmp/an
    python3 tools/analytic.py --exe build/bin/yuzen --workdir /tmp/an --only leveling_1d

Each check sets up a problem that the lubrication equations answer in closed
form -- exactly, or for the linear ones to first order in an amplitude of
1e-3 of the film -- runs the solver on it and compares. Where the error
should fall at a known rate, it is the rate that is checked, from two runs:

    leveling_1d    a small sinusoid on a flat film under capillary pressure
                    decays as exp(-sigma h0^3 k^4 t / 3mu); the error in the
                    rate must fall at second order in dx
    leveling_2d    the same in plan view, cos(kx x) cos(ky y)
    leveling_dt    the same rate, second order in dt (Crank-Nicolson)
    leveling_cz    ConcZ gives the rate well-mixed gives
    spin_arm_cz_*  the frozen arm with ConcZ (a patch at 1 mm): the same
                    thinning, with drying, under the schedule; arm_cz_vs_wm_*
                    ConcZ against well-mixed (Central2) over a pattern, the
                    difference at second order in dx; spin_arm_balance_cz
    curv_drop_1d   the full curvature (Physics.LaplacePressure.Curvature =
                    "full"): a ridge at 60 deg comes to rest as the exact
                    equilibrium of its area with the disjoining pressure
                    (a circular cap above the precursor): apex, half-width
                    and steepest slope; _linear how far the drop of the
                    linear curvature would be
    energy_full    Output.Energy with the full curvature on a steep film
    potential_full_1d  potential_1d with the full curvature
    eq_slip        the equilibrium droplet of validation.md section 5.3 with
                    Navier slip of 1 um (5 times the precursor film): it
                    stays where it is (slip changes the dynamics only)
    energy_*       Output.Energy (Energy.dat) on nonlinear runs: a 30 %
                    sinusoid leveling (periodic; with slip; between Symmetry
                    walls with vertical gravity; in 2-D) and a film
                    dewetting onto its precursor: the balance of the run,
                    F(T) - F(0) + int D dt (the steps' (F^{n+1} - F^n)/dt +
                    (D^n + D^{n+1})/2 summed), relative to int D dt, at
                    second order in dt, and F never rising from step to step
    leveling_slip_1d  leveling_1d with Navier slip (Physics.Slip, lam = H0/2):
                    the rate sigma (H0^3/3 + lam H0^2) k^4 / mu; second order
                    in dx, and _dt in dt; _err the error at 32 cells
    gravity_1d      with vertical gravity the rate gains rho g h0^3 k^2 / 3mu
    potential_1d    the PHI column of WritePotential on a sinusoid under
                    capillary and disjoining pressure and vertical gravity,
                    against sigma lap h + Pi(h) - rho g h (lap the second
                    difference), in Pa
    spinodal_1d_unstable  a film thicker than 1.5 h* under capillary and
                    disjoining pressure: a long sinusoid grows at
                    omega = -(h0^3/3mu) k^2 (sigma k^2 - Pi'(h0)) > 0 (linear
                    stability); second order in dx, and _dt in dt
    spinodal_1d_stable    the same below 1.5 h*: it decays at that omega < 0
    wave_1d         with in-plane gravity the sinusoid travels at
                    rho g h0^2 / mu; the upwinding (UTOPIA) damps it by an
                    amount that falls at third order in dx
    wave_1d_speed   ... and the speed is right
    wave_2d_speed   the same along Acceleration in 2-D
    wave_*_koren    the same with the default Koren-limited scheme, which
                    clips the extrema of the wave: a larger speed error,
                    falling at about third order
    wave_cz         ConcZ with in-plane gravity: the decay rate, second order
                    in dx (ConcZ does not upwind the term)
    wave_cz_speed   ... the speed is right
    spin_1d         a flat film on a rotating substrate thins as
                    h0 / sqrt(1 + 4 rho w^2 h0^2 t / 3mu) (a strip of it,
                    an Outlet at either end)
    spin_arm_*      a flat periodic film spinning with the arm frozen
                    (Physics.Centrifugal.Arm): the spin-off sink thins it as
                    above (Emslie, Bonner and Peck), second order in dt, in
                    1-D and 2-D; _evap with Raoult drying and mu(c) against
                    the ODE of the uniform film integrated here
    spin_sched_*    the same with the rate following a schedule (up from
                    rest, held, down): 1/h^2 = 1/h0^2 + 4 rho int w^2 dt/3mu,
                    and with drying against the ODE, second order in dt
                    (that steps land on the schedule's times is a unit test,
                    test_timesteps.cpp); _cz: ConcZ in a spinning closed box,
                    order in dt
    spin_cor_*      the frozen arm with the Coriolis factors (Physics.
                    Centrifugal.Coriolis), a uniform water film of 1.6 Ekman
                    depths: the sink carries Re phi of h/delta and, under a
                    schedule (up from rest, reversed through rest), the Euler
                    force turned outwards by Im phi; against the ODE, second
                    order in dt; _ctrl: the reference without the factors
                    must fail
    spin_cor_radial_*  the steady film of a strip from the axis, fed over
                    r < 1 mm, no capillary pressure, with the Coriolis
                    factors: r q = S min(r, R)^2/2 (the strip's sideways
                    outflow is the q/r of the axisymmetric divergence);
                    uniform and exact under the nozzle, first order in dx
                    beyond it (the supply's edge is a kink the upwinding
                    carries downstream); _ctrl without the factors fails;
                    _2d_* the same on the square about the axis, where the
                    film also flows round the axis
    spin_rheo_*     a generalized Newtonian viscosity ([Fluid.Rheology],
                    Ellis and Carreau): the uniform film on the frozen arm
                    against q/r0 + rho w^2 dq/dG with q = int z gdot(G z) dz
                    integrated here (Ellis in closed form), with and without
                    the schedule (whose Euler force across the arm adds to
                    the stress), 1-D and 2-D, second order in dt; _ctrl the
                    Newtonian thinning misses it
    spin_arm_balance  the frozen arm on a patterned periodic substrate,
                    drying, 1-D and 2-D: |VolErr| and |ResinVolErr| at
                    rounding, the spin-off counted as outflowed
    evap_wm         a flat film dries, h' = -E (1 - chi(c)) with c h fixed,
                    against the ODE integrated here; second order in dt
    evap_cz         the same with ConcZ, the solute kept uniform through the
                    thickness by a fast diffusion
    slab_cz         ConcZ, slow drying: the profile through the thickness
                    against diffusion in a slab with a constant flux at the
                    top (Carslaw and Jaeger's series); second order in Nz
    evap_threshold  one step of a flat film losing E dt = 0.3, 0.45, 0.75 h0:
                    the cap h / (2 dt) acts from E dt > h / 2, at either end
                    of the Crank-Nicolson step, in the film-height and the
                    concentration equations alike (and in 2-D)
    evap_solvent    the same with c0 = 0.5: the evaporation is limited to the
                    solvent there is, E dt <= h (1 - c), at either end
    dried_wm/_cz    a film dried out to c = 1 by a rate that does not fall
                    with c: the solute is kept to rounding and c does not
                    pass 1 (the check found the cap at 1 cutting the
                    solute above it; corrected);
                    _adapt: the same with dt lengthened by the time-step
                    control (the steps' last solves took the next step's dt)
    negpow_rim      a flat film with no flow and SpatialFunc "negPow": the
                    thickness lost in one step is the profile, against its
                    definition across the blend at NegPowRmax; the slope is
                    carried into the blend and the rate is constant past it
    inlet_outlet    a bump carried out through an Outlet, the film fed
                    through a FreshInlet: VolErr and ResinVolErr at
                    rounding, what crossed the edges counted from the face
                    fluxes each step put through them (counted from the
                    velocities and face values of the field after each
                    step, they were off at the order of the scheme, 1.8 in
                    dx; found, corrected); the film uniform again once
                    the bump has left
    solute_balance  the same film drying, so that c varies along it and
                    diffuses through the edges: VolErr and ResinVolErr at
                    rounding with UTOPIA, Koren, the time step adapted, and
                    without the concentration; in 2-D uniform in y, and
                    open on all four sides with every kind of open corner
    wall_balance    a closed box, a strong in-plane gravity toward its
                    walls and a centrifugal force, every convection
                    scheme: nothing crosses a Symmetry wall, |VolErr| at
                    rounding (the body forces went through it, found by
                    tools/proptest.py)
    wall_balance_pinned  the same toward a Pinning wall, the film brought
                    down to it by an EdgeBump (and the 1-D volume took the
                    ghosts in: a pinned film seemed to lose 5e-5)
    wall_balance_slip  wall_balance and wall_balance_pinned (1-D, 2-D) with
                    Navier slip
    wall_balance_cz  a closed ConcZ box with every term of the model, the
                    body forces toward the walls: volume and solute to
                    rounding, 1-D and 2-D, with evaporation or without
    conc_overshoot  a sharp front of the well-mixed concentration, 0.99 next
                    to 0.3, carried by a uniform flow (UTOPIA and Central4,
                    1-D; UTOPIA, 2-D, along a diagonal): the schemes overshoot
                    past c = 1, and the solute above it is moved to the cells
                    around, so ResinVolErr stays at rounding and c <= 1 (the
                    cap at 1 cut it, 0.7 % of the solute over one crossing
                    of the domain; found, corrected)
    conc_overshoot_koren  the same with Koren past Courant 1 (1.5), where it
                    overshoots as well: the limiter is frozen at the iterate
                    as solved, not at the field capped at 1, or the flux form
                    is lost (+1 % of the solute; found, corrected); the step
                    completed with the limiter settled at its own answer and
                    the solute formed from one flux per face, to rounding
    conc_drying     the front of conc_overshoot, 0.9 next to 0.3, on a film
                    drying by Raoult's law as it is carried (UTOPIA and Koren,
                    1-D; UTOPIA, 2-D): evaporation takes solvent only, so
                    the solute is kept, |ResinVolErr| at rounding (the
                    concentration equation solved for c lost 1e-5 to 3e-4
                    of it; found, corrected: it is the balance of h c)
    conc_uniform    a uniform concentration in a closed box with a nozzle,
                    a strong in-plane gravity, the vertical one, the
                    capillary pressure (and the spin in 1-D, which flings
                    liquid sideways): it stays uniform to rounding, the
                    face solute flux being c_f times the very volume flux
                    of the film-height equation
    conc_undershoot a front 0.7 next to 0.005 (UTOPIA, KK, Central4, 1-D;
                    UTOPIA, 2-D; ConcZ, UTOPIA, 1-D): the schemes undershoot
                    below c = 0, and the deficit is filled from the cells
                    around, so c >= 0 and |ResinVolErr| stays at rounding
                    (left below 0, the undershoot passed the divergence
                    test of 0.1 and stopped the run; found, corrected)
    spin_balance    a 1-D closed box spinning (every edge Symmetry, or one
                    Pinning): the liquid the centrifugal term flings into
                    the y that is not solved for is counted in OutflowedVol,
                    its solute in OutflowedResin, so VolErr and ResinVolErr
                    are at rounding, well-mixed (fixed and adaptive dt) and
                    ConcZ (with evaporation, c stratified, too); found
                    uncounted by tools/proptest.py, corrected
    nozzle_balance  a nozzle in a closed box, adaptive dt: VolErr counts
                    what it supplies, to rounding; ResinVolErr the solute
                    that came with it (SuppliedResin: the liquid arrives at
                    the concentration it lands on), to rounding as well
                    (found uncounted, ResinVolErr 1.9 in nozzle_1d_fixed;
                    corrected). Also nozzle_1d_rotating with its arm turning,
                    the film thickened from 10 um to 1.1 mm over 3.3 um
                    cells: found VolErr 4e-5, the capillary term's A h
                    summing over the cells to eps |A| |h| (a 1-D Symmetry
                    ghost off its mirror by rounding added to it);
                    corrected (A h of the capillary and vertical-gravity
                    terms formed face by face, mirror ghosts exact)
    nozzle_supplied the same with the liquid supplied at its own
                    concentration (Physics.Source.ConcType = "supplied"):
                    SuppliedResin is the sum of dt S Conc the solute balance
                    took in, so ResinVolErr stays at rounding (1-D, 2-D, and
                    the thick film with its arm turning); so does VolErr,
                    the thick film's stagnated Newton steps being cut (found
                    taken with a warning, VolErr 2.2e-8; corrected)
    nozzle_mixing   liquid at Conc supplied onto a flat film that does not
                    flow, over the whole domain (h = h0 + S t, c = (h0 c0 +
                    S t Conc)/(h0 + S t)) and under a small nozzle cell by
                    cell (c = (h0 c0 + (h - h0) Conc)/h), 1-D and 2-D; with
                    "local", c stays c0. Exact per step (S constant), so
                    the error is rounding
    leveling_logout  the shipped case leveling_1d_logout, written at 141
                    times spaced logarithmically over 7 decades and landed
                    on (Output.FieldData.LogSchedule, ExactTimes): the times
                    to rounding, and the decay at each as at a fixed step
    leveling_adaptive  the capillary decay of leveling_1d with the time
                    step adapted (cut back from a step too long, then
                    lengthened every third step), well-mixed and ConcZ: the
                    amplitude at the times the outputs report follows the
                    decay of the discrete operator to the error the
                    tolerance allows, and the clock is the sum of the steps
                    solved (JobInfo.txt). The check found the clock adding
                    the lengthened step, which had not been solved: the decay
                    seemed 0.8 % slow (well-mixed; ConcZ moved the film by
                    the lengthened step as well, 8e-5); corrected. With the
                    truncation estimate differencing over the steps actually
                    taken the control takes 69 steps here (385 with the wrong
                    step), for 2.9e-4

The linear checks use the Fourier coefficient of the wave number that was
put in, taken over the cell centers of a periodic domain.

Only the Python standard library is used, so the test runs wherever ctest
does.

Copyright 2017-2026 Suguru Shiratori, Tokyo City University
SPDX-License-Identifier: Apache-2.0
"""
import argparse
import cmath
import glob
import math
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = os.path.join(os.path.dirname(HERE), "cases")
sys.path.insert(0, HERE)
from concz_vs_wm import edit_toml               # noqa: E402
from equivalence import (read_field, drop_section, add_section, arr,  # noqa: E402
                         fixed_steps, run)

RHO, MU, SIG, G = 1000.0, 0.1, 30.0e-3, 9.80665


def case(name):
    with open(os.path.join(CASES, name + ".toml"), encoding="utf-8") as f:
        return f.read()


def fields(d, interval):
    """(time, field) for every field*.dat. The runs here have a fixed time
    step that divides the output interval, so file n is at n * interval."""
    out = []
    for p in sorted(glob.glob(os.path.join(d, "field*.dat"))):
        n = int(re.search(r"(\d+)\.dat$", p).group(1))
        out.append((n * interval, read_field(p)))
    return out


def quiet(src, twoD=False, periodic=True):
    """Every term off but the capillary pressure; the concentration does not
    enter anything; periodic edges."""
    s = edit_toml(src, {}, {
        "Physics.SolutoCapillarity": {"Enable": "false"},
        "Physics.VerticalGravity": {"Enable": "false"},
        "Physics.HorizontalGravity": {"Enable": "false"},
        "Physics.Centrifugal": {"Enable": "false"},
        "Physics.Evaporation": {"Enable": "false"},
        "Fluid.Viscosity": {"Exponent": "0.0"},
        "Fluid.SurfaceTension": {"Coef": "0.0"},
        "Initial.SurfaceShape": {"PrecursorRatio": "0.0"},
    })
    if periodic:
        kind = '"Periodic"'
        s = edit_toml(s, {}, {"Boundary.XminBC": {"Type": kind}, "Boundary.XmaxBC": {"Type": kind},
                              "Boundary.YminBC": {"Type": kind if twoD else '"Symmetry"'},
                              "Boundary.YmaxBC": {"Type": kind if twoD else '"Symmetry"'}})
    return s


def wave_film(src, h0_frac, eps, L, Ly=None):
    """A film h = T (h0_frac + eps cos(2 pi x / L) [cos(2 pi y / Ly)]) on a
    flat substrate."""
    for sec in ("Initial.SurfaceShape.EllipseBump", "Substrate.EllipseBump"):
        src = drop_section(src, sec)
    src = add_section(src, "Initial.SurfaceShape.PeriodicWave", {
        "Order": "1", "CreateType": '"stack"', "Base": repr(h0_frac), "Amplitude": repr(eps),
        "Phase": arr(0.0, 0.0), "Wavelength": arr(L, Ly if Ly else 1.0)}, "Initial.SurfaceShape")
    return src


def mode(f, nx, ny, kx, ky, name="HH"):
    """Complex Fourier coefficient of exp(i (kx x + ky y)) over the cell
    centers (coordinates in mm, kx and ky in 1/m)."""
    s, n = 0j, 0
    for j in (range(1, ny - 1) if ny > 1 else [0]):
        for i in range(1, nx - 1):
            r = j * nx + i
            x = f["xx"][r] * 1e-3
            y = f["yy"][r] * 1e-3 if "yy" in f else 0.0
            s += f[name][r] * cmath.exp(-1j * (kx * x + ky * y))
            n += 1
    return 2 * s / n


def linear_wave(tag, workdir, exe, dim, nx, dt, steps, extra, rate, speed=(0.0, 0.0),
                ky_factor=None, model="WM", L=0.25e-3, precursor=None):
    """Run a small sinusoid and compare its amplitude and phase with
    exp(-rate t) and a translation by speed * t (m/s along x, y). A negative
    rate is a growth. `precursor` sets Initial.SurfaceShape.PrecursorRatio
    (the film is then TotalHeight (Base (1 - p) + p), the sinusoid on it)."""
    src = case("concz_1d_reg" if model == "CZ" else "leveling_1d_reg")
    s = quiet(src, twoD=(dim == 2))
    if precursor is not None:
        s = edit_toml(s, {}, {"Initial.SurfaceShape": {"PrecursorRatio": repr(precursor)}})
    s = edit_toml(s, {}, {"Grid": {"Nx": str(nx), "Xmin": repr(-L / 2), "Xmax": repr(L / 2)}})
    Ly = None
    if dim == 2:
        Ly = L * ky_factor
        ny = max(4, int(round(nx * ky_factor)))
        s = edit_toml(s, {}, {"Grid": {"Dimension": '"xyh"', "Ny": str(ny),
                                       "Ymin": repr(-Ly / 2), "Ymax": repr(Ly / 2)}})
    s = wave_film(s, 0.5, 1e-3, L, Ly)
    s = edit_toml(s, {}, extra)
    interval = dt * steps / 4
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, tag)
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), interval)
    kx = 2 * math.pi / L
    ky = 2 * math.pi / Ly if Ly else 0.0
    (t0, (f0, nx_, ny_, _)), (t1, (f1, _, _, _)) = fs[0], fs[-1]
    #  In 2-D the initial shape is cos kx x cos ky y, i.e. the four modes
    #  (+-kx, +-ky); the (kx, ky) one is followed.
    a0 = mode(f0, nx_, ny_, kx, ky)
    a1 = mode(f1, nx_, ny_, kx, ky)
    t = t1 - t0
    got_rate = -math.log(abs(a1) / abs(a0)) / t
    #  The phase moves by -(kx cx + ky cy) t for a translation at (cx, cy)
    dphase = cmath.phase(a1 / a0)
    want_phase = -(kx * speed[0] + ky * speed[1]) * t
    err_rate = abs(got_rate - rate) / abs(rate)
    err_phase = abs(dphase - want_phase) / (abs(want_phase) if want_phase else 1.0)
    return (err_rate, err_phase, got_rate, rate, dphase, want_phase), None


def k4(L, Ly=None):
    kx = 2 * math.pi / L
    ky = 2 * math.pi / Ly if Ly else 0.0
    return (kx * kx + ky * ky) ** 2, kx * kx + ky * ky


H0 = 5e-6          # the film: TotalHeight 10 um, Base 0.5


def check_leveling_1d(workdir, exe, nx=32, dt=2e-5, steps=200):
    kk4, kk2 = k4(0.25e-3)
    rate = SIG * H0 ** 3 * kk4 / (3 * MU)
    return linear_wave("leveling_1d_n%d" % nx, workdir, exe, 1, nx, dt, steps, {}, rate)


SLIP = 2.5e-6      # the slip length of leveling_slip_1d [m]: Lambda = 0.25, half the film


def check_leveling_slip_1d(workdir, exe, nx=32, dt=2e-5, steps=200, lam=SLIP):
    """leveling_1d with Navier slip: the rate sigma (H0^3/3 + lam H0^2) k^4 / mu."""
    kk4, kk2 = k4(0.25e-3)
    rate = SIG * (H0 ** 3 / 3 + lam * H0 ** 2) * kk4 / MU
    return linear_wave("leveling_slip_1d_n%d_dt%g" % (nx, dt), workdir, exe, 1, nx, dt, steps,
                       {"Physics.Slip": {"Enable": "true", "Length": repr(lam)}}, rate)


def check_eq_slip(workdir, exe, slip=1e-6, T=0.0102):
    """The equilibrium droplet of validation.md section 5.3 (cases/eq/eq_run.toml,
    restarted from eq_n2000.dat, the steady-state test off) advanced to
    T without and with Navier slip: slip changes how fast the film moves,
    not where it rests. Returned: the largest |h(T) - h(0)| / max h with
    slip, and the same without."""
    out = []
    for lam in (None, slip):
        s = case("eq/eq_run")
        s = edit_toml(s, {}, {"Numerics": {"EndTime": repr(T), "SteadyStateCriterion": "-1"},
                              "Output.FieldData": {"VTKFile": "false"}})
        if lam:
            s = edit_toml(s, {}, {"Physics.Slip": {"Enable": "true", "Length": repr(lam)}})
        d = os.path.join(workdir, "eq_slip_%s" % ("on" if lam else "off"))
        os.makedirs(d, exist_ok=True)
        shutil.copy(os.path.join(CASES, "eq", "eq_n2000.dat"), d)
        rc, log = run(exe, d, "a", s, 1800)
        if rc != 0:
            return None, "run failed: " + log[-400:]
        fs = sorted(glob.glob(os.path.join(d, "a", "field*.dat")))
        f0, f1 = read_field(fs[0])[0], read_field(fs[-1])[0]
        out.append(max(abs(a - b) for a, b in zip(f0["HH"], f1["HH"])) / max(f0["HH"]))
    return (out[1], out[0]), None


def read_energy(d):
    """Energy.dat as a list of rows (t, F, D, int D dt, balance)."""
    rows = []
    with open(os.path.join(d, "Energy.dat"), encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            try:
                rows.append([float(x) for x in line.split()])
            except ValueError:
                continue
    return rows


def energy_src(kind, nx, dt, steps):
    """The runs of the Output.Energy checks, nonlinear (a 30 % sinusoid):
    leveling   capillary pressure, periodic
    slip       the same with Navier slip of half the film
    box        capillary pressure and vertical gravity between Symmetry walls
    dewetting  capillary and disjoining pressure (10 deg) on a film 5.5 h*
               thick, spinodally unstable: a 1 mm sinusoid of 30 % grows,
               the film ruptures onto the precursor at about 10 s and the
               liquid gathers into a drop (40 s)
    saturate   the same on a film 2 h* thick (the unstable one of
               spinodal_1d), which does not rupture: the sinusoid grows
               into a steady film, where the dissipation goes to zero
    2d         capillary pressure and vertical gravity in 2-D, periodic
    full       the full curvature (Physics.LaplacePressure.Curvature) on a
               film of 60 +- 40 um over 0.25 mm, periodic: slopes up to 1
    full2d     the same in 2-D"""
    twoD = kind in ("2d", "full2d")
    L = SPIN_L if kind in ("dewetting", "saturate") else 0.25e-3
    s = quiet(case("leveling_2d_reg" if twoD else "leveling_1d_reg"), twoD=twoD, periodic=(kind != "box"))
    if kind in ("dewetting", "saturate"):
        s = edit_toml(s, {}, {"Initial.SurfaceShape": {"PrecursorRatio": "0.1" if kind == "dewetting" else repr(1.0 / 3.0)},
                              "Physics.DisjoiningPressure": {"Enable": "true", "ContactAngle": repr(SPIN_THETA),
                                                             "ExponentN": "3.0", "ExponentM": "2.0"}})
    s = edit_toml(s, {}, {"Grid": {"Nx": str(nx), "Xmin": repr(-L / 2), "Xmax": repr(L / 2)}})
    Ly = None
    if twoD:
        Ly = 1.5 * L
        s = edit_toml(s, {}, {"Grid": {"Dimension": '"xyh"', "Ny": str(int(round(1.5 * nx))),
                                       "Ymin": repr(-Ly / 2), "Ymax": repr(Ly / 2)}})
    if kind in ("full", "full2d"):
        #  the full curvature on a steep film: 60 +- 40 um over 0.25 mm,
        #  slopes up to 1
        s = wave_film(s, 6.0, 4.0, L, Ly)
        s = edit_toml(s, {}, {"Physics.LaplacePressure": {"Enable": "true", "Curvature": '"full"'},
                              "Fluid.Viscosity": {"BaseValue": "100.0"}})
    else:
        s = wave_film(s, 0.5, 0.15, L, Ly)
    if kind in ("box", "2d"):
        s = edit_toml(s, {}, {"Physics.VerticalGravity": {"Enable": "true", "Acceleration": "5000.0"}})
    if kind == "slip":
        s = edit_toml(s, {}, {"Physics.Slip": {"Enable": "true", "Length": repr(SLIP)}})
    s = fixed_steps(s, dt, steps, dt * steps / 8)
    #  A row of Energy.dat at every step, so that a rise of F between two
    #  steps is seen
    return edit_toml(s, {}, {"Output.Energy": {"Enable": "true"},
                             "Output.GeneralHistory": {"TimeInterval": repr(dt)}})


def check_energy(workdir, exe, kind, nx, dt, steps):
    """One run: (largest rise of F between rows relative to F's whole fall,
    the balance of the run, |F(T) - F(0) + int_0^T D dt| / int_0^T D dt,
    the fall of F relative to its start, the largest |Balance| of a step
    relative to the largest D)."""
    d = os.path.join(workdir, "energy_%s_n%d_dt%g" % (kind, nx, dt))
    rc, log = run(exe, d, "a", energy_src(kind, nx, dt, steps), 1800)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    rows = read_energy(os.path.join(d, "a"))
    F = [r[1] for r in rows]
    fall = F[0] - min(F)
    rise = max(max(b - a for a, b in zip(F, F[1:])), 0.0) / fall
    #  A negative dissipation is a rise of F in the making
    if min(r[2] for r in rows) < 0:
        rise = max(rise, -min(r[2] for r in rows) / max(r[2] for r in rows))
    dmax = max(r[2] for r in rows)
    run_bal = abs(F[-1] - F[0] + rows[-1][3]) / rows[-1][3]
    step_bal = max(abs(r[4]) for r in rows[1:]) / dmax
    return (rise, run_bal, fall / abs(F[0]) if F[0] else fall, step_bal), None


_ENERGY = {}


def energy_order(kind, nx, dt, steps):
    """The balance (F^{n+1} - F^n)/dt + (D^n + D^{n+1})/2, relative to D,
    at dt and dt/2 over the same time: its order in dt; and F never rises.
    Made once for each set of arguments."""
    key = (kind, nx, dt, steps)
    if key not in _ENERGY:
        _ENERGY[key] = _energy_order(kind, nx, dt, steps)
    return _ENERGY[key]


def _energy_order(kind, nx, dt, steps):
    """The balance of the whole run at dt and dt/2: its order."""
    a, why = check_energy(W, X, kind, nx, dt, steps)
    if a is None:
        raise RuntimeError(why)
    b, why = check_energy(W, X, kind, nx, dt / 2, 2 * steps)
    if b is None:
        raise RuntimeError(why)
    return a, b, order(a[1], b[1])


#--------------------------------------------------------------------------
#  The full curvature (Physics.LaplacePressure.Curvature = "full"): the
#  equilibrium drop at a large contact angle. With the disjoining pressure
#  B Pi(F), Pi = (h*/F)^3 - (h*/F)^2, the equilibrium sigma kappa + B Pi = lam
#  has the first integral
#      Q(F) = [lam (F - Ff) - B int_Ff^F Pi ds] / sigma,   lam = B Pi(Ff),
#  F'^2 = 1/(1 - Q)^2 - 1 with the full curvature (Q = 1 - cos of the slope
#  angle) and 2 Q with the linear one; Q(Fmax) = 0 at the apex fixes Ff. The
#  calibration of B: sigma (1 - cos theta) = B h*/2 (full), sigma theta^2/2
#  (linear), so that far above the precursor Q -> 1 - cos theta (theta^2/2):
#  a circular cap meeting the substrate at theta, or a parabola of slope
#  theta. The drop of a given volume is found from x(F) = int_F^Fmax dF/F'.
#--------------------------------------------------------------------------
CURV_HS, CURV_H0, CURV_L = 1.0e-6, 30.0e-6, 0.2e-3


def _curv_w(F, hs):
    """int_hs^F Pi ds for n = 3, m = 2."""
    return hs ** 3 * (F ** -2 - hs ** -2) / -2.0 - hs ** 2 * (F ** -1 - hs ** -1) / -1.0


def _curv_ff(Fmax, hs):
    """The precursor film Ff of the drop of apex Fmax (Q(Fmax) = 0)."""
    Pi = lambda F: (hs / F) ** 3 - (hs / F) ** 2
    g = lambda Ff: Pi(Ff) * (Fmax - Ff) - (_curv_w(Fmax, hs) - _curv_w(Ff, hs))
    lo, hi = hs * (1 + 1e-12), hs * 1.5
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(lo) * g(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def curv_drop_1d(Fmax, theta, full, hs=CURV_HS, N=20000, want_slope=False):
    """The equilibrium ridge of apex Fmax [m]: (Ff, excess area [m^2], the
    half-width at half the height above Ff [m][, the steepest slope])."""
    th = math.radians(theta)
    Bs = 2.0 * (1.0 - math.cos(th)) / hs if full else th * th / hs    # B / sigma
    Ff = _curv_ff(Fmax, hs)
    lam = Bs * ((hs / Ff) ** 3 - (hs / Ff) ** 2)

    def slope2(F):
        Q = lam * (F - Ff) - Bs * (_curv_w(F, hs) - _curv_w(Ff, hs))
        return (1.0 / (1.0 - Q) ** 2 - 1.0) if full else 2.0 * Q
    #  F = Fmax - u^2, u = U sin(pi s / 2): dx/du = 2u / F', finite at the
    #  apex, logarithmic at the foot (cut at 1e-7 of U)
    U = math.sqrt(Fmax - Ff)
    xs, Fs = [0.0], [Fmax]
    x, prev = 0.0, None
    for k in range(1, N + 1):
        sk = (k / N) * (1.0 - 1e-7)
        u = U * math.sin(0.5 * math.pi * sk)
        du = U * 0.5 * math.pi * math.cos(0.5 * math.pi * sk) / N * (1.0 - 1e-7)
        F = Fmax - u * u
        S = slope2(F)
        g = 2.0 * u / math.sqrt(S) if S > 0 else 0.0
        if prev is None:
            #  at the apex 2u/F' tends to its limit: take the first point's
            prev = g
        x += 0.5 * (prev + g) * du
        prev = g
        xs.append(x)
        Fs.append(F)
    #  the steepest slope of the profile (the contact angle the drop shows)
    smax = max(math.sqrt(max(slope2(F), 0.0)) for F in Fs[1:])
    area = 0.0
    for k in range(1, len(xs)):
        area += 0.5 * (xs[k] + xs[k - 1]) * (Fs[k - 1] - Fs[k])
    half = Ff + 0.5 * (Fmax - Ff)
    for k in range(1, len(xs)):
        if Fs[k] <= half:
            t = (Fs[k - 1] - half) / (Fs[k - 1] - Fs[k])
            hw = xs[k - 1] + t * (xs[k] - xs[k - 1])
            break
    if want_slope:
        return Ff, 2.0 * area, hw, smax
    return Ff, 2.0 * area, hw


def curv_drop_of_volume(V, L, theta, full, hs=CURV_HS):
    """The ridge of total area V over a domain of length L: (Fmax, Ff,
    half-width, steepest slope)."""
    lo, hi = 2.0 * hs, V / L * 50.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        Ff, a, _ = curv_drop_1d(mid, theta, full, hs, N=4000)
        if Ff * L + a > V:
            hi = mid
        else:
            lo = mid
    Fmax = 0.5 * (lo + hi)
    Ff, a, hw, smax = curv_drop_1d(Fmax, theta, full, hs, want_slope=True)
    return Fmax, Ff, hw, smax


def curv_drop_src(nx, theta, full, twoD=False, T=0.5):
    """A drop on its precursor (1 um, ContactAngle theta) relaxing to rest
    from an elliptic bump, capillary and disjoining pressure only, between
    Symmetry walls; 2-D: a quarter drop on [0, L/2]^2 about the corner."""
    s = quiet(case("leveling_2d_reg" if twoD else "leveling_1d_reg"), twoD=twoD, periodic=False)
    for sec in ("Initial.SurfaceShape.PeriodicWave", "Initial.SurfaceShape.EllipseBump", "Substrate.EllipseBump"):
        s = drop_section(s, sec)
    s = edit_toml(s, {}, {
        "Initial.SurfaceShape": {"TotalHeight": repr(CURV_H0), "PrecursorRatio": repr(CURV_HS / CURV_H0)},
        "Substrate": {"TotalHeight": "0.0"},
        "Physics.LaplacePressure": {"Enable": "true", "Curvature": '"full"' if full else '"linear"'},
        "Physics.DisjoiningPressure": {"Enable": "true", "ContactAngle": repr(theta),
                                       "ExponentN": "3.0", "ExponentM": "2.0"},
        "Numerics": {"EndTime": repr(T), "InitialDt": "1e-7"},
        "Output.FieldData": {"TimeInterval": repr(T), "VTKFile": "false"},
        "Output.GeneralHistory": {"TimeInterval": repr(T / 10)},
        "Output.CalcInfo": {"TimeInterval": repr(T / 10)},
        "Output.ProbeList": {"TimeInterval": repr(T / 10)}})
    if twoD:
        s = edit_toml(s, {}, {"Grid": {"Nx": str(nx), "Ny": str(nx), "Xmin": "0.0", "Xmax": repr(CURV_L / 2),
                                       "Ymin": "0.0", "Ymax": repr(CURV_L / 2)}})
        s = add_section(s, "Initial.SurfaceShape.EllipseBump", {
            "Order": "2", "CreateType": '"stack"', "Base": "0.0", "Height": "0.8",
            "Center": arr(0.0, 0.0), "Width": arr(0.12e-3, 0.12e-3), "SlopeWidth": "30e-6"}, "Initial.SurfaceShape")
    else:
        s = edit_toml(s, {}, {"Grid": {"Nx": str(nx), "Xmin": repr(-CURV_L / 2), "Xmax": repr(CURV_L / 2)}})
        s = add_section(s, "Initial.SurfaceShape.EllipseBump", {
            "Order": "2", "CreateType": '"stack"', "Base": "0.0", "Height": "0.8",
            "Center": arr(0.0, 0.0), "Width": arr(0.12e-3, 1.0), "SlopeWidth": "30e-6"}, "Initial.SurfaceShape")
    return s


_CURV = {}


def check_curv_drop_1d(workdir, exe, nx=400, theta=60.0, full=True):
    """check_curv_drop_1d_run, made once for each set of arguments."""
    key = (workdir, exe, nx, theta, full)
    if key not in _CURV:
        _CURV[key] = check_curv_drop_1d_run(workdir, exe, nx, theta, full)
    return _CURV[key]


def check_curv_drop_1d_run(workdir, exe, nx=400, theta=60.0, full=True):
    """The ridge at rest against curv_drop_1d of the same area: (|Hmax -
    Fmax| / Fmax, |half-width - hw| / hw, the steepest slope of the cells
    against that of the profile, and how far the other model's drop of that
    area is: its apex and its steepest slope)."""
    d = os.path.join(workdir, "curv_drop_1d_%s_n%d_t%g" % ("full" if full else "lin", nx, theta))
    rc, log = run(exe, d, "a", curv_drop_src(nx, theta, full), 3600)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    f = read_field(sorted(glob.glob(os.path.join(d, "a", "field*.dat")))[-1])[0]
    x = [v * 1e-3 for v in f["xx"]]
    h = [v * 1e-6 for v in f["HH"]]
    dx = CURV_L / nx
    V = sum(h) * dx
    Fmax, Ff, hw, sm = curv_drop_of_volume(V, CURV_L, theta, full)
    Fo, _, _, so = curv_drop_of_volume(V, CURV_L, theta, not full)
    smax = max(abs(h[i + 1] - h[i]) / dx for i in range(len(h) - 1))
    hmax = max(h)
    half = Ff + 0.5 * (hmax - Ff)
    #  the half-width from the right flank, interpolated
    k = max(i for i in range(len(h)) if h[i] >= half)
    xr = x[k] + (h[k] - half) / (h[k] - h[k + 1]) * (x[k + 1] - x[k])
    kl = min(i for i in range(len(h)) if h[i] >= half)
    xl = x[kl] - (h[kl] - half) / (h[kl] - h[kl - 1]) * (x[kl] - x[kl - 1])
    return (abs(hmax - Fmax) / Fmax, abs(0.5 * (xr - xl) - hw) / hw, abs(smax - sm) / sm,
            abs(Fo - Fmax) / Fmax, abs(so - sm) / sm), None


def check_leveling_2d(workdir, exe, nx=24, dt=2e-5, steps=100):
    kk4, kk2 = k4(0.25e-3, 0.25e-3 * 1.5)
    rate = SIG * H0 ** 3 * kk4 / (3 * MU)
    return linear_wave("leveling_2d_n%d" % nx, workdir, exe, 2, nx, dt, steps, {}, rate,
                       ky_factor=1.5)


def check_gravity_1d(workdir, exe, nx=32, dt=2e-5, steps=200):
    kk4, kk2 = k4(0.25e-3)
    g = 5000.0
    rate = SIG * H0 ** 3 * kk4 / (3 * MU) + RHO * g * H0 ** 3 * kk2 / (3 * MU)
    return linear_wave("gravity_1d_n%d" % nx, workdir, exe, 1, nx, dt, steps,
                       {"Physics.VerticalGravity": {"Enable": "true", "Acceleration": repr(g)}}, rate)


#  The linear stability of a flat film under capillary and disjoining
#  pressure. With Pi(h) = B [(h*/h)^n - (h*/h)^m], B = (n-1)(m-1) sigma
#  theta_e^2 / (2 h* (n-m)) (the calibration of NonDimensionalNumbers), a
#  sinusoid of wavenumber k on a film of mean thickness h0 grows at
#
#      omega = -(h0^3 / 3 mu) k^2 (sigma k^2 - Pi'(h0)),
#      Pi'(h) = -B [n (h*/h)^n - m (h*/h)^m] / h,
#
#  (in the dimensionless form of the instructions, -H0^3 k^2 (k^2 + Bo -
#  Dp Pi'(H0)) / 3, Bo = 0 here), so the film is spinodally unstable at long
#  wavelengths where Pi'(h0) > 0, i.e. h0 > h* (n/m)^(1/(n-m)) = 1.5 h* for
#  (3, 2). The film of the check is TotalHeight (Base (1 - p) + p) with
#  Base 0.5 and p the PrecursorRatio: h*/h0 = 1/2 for p = 1/3 (unstable),
#  4/5 for p = 2/3 (stable at every wavelength).
SPIN_L = 1.0e-3      # the wavelength
SPIN_THETA = 10.0    # ContactAngle [deg]


def spinodal_rate(p, L=SPIN_L, theta=SPIN_THETA, n=3.0, m=2.0, total=10e-6):
    """The growth rate omega (> 0: the sinusoid grows)."""
    hstar = p * total
    h0 = total * (0.5 * (1.0 - p) + p)
    th = theta * math.pi / 180.0
    B = (n - 1) * (m - 1) * SIG * th * th / (2.0 * hstar * (n - m))
    r = hstar / h0
    dpi = -B * (n * r ** n - m * r ** m) / h0
    k2 = (2 * math.pi / L) ** 2
    return -(h0 ** 3 / (3 * MU)) * k2 * (SIG * k2 - dpi)


def check_spinodal(workdir, exe, p, nx=32, dt=1e-3, steps=4000):
    rate = -spinodal_rate(p)        # linear_wave takes a decay rate
    extra = {"Physics.DisjoiningPressure": {"Enable": "true", "ContactAngle": repr(SPIN_THETA),
                                            "ExponentN": "3.0", "ExponentM": "2.0"}}
    return linear_wave("spinodal_p%.3f_n%d_dt%g" % (p, nx, dt), workdir, exe, 1, nx, dt, steps,
                       extra, rate, L=SPIN_L, precursor=p)


def check_potential(workdir, exe, nx=32, p=1.0 / 3.0, g=500.0, full=False):
    """Output.FieldData.WritePotential: the PHI column of the initial field
    (a 1 mm sinusoid on a film under capillary and disjoining pressure and
    vertical gravity) against sigma lap(h) + Pi(h) - rho g h at the cell
    centers, lap the second difference: the relative error over the cells.
    full: the full curvature (Curvature.h) on a sinusoid of 60 +- 40 um over
    0.25 mm, the face weights 1/sqrt(1 + slope^2) in the difference, and
    the disjoining pressure calibrated with 1 - cos theta."""
    src = case("leveling_1d_reg")
    s = quiet(src)
    L = 0.25e-3 if full else SPIN_L
    s = edit_toml(s, {}, {"Initial.SurfaceShape": {"PrecursorRatio": repr(p)},
                          "Physics.LaplacePressure": {"Enable": "true", "Curvature": '"full"' if full else '"linear"'},
                          "Grid": {"Nx": str(nx), "Xmin": repr(-L / 2), "Xmax": repr(L / 2)},
                          "Physics.DisjoiningPressure": {"Enable": "true", "ContactAngle": repr(SPIN_THETA),
                                                         "ExponentN": "3.0", "ExponentM": "2.0"},
                          "Physics.VerticalGravity": {"Enable": "true", "Acceleration": repr(g)},
                          "Output.FieldData": {"WritePotential": "true"}})
    s = wave_film(s, 6.0, 4.0, L) if full else wave_film(s, 0.5, 1e-2, SPIN_L)
    s = fixed_steps(s, 1e-6, 1, 1e-6)
    d = os.path.join(workdir, "potential_full_1d" if full else "potential_1d")
    rc, log = run(exe, d, "a", s, 300)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    path = os.path.join(d, "a", "field00000.dat")
    with open(path, encoding="utf-8") as f:
        head = f.readline()
    if "PHI[Pa]" not in head:
        return None, "no PHI[Pa] column in " + path
    f0, n_, _, _ = read_field(path)
    total = 10e-6
    hstar = p * total
    th = SPIN_THETA * math.pi / 180.0
    B = 2.0 * SIG * th * th / (2.0 * hstar)     # (n-1)(m-1)/(n-m) = 2 for (3, 2)
    if full:
        B = 2.0 * SIG * (1.0 - math.cos(th)) / hstar
    xs = [x * 1e-3 for x in f0["xx"]]
    hs = [h * 1e-6 for h in f0["HH"]]
    phi = f0["PHI"]
    err, scale = 0.0, 0.0
    for i in range(2, len(xs) - 2):
        dxl, dxr = xs[i] - xs[i - 1], xs[i + 1] - xs[i]
        gr, gl = (hs[i + 1] - hs[i]) / dxr, (hs[i] - hs[i - 1]) / dxl
        if full:
            gr, gl = gr / math.sqrt(1.0 + gr * gr), gl / math.sqrt(1.0 + gl * gl)
        lap = 2.0 * (gr - gl) / (dxl + dxr)
        r = hstar / hs[i]
        want = SIG * lap + B * (r ** 3 - r ** 2) - RHO * g * hs[i]
        err = max(err, abs(phi[i] - want))
        scale = max(scale, abs(want))
    return err / scale, None


def scheme(height):
    """Numerics.Convection for the upwinded fluxes of the film height, or
    nothing for the default"""
    return {"Numerics.Convection": {"Height": '"%s"' % height}} if height else {}


def check_wave_1d(workdir, exe, nx=32, dt=2e-5, steps=200, height=None):
    kk4, kk2 = k4(0.25e-3)
    g = 5.0e4
    rate = SIG * H0 ** 3 * kk4 / (3 * MU)
    c = RHO * g * H0 ** 2 / MU
    extra = {"Physics.HorizontalGravity": {"Enable": "true", "Acceleration": arr(g, 0.0)}}
    extra.update(scheme(height))
    return linear_wave("wave_1d_%s_n%d" % (height or "default", nx), workdir, exe, 1, nx, dt, steps,
                       extra, rate, speed=(c, 0.0))


def check_wave_2d(workdir, exe, nx=24, dt=2e-5, steps=100, height=None):
    kk4, kk2 = k4(0.25e-3, 0.25e-3 * 1.5)
    gx, gy = 4.0e4, 3.0e4
    rate = SIG * H0 ** 3 * kk4 / (3 * MU)
    c = (RHO * gx * H0 ** 2 / MU, RHO * gy * H0 ** 2 / MU)
    extra = {"Physics.HorizontalGravity": {"Enable": "true", "Acceleration": arr(gx, gy)}}
    extra.update(scheme(height))
    return linear_wave("wave_2d_%s_n%d" % (height or "default", nx), workdir, exe, 2, nx, dt, steps,
                       extra, rate, speed=c, ky_factor=1.5)


def check_leveling_cz(workdir, exe, nx=32, dt=2e-5, steps=200):
    kk4, kk2 = k4(0.25e-3)
    rate = SIG * H0 ** 3 * kk4 / (3 * MU)
    return linear_wave("leveling_cz_n%d" % nx, workdir, exe, 1, nx, dt, steps, {}, rate,
                       model="CZ")


def check_wave_cz(workdir, exe, nx=32, dt=2e-5, steps=200):
    kk4, kk2 = k4(0.25e-3)
    g = 5.0e4
    rate = SIG * H0 ** 3 * kk4 / (3 * MU)
    c = RHO * g * H0 ** 2 / MU
    return linear_wave("wave_cz_n%d" % nx, workdir, exe, 1, nx, dt, steps,
                       {"Physics.HorizontalGravity": {"Enable": "true", "Acceleration": arr(g, 0.0)}},
                       rate, speed=(c, 0.0), model="CZ")


def flat(src, extra, model="WM", nx=10):
    """A flat film of h0 = 5 um, no precursor, periodic in x, the given terms
    on top of the capillary pressure (which does nothing on a flat film)."""
    s = quiet(src)
    s = wave_film(s, 0.5, 0.0, 1.0)
    s = edit_toml(s, {}, dict({"Grid": {"Nx": str(nx)},
                               "Physics.ConcField": {"Model": '"%s"' % model}}, **extra))
    return s


def check_spin_1d(workdir, exe, dt=1e-3, steps=300):
    """A strip of a flat film that goes on beyond the domain (an Outlet at
    either end: a rotating film is not periodic, and the solver refuses a
    Periodic edge with the centrifugal term)."""
    w = 2000.0
    s = flat(case("leveling_1d_reg"), {"Physics.Centrifugal": {
        "Enable": "true", "RotationRate": repr(w), "RotationAxis": arr(0.0, 0.0)},
        "Boundary.XminBC": {"Type": '"Outlet"'}, "Boundary.XmaxBC": {"Type": '"Outlet"'}})
    interval = dt * steps / 3
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "spin_1d")
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    worst = 0.0
    for t, (f, nx, ny, nz) in fields(os.path.join(d, "a"), interval):
        want = H0 / math.sqrt(1.0 + 4.0 * RHO * w * w * H0 * H0 * t / (3.0 * MU))
        for i in range(1, nx - 1):
            worst = max(worst, abs(f["HH"][i] * 1e-6 - want) / (H0 - want if t else 1.0))
    return worst, None


def evap_ode(c0, mr, E0, T, n=200000):
    """h(t) of a drying flat film, h' = -E0 (1 - chi(c)), c h = c0 h0,
    by RK4 in n steps; returns (h/h0 at T, c at T)."""
    def rhs(h):
        c = c0 / h
        chi = (c / mr) / (c / mr + (1.0 - c))
        return -E0 * (1.0 - chi) / H0
    h, dt = 1.0, T / n
    for _ in range(n):
        k1 = rhs(h); k2 = rhs(h + 0.5 * dt * k1); k3 = rhs(h + 0.5 * dt * k2); k4_ = rhs(h + dt * k3)
        h += dt * (k1 + 2 * k2 + 2 * k3 + k4_) / 6.0
    return h, c0 / h


def check_evap(workdir, exe, model, dt=1e-3, steps=400):
    E0 = 5e-6
    extra = {"Physics.Evaporation": {"Enable": "true", "Coef": repr(E0),
                                     "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'},
             "Fluid.Diffusivity": {"BaseValue": "1e-6", "Exponent": "0.0"}}
    base = case("concz_1d_reg") if model == "CZ" else case("leveling_1d_reg")
    s = flat(base, extra, model)
    interval = dt * steps / 2
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "evap_" + model)
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    mr = 2000.0 / 100.0
    t, (f, nx, ny, nz) = fields(os.path.join(d, "a"), interval)[-1]
    hr, cr = evap_ode(0.5, mr, E0, t)
    i = nx // 2
    h = f["HH"][i] * 1e-6 / H0
    c = (sum(f["CC"][k * nx + i] for k in range(1, nz - 1)) / (nz - 2)) if model == "CZ" else f["CC"][i]
    return max(abs(h - hr) / (1 - hr), abs(c - cr) / (cr - 0.5)), None


def check_evap_wm(workdir, exe, **kw):
    return check_evap(workdir, exe, "WM", **kw)


def check_evap_cz(workdir, exe, **kw):
    return check_evap(workdir, exe, "CZ", **kw)


def check_slab_cz(workdir, exe, nz=20, dt=1e-3, steps=200):
    """Slow drying of a flat ConcZ film: the solute that the receding
    surface leaves behind diffuses down into a slab with no flux at the
    bottom. To first order in E h / D the profile relative to its mean is

        (q h / D) [ (3 zeta^2 - 1)/6 - 2/pi^2 sum (-1)^n/n^2 exp(-n^2 pi^2 D t/h^2) cos(n pi zeta) ]

    with q = c E the flux (Carslaw and Jaeger, the slab with a constant
    flux at one face). E h / D is 5e-5 here, so the linearization costs
    less than that."""
    E0, D = 1e-9, 1e-10
    extra = {"Grid": {"Nz": str(nz)},
             "Physics.Evaporation": {"Enable": "true", "Coef": repr(E0),
                                     "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'},
             "Fluid.Diffusivity": {"BaseValue": repr(D), "Exponent": "0.0"}}
    s = flat(case("concz_1d_reg"), extra, "CZ")
    interval = dt * steps / 2
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "slab_cz_nz%d" % nz)
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), interval)
    (t0, (f0, nx, ny, nz_)), (t1, (f1, _, _, _)) = fs[0], fs[-1]
    i = nx // 2
    h0, h1 = f0["HH"][i] * 1e-6, f1["HH"][i] * 1e-6
    col = [f1["CC"][k * nx + i] for k in range(nz_)]
    cells = col[1:-1]
    mean = sum(cells) / len(cells)
    q = mean * (h0 - h1) / t1              # the flux the surface actually took
    h = 0.5 * (h0 + h1)
    worst, amp = 0.0, q * h / D
    for k, c in enumerate(cells):
        z = (k + 0.5) / len(cells)
        ser = sum((-1) ** n / n ** 2 * math.exp(-n * n * math.pi ** 2 * D * t1 / (h * h))
                  * math.cos(n * math.pi * z) for n in range(1, 200))
        want = amp * ((3 * z * z - 1) / 6 - 2 / math.pi ** 2 * ser)
        worst = max(worst, abs((c - mean) - want))
    return worst / (amp / 3), None


def check_nozzle_arm(workdir, exe, dt=1e-3):
    """A nozzle on a rotating arm over a film with no flow at all: every point
    just collects what falls on it, so the centroid of what arrived between
    two outputs is the mean position of the nozzle over that interval.

    The arm (length 0.8 mm, pivot at the origin, 1 rad/s) ramps up over
    Ts = 0.3 s, turns steadily for Tm = 0.5 s and ramps down over another
    0.3 s. Its angle is the integral of the rate, 0.15 rad at the end of the
    ramp-up, and it stops at omega (Ts + Tm) = 0.8 rad. Returns the largest
    error of the centroid over the steady turn [0.3, 0.6] s and after the
    stop [1.2, 1.5] s, relative to the arm length."""
    L, w, Ts, Tm = 0.8e-3, 1.0, 0.3, 0.5
    s = flat(case("leveling_1d_reg"), {
        "Grid": {"Nx": "400", "Xmin": "-1.0e-3", "Xmax": "1.0e-3"},
        "Physics.LaplacePressure": {"Enable": "false"},
        "Physics.Source": {"Enable": "true", "Radius": "20e-6", "InletRate": "1e-5",
                           "TimeConstant": "0.0", "ArmLength": repr(L),
                           "ArmCenter": arr(0.0, 0.0), "RotationRate": repr(w),
                           "StartAngle": "0.0", "RampTime": repr(Ts),
                           "PlateauTime": repr(Tm), "SubRegions": "8"}}, nx=400)
    s = edit_toml(s, {}, {"Grid": {"Xmin": "-1.0e-3", "Xmax": "1.0e-3"}})
    interval, steps = 0.3, int(round(1.5 / dt))
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "nozzle_arm")
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), interval)

    def centroid(k0, k1):
        (_, (f0, nx, _, _)), (_, (f1, _, _, _)) = fs[k0], fs[k1]
        num = den = 0.0
        for i in range(1, nx - 1):
            dh = f1["HH"][i] - f0["HH"][i]
            num += f0["xx"][i] * 1e-3 * dh
            den += dh
        return num / den

    steady = L * (math.sin(Ts / 2 + w * 0.3) - math.sin(Ts / 2)) / (w * 0.3)
    stop = L * math.cos(w * (Ts + Tm))
    return max(abs(centroid(1, 2) - steady), abs(centroid(4, 5) - stop)) / L, None


def dry_profile_reference(h0, c0, E0, mr, D0, De, c0D, T, n=600, steps=3000):
    """The concentration through a flat drying film, by a finite-volume
    solution of its own: in zeta = z/h the solute per cell is conserved,

        (h c)_t = d/dzeta [ h_t zeta c + (D(c)/h) c_zeta ],

    with no flux at the bottom or at the surface (the solvent leaves, the
    solute stays: D c_z = c E at the surface), h_t = -E0 (1 - chi(c_s)), and
    D = D0 exp(De (c - c0D)). Implicit midpoint in time, each step solved by
    iterating the tridiagonal system; n cells. Returns (h(T), c at the cell
    centers)."""
    dz = 1.0 / n
    c = [c0] * n
    h = h0
    dt = T / steps

    def evap(cs):
        chi = (cs / mr) / (cs / mr + (1.0 - cs))
        return E0 * (1.0 - chi)

    def surface(cc, hh):
        #  c_s from the top cell and the flux condition (D/h) c_zeta = c_s E
        cs = cc[-1]
        for _ in range(3):
            D = D0 * math.exp(De * (cs - c0D))
            cs = cc[-1] / (1.0 - 0.5 * dz * hh * evap(cs) / D)
        return cs

    for _ in range(steps):
        cmid, hmid = c[:], h
        for _it in range(3):
            cs = surface(cmid, hmid)
            ht = -evap(cs)
            hnew = h + dt * ht
            hm = 0.5 * (h + hnew)
            #  (hnew c_new - h c_old)/dt = 0.5 (L c_new + L c_old), L frozen at the midpoint
            a_, b_, cc_, r_ = [0.0] * n, [0.0] * n, [0.0] * n, [0.0] * n
            coef = []
            for j in range(n - 1):
                zf = (j + 1) * dz
                Df = D0 * math.exp(De * (0.5 * (cmid[j] + cmid[j + 1]) - c0D))
                coef.append((ht * zf * 0.5, Df / (hm * dz)))      # F = u (c_j + c_j+1) + k (c_j+1 - c_j)
            def L(v, j):
                out = 0.0
                if j < n - 1:
                    u, k = coef[j]; out += u * (v[j] + v[j + 1]) + k * (v[j + 1] - v[j])
                if j > 0:
                    u, k = coef[j - 1]; out -= u * (v[j - 1] + v[j]) + k * (v[j] - v[j - 1])
                return out / dz
            for j in range(n):
                b_[j] = hnew / dt
                r_[j] = h * c[j] / dt + 0.5 * L(c, j)
                if j < n - 1:
                    u, k = coef[j]; b_[j] -= 0.5 * (u - k) / dz; cc_[j] = -0.5 * (u + k) / dz
                if j > 0:
                    u, k = coef[j - 1]; b_[j] -= 0.5 * (-u - k) / dz; a_[j] = -0.5 * (-u + k) / dz
            #  Thomas
            cp, dp = [0.0] * n, [0.0] * n
            cp[0] = cc_[0] / b_[0]; dp[0] = r_[0] / b_[0]
            for j in range(1, n):
                m = b_[j] - a_[j] * cp[j - 1]
                cp[j] = cc_[j] / m if j < n - 1 else 0.0
                dp[j] = (r_[j] - a_[j] * dp[j - 1]) / m
            cn = [0.0] * n
            cn[-1] = dp[-1]
            for j in range(n - 2, -1, -1):
                cn[j] = dp[j] - cp[j] * cn[j + 1]
            cmid = [0.5 * (x + y) for x, y in zip(c, cn)]
            hmid = hm
        c, h = cn, hnew
    return h, c


def check_dried_out(workdir, exe, model, twoD=False, a=0.6, dt=0.01, steps=40, adaptive=False):
    """A flat film dried out to c = 1: a rate that does not fall with c
    (PowerN with exponent 0, which never stops by itself) taking E dt = a h0
    a step, c0 = 0.5, 40 steps. The evaporation is limited to the solvent
    there is (C_Evaporation::SolventLimit), so the film approaches c = 1 --
    a third of the solvent left after each step once the limit acts -- and
    reaches it to rounding without passing it. Returns (the change of the
    solute sum h mean(c) between the first and the last field, the largest
    c - 1, 1 - the smallest c of the last field). A cap of the field at
    c = 1 that took the solute above it away would show as a loss here.

    adaptive: the time-step control on, so that dt is lengthened as the film
    dries (the run must say "dt+"). TimeStepAdjustment lengthens DT().now
    before the step is finished, and the last solve of the well-mixed
    concentration once took that, the next step's dt, with the evaporation
    of this one: the solute grew at every lengthening (ResinVolErr 1e-5 in
    wet_coupled)."""
    extra = {"Physics.Evaporation": {"Enable": "true", "Coef": repr(a * H0 / dt),
                                     "ConcFunc": '"PowerN"', "PowerN": "0.0", "ConcR": "0.0",
                                     "SpatialFunc": '"uniform"',
                                     #  (no dry-out stop: c does not pass 1)
                                     "EndConcType": '"min"', "EndConcValue": "1.0"},
             "Fluid.Diffusivity": {"BaseValue": "1e-9", "Exponent": "0.0"}}
    if twoD:
        extra["Grid"] = {"Nx": "6", "Ny": "6"}
    if model == "CZ":
        base = case("concz_2d" if twoD else "concz_1d_reg")
        extra.setdefault("Grid", {})["Nz"] = "8"
    else:
        base = case("leveling_2d_reg" if twoD else "leveling_1d_reg")
    s = flat(base, extra, model, nx=6 if twoD else 10)
    s = fixed_steps(s, dt, steps, dt * steps)
    if adaptive:
        s = edit_toml(s, {}, {"Numerics.TimeStepControl": {"Enable": "true", "KeepSteps": "2",
                                                            "ChangeFactor": "0.75", "Criterion": "0.5",
                                                            "MaxDtFactor": "1e10", "MinDt": "1e-15"}})
    d = os.path.join(workdir, "dried_%s_%s%s" % (model, "2d" if twoD else "1d", "_adapt" if adaptive else ""))
    rc, log = run(exe, d, "a", s, 600)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    if adaptive and "dt+" not in log:
        return None, "the time step was never lengthened: " + log[-200:]
    fs = fields(os.path.join(d, "a"), dt * steps)
    sol = []
    for _, (f, nx, ny, nz) in (fs[0], fs[-1]):
        cmax, cmin = 0.0, 2.0       # (of the last field, in the end)
        cols = [(i, j) for j in (range(1, ny - 1) if ny > 1 else [0]) for i in range(1, nx - 1)]
        n2 = nx * ny
        tot = 0.0
        for i, j in cols:
            r = j * nx + i
            cs = [f["CC"][k * n2 + r] for k in range(1, nz - 1)] if model == "CZ" else [f["CC"][r]]
            tot += f["HH"][r] * sum(cs) / len(cs)
            cmax, cmin = max(cmax, max(cs)), min(cmin, min(cs))
        sol.append(tot)
    return (abs(sol[1] / sol[0] - 1.0), max(cmax - 1.0, 0.0), 1.0 - cmin), None


def check_dry_cz(workdir, exe, nz=16, dt=1e-4, T=0.05):
    """A flat ConcZ film drying at a Peclet number E h/D of order 1, so that
    the solute piles up under the surface -- the regime slab_cz, at 5e-5,
    stays out of -- with a diffusivity that depends on the concentration.
    The profile the vertical advection of the zeta mapping and the diffusion
    shape together is compared with dry_profile_reference, a solution of the
    same equations by other means on 600 cells. Returns the largest error
    over the cells relative to the rise of the surface concentration."""
    E0, D0, De = 2e-5, 1e-10, -3.0
    extra = {"Grid": {"Nz": str(nz)},
             "Physics.Evaporation": {"Enable": "true", "Coef": repr(E0),
                                     "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'},
             "Fluid.Diffusivity": {"BaseValue": repr(D0), "Exponent": repr(De), "BaseConc": "0.5"}}
    s = flat(case("concz_1d_reg"), extra, "CZ")
    steps = int(round(T / dt))
    s = fixed_steps(s, dt, steps, T)
    d = os.path.join(workdir, "dry_cz_nz%d" % nz)
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), T)
    (t0, (f0, nx, ny, nz_)), (t1, (f1, _, _, _)) = fs[0], fs[-1]
    i = nx // 2
    h0 = f0["HH"][i] * 1e-6
    cells = [f1["CC"][k * nx + i] for k in range(nz_)][1:-1]
    href, cref = dry_profile_reference(h0, 0.5, E0, 2000.0 / 100.0, D0, De, 0.5, t1)
    n = len(cref)

    def at(z):
        x = z * n - 0.5
        j = min(max(int(math.floor(x)), 0), n - 2)
        w = x - j
        return (1 - w) * cref[j] + w * cref[j + 1]
    rise = max(cref) - 0.5
    worst = max(abs(c - at((k + 0.5) / len(cells))) for k, c in enumerate(cells))
    herr = abs(f1["HH"][i] * 1e-6 - href) / (h0 - href)
    return max(worst / rise, herr), None


def check_evap_cap(workdir, exe):
    """A flat film drying so fast that one step would take more than half of
    it, and more than the solvent it holds (c0 = 0.5): the evaporation is
    capped at h / (2 dt) and at the solvent h (1 - c) / dt, at the start of
    the step and at its end alike. The start takes 0.5 h0 (both caps), the
    end h1 - c0 h0 (the solvent), so h1 = h0 - (0.5 h0 + h1 - 0.5 h0) / 2,
    h1 = 2/3 h0 (evap_cap_step) -- and the solute h c must not change. (The
    cap of h / 2 alone gives 0.6 h0; a concentration equation that enriched
    the solute at the uncapped rate would make 30 % more solute in this one
    step.) Returns the larger of the two errors."""
    E0, dt = 1e-3, 0.01
    s = flat(case("leveling_1d_reg"), {
        "Physics.Evaporation": {"Enable": "true", "Coef": repr(E0),
                                "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'},
        "Fluid.Diffusivity": {"BaseValue": "1e-6", "Exponent": "0.0"}}, "WM")
    s = fixed_steps(s, dt, 1, dt)
    d = os.path.join(workdir, "evap_cap")
    rc, log = run(exe, d, "a", s, 300)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), dt)
    (_, (f0, nx, _, _)), (_, (f1, _, _, _)) = fs[0], fs[1]
    i = nx // 2
    h0, h1 = f0["HH"][i], f1["HH"][i]
    wh, _ = evap_cap_step(1e3, 0.5)
    #  h1 to where the Newton iteration stops, the solute to rounding (as
    #  in check_evap_threshold)
    return max(abs(h1 / h0 - wh), 1e6 * abs(h1 * f1["CC"][i] / (h0 * f0["CC"][i]) - 1.0)), None


def evap_cap_step(a, c0):
    """One Crank-Nicolson step of a flat film losing E dt = a h0, the rate
    independent of c, capped at h / (2 dt) and at the solvent h (1 - c) / dt
    at the start of the step (h0, c0) and at its end (h1, c1) alike. Returns
    (h1 / h0, c1 / c0): the film height from h1 = h0 - dt (e(h0) + e(h1)) / 2
    (solved by fixed point; the map contracts by 1/2), and c1 / c0 = h0 / h1:
    the concentration equation enriches the solute with the evaporation the
    film-height equation took out, over the film it ends on, so the solute h c
    of a film that only dries is kept exactly."""
    e0 = min(a, 0.5, 1.0 - c0)
    h1 = 1.0
    for _ in range(200):
        h1 = 1.0 - 0.5 * e0 - 0.5 * min(a, 0.5 * h1, max(h1 - c0, 0.0))
    return h1, 1.0 / h1


def check_evap_threshold(workdir, exe, a, twoD=False, c0=0.1):
    """The evaporation caps' thresholds: a flat film losing E dt = a h0 in
    one step, the rate independent of c (PowerN with exponent 0), against
    evap_cap_step(a, c0). With c0 = 0.1 the solvent limit stays out of it and
    the cap of h / 2 is tested: a = 0.3 is never capped (h1 = 0.7 h0); 0.45 is
    below the threshold h / 2 at the start of the step and above it at the
    end (0.62 h0 -- a threshold of h would give 0.55); 0.75, between h / 2 and
    h, is above it at both (0.6 h0 -- a threshold of h would give 0.5). With
    c0 = 0.5 the solvent is the tighter limit: 0.3 passes it at the end of
    the step (h1 = 0.7333 h0, against 0.7 without it), 0.75 at both ends
    (2/3 h0). The concentration after the step is h0 / h1 times c0 in every
    case: the solute h c is kept exactly, because the concentration
    equation takes what the film-height equation took out (with the rate
    itself, implicitly, it is kept only to the order of the scheme below the
    cap, 1.0245 at a = 0.3). Returns the larger of the two errors."""
    dt = 0.01
    extra = {"Physics.Evaporation": {"Enable": "true", "Coef": repr(a * H0 / dt),
                                     "ConcFunc": '"PowerN"', "PowerN": "0.0",
                                     "SpatialFunc": '"uniform"'},
             "Fluid.Diffusivity": {"BaseValue": "1e-6", "Exponent": "0.0"},
             "Initial.Concentration": {"Value": repr(c0)}}
    if twoD:
        extra["Grid"] = {"Nx": "6", "Ny": "6"}
    s = flat(case("leveling_2d_reg" if twoD else "leveling_1d_reg"), extra, "WM")
    s = fixed_steps(s, dt, 1, dt)
    d = os.path.join(workdir, "evap_threshold_%s_%g_%g" % ("2d" if twoD else "1d", a, c0))
    rc, log = run(exe, d, "a", s, 300)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), dt)
    (_, (f0, nx, ny, _)), (_, (f1, _, _, _)) = fs[0], fs[1]
    i = (ny // 2) * nx + nx // 2 if twoD else nx // 2
    h0, h1 = f0["HH"][i], f1["HH"][i]
    wh, _ = evap_cap_step(a * H0 / (h0 * 1e-6), c0)
    #  h1 to where the Newton iteration stops (NewtonEpsilonRel; the caps act
    #  on its guess); the solute h c to rounding, weighted so that the
    #  one bound of the plan (1e-6) holds it to 1e-12
    return max(abs(h1 / h0 - wh), 1e6 * abs(h1 * f1["CC"][i] / (h0 * f0["CC"][i]) - 1.0)), None


def negpow_profile(r, rmax, n, dr):
    """f_space of SpatialFunc = "negPow" at the radius r, evaluated here from
    its definition: the negative power k (1 - r / rmax')^(-n),
    k = (1 - n)(2 - n) / 2, rmax' = rmax (1 + 1e-3), at most 10, up to
    rmax - eps (eps = 5 cells); from there a quarter cosine that leaves it
    with its value and slope -- the slope a one-cell backward difference --
    and rises to a maximum at rmax; constant beyond."""
    def negpow(x):
        u = 1.0 - x / (rmax * (1.0 + 1e-3))
        if u < 1e-12:
            u = 1e-10
        return min(0.5 * (1.0 - n) * (2.0 - n) * u ** (-n), 10.0)
    eps = 5.0 * dr
    if r < rmax - eps:
        return negpow(r)
    fre = negpow(rmax - eps)
    slope = (fre - negpow(rmax - eps - dr)) / dr
    return fre + 2.0 * eps / math.pi * slope * math.cos(0.5 * math.pi * (min(r, rmax) - rmax) / eps)


def check_negpow_rim(workdir, exe, nx=100, expo=0.25):
    """The "negPow" evaporation profile across its rim: a flat film on
    [-0.5, 0.5] mm with no flow at all (no capillary pressure), the
    rate independent of c and h, and NegPowRmax = 0.3 mm, so that the cells
    run from the negative-power curve through the blend (0.25 .. 0.3 mm) to
    3.9 blend widths past the rim. One Crank-Nicolson step then removes
    E0 f_space(|x|) dt from every cell exactly. Returns (the largest
    difference from negpow_profile, relative to its value at the rim;
    the slope jump where the blend takes over, relative to the slope;
    the spread of f past rmax, relative to its value there)."""
    dt, rmax, L = 1e-3, 0.3e-3, 1.0e-3
    E0 = 0.04 * H0 / dt
    s = flat(case("leveling_1d_reg"), {
        "Grid": {"Nx": str(nx), "Xmin": repr(-L / 2), "Xmax": repr(L / 2)},
        "Physics.LaplacePressure": {"Enable": "false"},
        "Physics.Evaporation": {"Enable": "true", "Coef": repr(E0),
                                "ConcFunc": '"PowerN"', "PowerN": "0.0",
                                "SpatialFunc": '"negPow"', "NegPowExponent": repr(expo),
                                "NegPowRmax": repr(rmax)}}, "WM", nx=nx)
    s = fixed_steps(s, dt, 1, dt)
    d = os.path.join(workdir, "negpow_rim")
    rc, log = run(exe, d, "a", s, 300)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), dt)
    (_, (f0, n, _, _)), (_, (f1, _, _, _)) = fs[0], fs[1]
    dx = L / nx
    xs = [-L / 2 + (i - 0.5) * dx for i in range(1, n - 1)]     # the cells of rows 1 .. n-2
    got = [(f0["HH"][i] - f1["HH"][i]) * 1e-6 / (E0 * dt) for i in range(1, n - 1)]
    want = [negpow_profile(abs(x), rmax, expo, dx) for x in xs]
    if any(abs(x - 1e-3 * f0["xx"][i]) > 1e-3 * dx for i, x in zip(range(1, n - 1), xs)):
        return None, "the cell centers are not where this check puts them"
    scale = negpow_profile(rmax, rmax, expo, dx)
    err = max(abs(g - w) for g, w in zip(got, want)) / scale
    #  x > 0: the last two cells on the negative-power curve and the first two of the
    #  blend. Their slopes differ by the curvature, O(dx / (rmax - r)); a
    #  blend that did not take over the curve's slope would be off by O(1).
    r = [(x, g) for x, g in zip(xs, got) if x > 0]
    k = max(i for i, (x, _) in enumerate(r) if x < rmax - 5 * dx)
    sl = (r[k][1] - r[k - 1][1]) / dx
    sr = (r[k + 2][1] - r[k + 1][1]) / dx
    beyond = [g for x, g in r if x >= rmax]
    return (err, abs(sr - sl) / abs(sl), (max(beyond) - min(beyond)) / scale), None


def inlet_outlet_case(nx, dt, T, twoD=False, corners=False):
    """The film of check_inlet_outlet: a bump of 1.5 um on 5 um, fed through
    a "FreshInlet" at x = 0 and drained through an "Outlet" at x = 1 mm by an
    in-plane gravity of 1e4 m/s^2. twoD: the same, uniform in y (4 cells, y
    periodic). corners: 2-D, nx by nx cells over 1 mm by 1 mm, a round bump
    and the gravity along the diagonal, fed through a FreshInlet at Xmin and
    at Ymin and drained through an Outlet at Xmax and at Ymax, so that every
    kind of open corner (inlet-inlet, inlet-outlet, outlet-outlet) is
    crossed."""
    s = quiet(case("leveling_1d_reg"), periodic=False)
    for sec in ("Initial.SurfaceShape.EllipseBump", "Substrate.EllipseBump"):
        s = drop_section(s, sec)
    s = add_section(s, "Initial.SurfaceShape.EllipseBump", {
        "Order": "1", "CreateType": '"stack"', "Base": "0.5", "Height": "0.15",
        "Center": arr(0.3e-3, 0.3e-3 if corners else 0.0),
        "Width": arr(0.3e-3, 0.3e-3 if corners else 1e30 if twoD else 1.0),
        "SlopeWidth": "0.3"}, "Initial.SurfaceShape")
    g = arr(0.7e4, 0.7e4) if corners else arr(1.0e4, 0.0)
    s = edit_toml(s, {}, {"Grid": {"Nx": str(nx), "Xmin": "0.0", "Xmax": "1.0e-3"},
                          "Boundary.XminBC": {"Type": '"FreshInlet"'},
                          "Boundary.XmaxBC": {"Type": '"Outlet"'},
                          "Physics.HorizontalGravity": {"Enable": "true", "Acceleration": g}})
    if corners:
        s = edit_toml(s, {}, {"Grid": {"Dimension": '"xyh"', "Ny": str(nx),
                                       "Ymin": "0.0", "Ymax": "1.0e-3"},
                              "Boundary.YminBC": {"Type": '"FreshInlet"'},
                              "Boundary.YmaxBC": {"Type": '"Outlet"'}})
    elif twoD:
        s = edit_toml(s, {}, {"Grid": {"Dimension": '"xyh"', "Ny": "4",
                                       "Ymin": "-0.1e-3", "Ymax": "0.1e-3"},
                              "Boundary.YminBC": {"Type": '"Periodic"'},
                              "Boundary.YmaxBC": {"Type": '"Periodic"'}})
    return fixed_steps(s, dt, int(round(T / dt)), T / 4)


def max_balance(d):
    """The largest |VolErr| and |ResinVolErr| over the rows of History.dat."""
    return max_volerr(d), max_volerr(d, "ResinVolErr")


def check_solute_balance(workdir, exe, variant="UTOPIA", nx=100, dt=2.5e-4, T=0.4, twoD=False,
                         corners=False):
    """The film of check_inlet_outlet, drying (E = 1e-7 m/s, Raoult) while
    it flows, so that the concentration rises downstream of the fresh inlet
    and the solute diffuses through the edges as well as flowing through
    them. variant: the concentration scheme (UTOPIA, Koren: a limited scheme,
    the step completed with its limiter settled), "adaptive" (UTOPIA, the
    time step cut back and lengthened by the control: only the committed
    steps count), or "none" (no concentration: the volume alone). Returns
    the largest |VolErr| and |ResinVolErr| (0 for "none") of History.dat:
    what crossed the open edges is counted from the face fluxes each step
    put through them, so the two close to rounding. (They were counted from
    the velocities and the face values of the field after each step,
    integrated by the trapezoidal rule: an error of the order of the scheme,
    VolErr -5.7e-7 and ResinVolErr -6.1e-7 here at 100 cells, falling at
    order 1.8 in dx; found, corrected.)"""
    s = edit_toml(inlet_outlet_case(nx, dt, T, twoD, corners), {}, {
        "Physics.Evaporation": {"Enable": "true", "Coef": "1e-7",
                                "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'}})
    if variant == "none":
        s = edit_toml(s, {}, {"Physics.ConcField": {"Model": '"None"'}})
    elif variant == "adaptive":
        s = edit_toml(s, {}, {"Numerics": {"InitialDt": repr(8 * dt)},
                              "Numerics.TimeStepControl": {"Enable": "true", "KeepSteps": "3",
                                                           "ChangeFactor": "0.75", "Criterion": "1e-4",
                                                           "MaxDtFactor": "1e10", "MinDt": "1e-15"}})
    else:
        s = edit_toml(s, {}, {"Numerics.Convection": {"Concentration": '"%s"' % variant}})
    d = os.path.join(workdir, "solute_balance_%s_%s_n%d"
                     % ("corners" if corners else "2d" if twoD else "1d", variant, nx))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    if variant == "adaptive" and ("dt+" not in log or "dt-" not in log):
        return None, "the time step was not both cut and lengthened: " + log[-200:]
    v, r = max_balance(os.path.join(d, "a"))
    return (v, 0.0 if variant == "none" else r), None


def check_inlet_steps(workdir, exe, nx=200, T=1.2):
    """The film of check_inlet_outlet with a wave on it instead of the bump
    (0.25 um on 5 um, 0.25 mm long, a crest at the inlet), under the time
    step control from a first step of 0.1 us, without the concentration.
    The waves are carried out; the film behind them is the film the inlet
    lets in. Run twice: as by default, and with the Newton iteration started
    from the film of the step before (YUZEN_OPT=-extrap). Returns the larger
    of the spread of the upstream half of the film, max |h - h_1| / h_1 over
    its cells, h_1 the first, over the outputs after the start, and the
    largest difference of the two runs' films at the end, over the film.
    (The iteration started from the film extrapolated from the last two
    steps, whose ghosts held the boundary rows only to rounding, and every
    lengthening of the step carried on what they missed by: the third
    difference across the inlet face, and with it a capillary flux through
    the face, grew with the time; the spread grew to 2e-6 by 1.5 s here, and
    on a film running down a wall, with the step lengthened over four
    decades, the volume let in grew by half. The ghosts of the extrapolated
    film are put back on the boundary rows: at the right-hand sides A was
    assembled with, the inlet was held 6.4e-5 off its own thickness, and the
    two runs differed by that; at the values the film of the step before
    holds, 1e-11.)"""
    s = inlet_outlet_case(nx, 2.5e-4, T)
    s = drop_section(s, "Initial.SurfaceShape.EllipseBump")
    s = add_section(s, "Initial.SurfaceShape.PeriodicWave", {
        "Order": "1", "CreateType": '"stack"', "Base": "0.5", "Amplitude": "0.025",
        "Phase": arr(0.0, 0.0), "Wavelength": arr(0.25e-3, 1.0)}, "Initial.SurfaceShape")
    s = edit_toml(s, {}, {"Physics.ConcField": {"Model": '"None"'},
                          "Numerics": {"InitialDt": "1e-7", "EndTime": repr(T), "MaxSteps": "100000000"},
                          "Numerics.TimeStepControl": {"Enable": "true", "Criterion": "1e-4",
                                                       "MaxDtFactor": "1e10", "MinDt": "1e-15"}})
    finals, spread = [], 0.0
    saved = os.environ.get("YUZEN_OPT")
    for opt in (saved, "-extrap"):
        if opt is None:
            os.environ.pop("YUZEN_OPT", None)
        else:
            os.environ["YUZEN_OPT"] = opt
        d = os.path.join(workdir, "inlet_steps_n%d%s" % (nx, "_noextrap" if opt == "-extrap" else ""))
        rc, log = run(exe, d, "a", s, 900)
        if saved is None:
            os.environ.pop("YUZEN_OPT", None)
        else:
            os.environ["YUZEN_OPT"] = saved
        if rc != 0:
            return None, "run failed: " + log[-400:]
        out = fields(os.path.join(d, "a"), T / 4)
        for t, (f, nx_, ny, nz) in out[1:]:
            hh = f["HH"][1:-1]
            spread = max(spread, max(abs(h - hh[0]) for h in hh[:nx // 2]) / hh[0])
        finals.append(out[-1][1][0]["HH"])
    diff = max(abs(a - b) for a, b in zip(*finals)) / max(finals[0])
    return max(spread, diff), None


def check_inlet_outlet(workdir, exe, nx=100, dt=2.5e-4, T=0.6):
    """A film on an incline, fed through a "FreshInlet" at x = 0 and drained
    through an "Outlet" at x = 1 mm, carries a bump of 1.5 um out of the
    domain (in-plane gravity 1e4 m/s^2, the bump leaves after about 0.3 s).
    Returns (the largest |VolErr| and |ResinVolErr| of History.dat, which
    count what crossed the edges from the face fluxes of each step; how far
    from uniform the film is at T, relative to the bump; how far the
    concentration moved from its uniform 0.5)."""
    s = inlet_outlet_case(nx, dt, T)
    d = os.path.join(workdir, "inlet_outlet_n%d" % nx)
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    volerr, resinerr = max_balance(os.path.join(d, "a"))
    t, (f, nx_, ny, nz) = fields(os.path.join(d, "a"), T / 4)[-1]
    hh = f["HH"][1:-1]
    flat = max(abs(h - 5.0) for h in hh) / 1.5
    conc = max(abs(c - 0.5) for c in f["CC"])
    return (volerr, resinerr, flat, conc), None


def open_balance(runs):
    """The largest |VolErr| or |ResinVolErr| of check_solute_balance over
    the runs (keyword arguments)."""
    worst = 0.0
    for kw in runs:
        v, err = check_solute_balance(W, X, **kw)
        if v is None:
            raise RuntimeError(err)
        worst = max(worst, max(v))
    return worst


def closed_box(twoD, pinned=None, scheme="Koren", g=300.0, spin=200.0, nozzle=False):
    """A closed box: every edge Symmetry, or one Pinning edge (pinned: its
    name) with the film brought down to it by an EdgeBump. An in-plane
    gravity of g m/s^2 toward Xmin (and Ymin in 2-D), the vertical gravity,
    in 2-D a rotation about a point off the center; the capillary pressure.
    nozzle: a nozzle at the center instead of the body forces."""
    s = quiet(case("leveling_2d_reg" if twoD else "leveling_1d_reg"), twoD, periodic=False)
    if pinned:
        for sec in ("Initial.SurfaceShape.EllipseBump", "Substrate.EllipseBump"):
            s = drop_section(s, sec)
        L = 1.0e-3
        s = add_section(s, "Initial.SurfaceShape.EdgeBump", {
            "Order": "1", "CreateType": '"add"', "Base": "0.5", "Height": "1.0",
            "Location": '"%s"' % pinned, "Alpha": "1.0", "InnerLength": repr(0.05 * L),
            "OuterLength": repr(0.15 * L)}, "Initial.SurfaceShape")
    else:
        #  A bump against the walls at Xmin and Ymin: on a film the same at
        #  two opposite walls what a leak takes out at one it puts in at the
        #  other
        s = drop_section(s, "Initial.SurfaceShape.EllipseBump")
        s = add_section(s, "Initial.SurfaceShape.EllipseBump", {
            "Order": "1", "CreateType": '"add"', "Base": "0.0", "Height": "0.7",
            "Center": arr(-0.35e-3, -0.3e-3 if twoD else 0.0),
            "Width": arr(0.7e-3, 0.6e-3 if twoD else 1.0),
            "SlopeWidth": "0.1e-3"}, "Initial.SurfaceShape")
    #  A precursor, so that a Symmetry box has a film everywhere; a thin one
    #  for a pinned edge, where the film has to come down to zero
    s = edit_toml(s, {}, {"Initial.SurfaceShape": {"PrecursorRatio": "0.01" if pinned else "0.3"}})
    edges = {e: '"Symmetry"' for e in ("Xmin", "Xmax", "Ymin", "Ymax")}
    if pinned:
        edges[pinned] = '"Pinning"'
    kv = {"Grid": {"Nx": "24" if twoD else "48"},
          "Physics.VerticalGravity": {"Enable": "true"},
          "Numerics.Convection": {"Height": '"%s"' % scheme, "Concentration": '"%s"' % scheme}}
    if twoD:
        kv["Grid"]["Ny"] = "20"
    for e, t in edges.items():
        kv["Boundary.%sBC" % e] = {"Type": t}
    if nozzle:
        kv["Physics.Source"] = {"Enable": "true", "Radius": "0.1e-3", "InletRate": "1e-5",
                                "TimeConstant": "0.0", "ArmLength": "0.0",
                                "ArmCenter": arr(0.1e-3, 0.0), "RotationRate": "0.0",
                                "StartAngle": "0.0", "RampTime": "0.0", "PlateauTime": "1e10",
                                "SubRegions": "4"}
    else:
        kv["Physics.HorizontalGravity"] = {"Enable": "true",
                                           "Acceleration": arr(-g, -0.6 * g if twoD else 0.0)}
        #  In 1-D too: the liquid it flings sideways, into the y that is
        #  not solved for, is counted in OutflowedVol (and its solute in
        #  OutflowedResin), so the box balances to rounding all the same
        if spin:
            kv["Physics.Centrifugal"] = {"Enable": "true", "RotationRate": repr(spin),
                                         "RotationAxis": arr(-0.2e-3, 0.1e-3)}
    return edit_toml(s, {}, kv)


def check_nozzle_area(workdir, exe, dt=1e-3, steps=5):
    """A fixed 2-D nozzle of radius R = 0.12 mm in a closed box, its area
    found from 20 x 20 points a cell, on cells of 25 x 31 um, of 17 x 188 um
    (11 times longer in y) and of 250 x 12.5 um: what it supplied over the
    run must be InletRate pi R^2 t, whatever the shape of the cells. Returns
    the largest |supplied / (InletRate pi R^2 t) - 1|. (The cells the nozzle
    covers were found by a test on the distance of their centers from it,
    R + 2 min(dx, dy), which cells longer than 3.9 times their width
    overreach: 19 % of the nozzle was left out on the second grid.)"""
    R, rate = 0.12e-3, 1e-5
    worst = 0.0
    for nx, ny in ((40, 24), (60, 4), (4, 60)):
        s = closed_box(True, nozzle=True)
        s = edit_toml(s, {}, {"Grid": {"Nx": str(nx), "Ny": str(ny), "Xmin": "-0.5e-3", "Xmax": "0.5e-3",
                                       "Ymin": "-0.3e-3", "Ymax": "0.45e-3"},
                              "Physics.Source": {"Radius": repr(R), "InletRate": repr(rate),
                                                 "ArmCenter": arr(0.1e-3, -0.05e-3), "SubRegions": "20"}})
        s = fixed_steps(s, dt, steps, dt * steps)
        d = os.path.join(workdir, "nozzle_area_%dx%d" % (nx, ny))
        rc, log = run(exe, d, "a", s, 900)
        if rc != 0:
            return None, "run failed: " + log[-400:]
        hist = [l.split("\t") for l in open(os.path.join(d, "a", "History.dat"), encoding="utf-8")]
        cols = [c.split("[")[0].strip() for c in hist[0]]
        t, sup = float(hist[-1][cols.index("Time")]), float(hist[-1][cols.index("SuppliedVol")])
        worst = max(worst, abs(sup / (rate * math.pi * R * R * t) - 1.0))
    return worst, None


def max_volerr(d, col="VolErr"):
    hist = [l.split("\t") for l in open(os.path.join(d, "History.dat"), encoding="utf-8")]
    k = [c.split("[")[0].strip() for c in hist[0]].index(col)
    return max(abs(float(r[k])) for r in hist[1:])


def cz_box(s):
    """A case made ConcZ: 6 layers, and no convection scheme for the film
    height (the film-height equation of ConcZ takes none)."""
    s = edit_toml(s, {}, {"Physics.ConcField": {"Model": '"CZ"'}, "Grid": {"Nz": "6"}})
    out, cur = [], None
    for l in s.split("\n"):
        st = l.strip()
        if st.startswith("[") and st.endswith("]"):
            cur = st[1:-1]
        if cur == "Numerics.Convection" and st.startswith("Height"):
            continue
        out.append(l)
    return "\n".join(out)


def check_spin_balance(workdir, exe, dt=2e-3, steps=50):
    """A 1-D closed box spinning about an axis off its center (closed_box,
    every edge Symmetry, or pinned at Xmin): the liquid the centrifugal term
    flings sideways, into the y that is not solved for, is counted in
    OutflowedVol and its solute in OutflowedResin, so |VolErr| and
    |ResinVolErr| are at rounding -- well-mixed with a fixed and with an
    adaptive dt, ConcZ without and with evaporation (which stratifies c).
    Without the count VolErr is the volume flung off: -0.12 of the volume
    over the 0.1 s of the well-mixed box at 3000 rad/s."""
    worst = 0.0
    runs = []
    for pinned in (None, "Xmin"):
        runs.append(("wm_%s" % (pinned or "sym"), fixed_steps(closed_box(False, pinned, spin=3000.0),
                                                              dt, steps, dt * steps / 2), True))
    a = fixed_steps(closed_box(False, spin=3000.0), dt, steps, dt * steps / 2)
    a = edit_toml(a, {}, {"Numerics.TimeStepControl": {"Enable": "true", "KeepSteps": "3",
                                                        "ChangeFactor": "0.75", "Criterion": "1e-2",
                                                        "MaxDtFactor": "1e10", "MinDt": "1e-15"}})
    runs.append(("wm_adapt", a, True))
    for evap in (False, True):
        c = cz_box(closed_box(False, spin=3000.0))
        c = edit_toml(c, {}, {"Physics.Evaporation": {
            "Enable": "true" if evap else "false", "Coef": "2e-5",
            "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'}})
        runs.append(("cz_%s" % ("evap" if evap else "closed"), fixed_steps(c, 1e-3, 40, 2e-2), True))
    for tag, src, solute in runs:
        d = os.path.join(workdir, "spin_balance_%s" % tag)
        rc, log = run(exe, d, "a", src, 900)
        if rc != 0:
            return None, "run failed: " + log[-400:]
        if max_volerr(os.path.join(d, "a"), "OutflowedVol") <= 0:
            return None, "%s: nothing was flung off" % tag
        worst = max(worst, max_volerr(os.path.join(d, "a")))
        if solute:
            worst = max(worst, max_volerr(os.path.join(d, "a"), "ResinVolErr"))
    return worst, None


ARM_W, ARM_R0, ARM_PHI = 2000.0, 0.03, 0.7    # rad/s, m, rad (2-D)


def arm_flat(twoD, extra, nx=10, r0=ARM_R0):
    """A flat film of h0 = 5 um, periodic, spinning with the arm frozen at
    r0 (Physics.Centrifugal.Arm; in 2-D along ARM_PHI)."""
    cf = {"Enable": "true", "RotationRate": repr(ARM_W), "Arm": repr(r0)}
    if twoD:
        cf["ArmDirection"] = repr(ARM_PHI)
        s = quiet(case("leveling_2d_reg"), twoD=True)
        s = wave_film(s, 0.5, 0.0, 1.0, 1.0)
        s = edit_toml(s, {}, dict({"Grid": {"Nx": str(nx), "Ny": str(nx - 2)}}, **extra))
    else:
        s = flat(case("leveling_1d_reg"), extra, nx=nx)
    return edit_toml(s, {}, {"Physics.Centrifugal": cf})


def spin_arm_ode(T, E0=0.0, c0=0.5, mr=20.0, mue=0.0, c0m=0.5, n=20000):
    """The uniform film of the frozen-arm model by RK4 in n steps:
    h' = -2 rho w^2 h^3 / (3 mu(c)) - E0 (1 - chi(c)), c' = c E0 (1 - chi(c)) / h
    (the spin-off sink takes the liquid at the film's c, so only the
    evaporation moves c). Returns (h/h0, c) at T."""
    def rhs(y):
        h, c = y
        mu = MU * math.exp(mue * (c - c0m))
        chi = (c / mr) / (c / mr + (1.0 - c))
        e = E0 * (1.0 - chi) / H0
        return (-2.0 * RHO * ARM_W ** 2 * (h * H0) ** 3 / (3.0 * mu) / H0 - e, c * e / h)
    y, dt = (1.0, c0), T / n
    for _ in range(n):
        k1 = rhs(y)
        k2 = rhs(tuple(a + 0.5 * dt * b for a, b in zip(y, k1)))
        k3 = rhs(tuple(a + 0.5 * dt * b for a, b in zip(y, k2)))
        k4_ = rhs(tuple(a + dt * b for a, b in zip(y, k3)))
        y = tuple(a + dt * (b1 + 2 * b2 + 2 * b3 + b4) / 6.0 for a, b1, b2, b3, b4 in zip(y, k1, k2, k3, k4_))
    return y


def check_spin_arm(workdir, exe, dt=1e-2, steps=30, twoD=False, evap=False, cz=False):
    """A uniform periodic film spinning with the arm frozen (Physics.
    Centrifugal.Arm): the body force moves nothing, and the spin-off sink
    thins it as h0 / sqrt(1 + 4 rho w^2 h0^2 t / 3mu) (Emslie, Bonner and
    Peck); with evap, Raoult drying and mu(c) as well, against spin_arm_ode.
    The largest error over the cells and the outputs, relative to the change
    of h (and of c); in 2-D the arm along ARM_PHI. cz: the same with the
    ConcZ model (its column loses the spin-off with its own profile; the
    concentration, through the film, then follows the solute's balance)."""
    extra = {}
    mue = 0.0
    if evap:
        E0, mue = 5e-6, 3.0
        extra = {"Physics.Evaporation": {"Enable": "true", "Coef": repr(E0),
                                         "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'},
                 "Fluid.Viscosity": {"Exponent": repr(mue), "BaseConc": "0.5"},
                 "Fluid.Diffusivity": {"BaseValue": "1e-6", "Exponent": "0.0"}}
    #  (ConcZ takes the body forces explicitly and centered: on the patch
    #  at ARM_R0 their Courant number rho w^2 r0 h^2 dt/(mu dx) is 3 to 6,
    #  where it amplifies the rounding of 2-D into a growing wave. The
    #  spin-off does not depend on r0, so ConcZ takes a patch at 1 mm,
    #  where that number is below 0.1.)
    s = arm_flat(twoD, extra, r0=1.0e-3 if cz else ARM_R0)
    if cz:
        s = cz_box(s)
    interval = dt * steps / 3
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "spin_arm_%s%s%s_%g" % ("2d" if twoD else "1d", "_evap" if evap else "",
                                                      "_cz" if cz else "", dt))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    worst = 0.0
    for t, (f, nx, ny, nz) in fields(os.path.join(d, "a"), interval):
        if t == 0:
            continue
        if evap:
            hr, cr = spin_arm_ode(t, E0=5e-6, mue=mue)
        else:
            hr, cr = 1.0 / math.sqrt(1.0 + 4.0 * RHO * ARM_W ** 2 * H0 * H0 * t / (3.0 * MU)), 0.5
        for k in range(len(f["HH"])):
            if f["HH"][k] <= 0:
                continue                # ghost cells of the 2-D output, if any
            worst = max(worst, abs(f["HH"][k] * 1e-6 / H0 - hr) / (1.0 - hr))
            if evap:
                worst = max(worst, abs(f["CC"][k] - cr) / (cr - 0.5))
    return worst, None


SCHED_T, SCHED_W = [0.0, 0.1, 0.25, 0.3], [0.0, 2000.0, 2000.0, 800.0]   # s, rad/s


def sched_w(t):
    """w(t) of SCHED_T, SCHED_W (piecewise linear, last rate after)."""
    for k in range(len(SCHED_T) - 1):
        a, b = SCHED_T[k], SCHED_T[k + 1]
        if t < b:
            return SCHED_W[k] + (SCHED_W[k + 1] - SCHED_W[k]) * (t - a) / (b - a)
    return SCHED_W[-1]


def sched_w2_int(t):
    """int_0^t w^2 dt' of the schedule, exactly (a cubic on each ramp)."""
    s = 0.0
    for k in range(len(SCHED_T) - 1):
        a, b = SCHED_T[k], SCHED_T[k + 1]
        if t <= a:
            return s
        e = min(t, b)
        wa, wb = SCHED_W[k], SCHED_W[k + 1]
        sl = (wb - wa) / (b - a)
        if sl == 0:
            s += wa * wa * (e - a)
        else:
            s += ((wa + sl * (e - a)) ** 3 - wa ** 3) / (3 * sl)
    return s + SCHED_W[-1] ** 2 * max(0.0, t - SCHED_T[-1])


def with_schedule(s):
    """The case with [Physics.Centrifugal.Schedule] SCHED_T, SCHED_W."""
    s = edit_toml(s, {}, {"Physics.Centrifugal": {"RotationRate": "0.0"}})
    return s.rstrip("\n") + "\n\n[Physics.Centrifugal.Schedule]\nTimes = %s\nRates = %s\n" % (
        arr(*SCHED_T), arr(*SCHED_W))


def sched_ode(T, E0=0.0, c0=0.5, mr=20.0, mue=0.0, c0m=0.5, n=20000):
    """spin_arm_ode with the rate of the schedule."""
    def rhs(t, y):
        h, c = y
        mu = MU * math.exp(mue * (c - c0m))
        chi = (c / mr) / (c / mr + (1.0 - c))
        e = E0 * (1.0 - chi) / H0
        return (-2.0 * RHO * sched_w(t) ** 2 * (h * H0) ** 3 / (3.0 * mu) / H0 - e, c * e / h)
    y, dt, t = (1.0, c0), T / n, 0.0
    for _ in range(n):
        k1 = rhs(t, y)
        k2 = rhs(t + dt / 2, tuple(a + 0.5 * dt * b for a, b in zip(y, k1)))
        k3 = rhs(t + dt / 2, tuple(a + 0.5 * dt * b for a, b in zip(y, k2)))
        k4_ = rhs(t + dt, tuple(a + dt * b for a, b in zip(y, k3)))
        y = tuple(a + dt * (b1 + 2 * b2 + 2 * b3 + b4) / 6.0 for a, b1, b2, b3, b4 in zip(y, k1, k2, k3, k4_))
        t += dt
    return y


def check_spin_sched(workdir, exe, dt=1e-2, steps=40, twoD=False, evap=False, cz=False):
    """check_spin_arm with the rate following SCHED_T, SCHED_W (up from rest
    in 0.1 s, held, down): 1/h^2 = 1/h0^2 + (4 rho/(3 mu)) int w^2 dt for
    the film alone; with evap against sched_ode. On a uniform film the
    Euler force (2-D) moves nothing. cz: with ConcZ (the patch at 1 mm, see
    check_spin_arm)."""
    extra, mue = {}, 0.0
    if evap:
        E0, mue = 5e-6, 3.0
        extra = {"Physics.Evaporation": {"Enable": "true", "Coef": repr(E0),
                                         "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'},
                 "Fluid.Viscosity": {"Exponent": repr(mue), "BaseConc": "0.5"},
                 "Fluid.Diffusivity": {"BaseValue": "1e-6", "Exponent": "0.0"}}
    s = arm_flat(twoD, extra, r0=1.0e-3 if cz else ARM_R0)
    if cz:
        s = cz_box(s)
    s = with_schedule(s)
    interval = dt * steps / 4
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "spin_sched_%s%s%s_%g" % ("2d" if twoD else "1d", "_evap" if evap else "",
                                                        "_cz" if cz else "", dt))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    worst = 0.0
    for t, (f, nx, ny, nz) in fields(os.path.join(d, "a"), interval):
        if t == 0:
            continue
        if evap:
            hr, cr = sched_ode(t, E0=5e-6, mue=mue)
        else:
            hr, cr = 1.0 / math.sqrt(1.0 + 4.0 * RHO * H0 * H0 * sched_w2_int(t) / (3.0 * MU)), 0.5
        for k in range(len(f["HH"])):
            worst = max(worst, abs(f["HH"][k] * 1e-6 / H0 - hr) / (1.0 - hr))
            if evap:
                worst = max(worst, abs(f["CC"][k] - cr) / (cr - 0.5))
    return worst, None


def ekman_phi(x):
    """phi(k) = 3 (k - tanh k)/k^3 at k = (1 + i) x (CoriolisProfile.h): its
    series below x = 0.02, where the closed form cancels, the closed form
    above."""
    z = (1 + 1j) * x
    if x < 0.02:
        z2 = z * z
        return 1 - 2 / 5 * z2 + 17 / 105 * z2 ** 2 - 62 / 945 * z2 ** 3 + 1382 / 51975 * z2 ** 4
    return 3 * (z - cmath.tanh(z)) / z ** 3


COR_MU, COR_H = 1e-3, 3.2e-4        # water; TotalHeight (the film h0 = 160 um)
COR_W = 100.0                       # rad/s: h0/delta = 1.6 at the start
COR_T, COR_R = [0.0, 1e-3, 2.5e-3, 3.5e-3], [0.0, 100.0, 100.0, -60.0]   # up, hold, reversed


def cor_ode(T, h0, sched, n=20000, plain=False):
    """The uniform film of the frozen arm with the Coriolis factors, by RK4:
    h' = -(2 rho/(3 mu)) h^3 [w^2 Re phi + sign(w) w' Im phi] (x = h/delta,
    delta = sqrt(mu/(rho |w|))), the spin-off sink of the centrifugal force
    and of the Euler force turned outwards. Returns h/h0 at T."""
    def rate(t):
        if not sched:
            return COR_W, 0.0
        for k in range(len(COR_T) - 1):
            a, b = COR_T[k], COR_T[k + 1]
            if t < b:
                sl = (COR_R[k + 1] - COR_R[k]) / (b - a)
                return COR_R[k] + sl * (t - a), sl
        return COR_R[-1], 0.0
    def rhs(t, h):
        w, dw = rate(t)
        x = h * h0 * math.sqrt(RHO * abs(w) / COR_MU)
        f = 1.0 + 0j if plain else ekman_phi(x)
        sg = -1.0 if w < 0 else 1.0
        return -2.0 * RHO * (h * h0) ** 3 * (w * w * f.real + sg * dw * f.imag) / (3.0 * COR_MU) / h0
    y, dt, t = 1.0, T / n, 0.0
    for _ in range(n):
        k1 = rhs(t, y)
        k2 = rhs(t + dt / 2, y + 0.5 * dt * k1)
        k3 = rhs(t + dt / 2, y + 0.5 * dt * k2)
        k4_ = rhs(t + dt, y + dt * k3)
        y += dt * (k1 + 2 * k2 + 2 * k3 + k4_) / 6.0
        t += dt
    return y


def check_spin_cor(workdir, exe, dt=1e-4, steps=40, sched=False, ctrl=False):
    """A uniform periodic water film of 160 um, the arm frozen, with the
    Coriolis factors (Physics.Centrifugal.Coriolis): the spin-off sink
    carries Re phi of h/delta (the film is 1.6 Ekman depths at the start),
    and with a schedule (up from rest, held, reversed through rest) the
    Euler force turned outwards by Im phi. Against cor_ode; with ctrl the
    Coriolis factors are left out of the reference (it must then fail)."""
    s = arm_flat(False, {"Fluid.Viscosity": {"BaseValue": repr(COR_MU), "Exponent": "0.0"},
                         "Initial.SurfaceShape": {"TotalHeight": repr(COR_H)}})
    s = edit_toml(s, {}, {"Physics.Centrifugal": {"Coriolis": "true", "RotationRate": repr(COR_W)}})
    if sched:
        s = edit_toml(s, {}, {"Physics.Centrifugal": {"RotationRate": "0.0"}})
        s = s.rstrip("\n") + "\n\n[Physics.Centrifugal.Schedule]\nTimes = %s\nRates = %s\n" % (
            arr(*COR_T), arr(*COR_R))
    interval = dt * steps / 4
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "spin_cor_%s_%g" % ("sched" if sched else "const", dt))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    h0 = 0.5 * COR_H
    worst, change = 0.0, 0.0
    for t, (f, nx, ny, nz) in fields(os.path.join(d, "a"), interval):
        if t == 0:
            continue
        hr = cor_ode(t, h0, sched, plain=ctrl)
        change = max(change, abs(1.0 - hr))
        for k in range(len(f["HH"])):
            worst = max(worst, abs(f["HH"][k] * 1e-6 / h0 - hr))
    #  relative to the largest change of h (the film thickens and thins
    #  again under the schedule)
    return worst / change, None


def check_cor_hdelta(workdir, exe):
    """The column maxHdelta of History.dat on the runs of check_spin_cor
    (constant rate, dt 1e-4; a uniform film of 1.6 Ekman depths) and of
    check_spin_cor_radial (100 cells; a film thickest under the nozzle, past
    one Ekman depth there): against h/delta of the film, h from maxH of the
    same rows and delta = sqrt(mu/(rho w)), and the passing of 1 reported in
    Warnings.txt. Returns the largest relative difference, or inf without
    the warning or the column."""
    v, err = check_spin_cor(workdir, exe, dt=1e-4, steps=40)
    if v is None:
        return None, err
    v, err = check_spin_cor_radial(workdir, exe, nx=100)
    if v is None:
        return None, err
    delta = math.sqrt(COR_MU / (RHO * COR_W))
    worst = 0.0
    #  the uniform film, and the radial film, thickest under the nozzle and
    #  thinning outward (where maxH and minH differ)
    for run in ("spin_cor_const_0.0001", "spin_cor_radial_100_1"):
        d = os.path.join(workdir, run, "a")
        with open(os.path.join(d, "History.dat")) as f:
            head = f.readline().split("\t")
            rows = [list(map(float, l.split())) for l in f if l.strip()]
        if not head[-1].startswith("maxHdelta"):
            return float("inf"), None
        imax = [i for i, c in enumerate(head) if c.startswith("maxH ")][0]
        worst = max([worst] + [abs(r[-1] / (r[imax] / delta) - 1.0) for r in rows])
        if "thicker than the Ekman depth" not in open(os.path.join(d, "Warnings.txt")).read():
            return float("inf"), None
    return worst, None


RAD_R, RAD_L, RAD_S = 1e-3, 5e-3, 4.5e-3    # nozzle radius, domain, supply (m, m, m/s)
_RADIAL_RUNS = {}       # the runs of the radial checks, by directory (each check reads one run twice)


def radial_ref(r, cor):
    """The steady film of the axisymmetric spin with a supply S over r < R
    and no capillary pressure: r q = S min(r, R)^2 / 2 with the radial flux
    q = rho w^2 r h^3 Re phi(h/delta) / (3 mu) (Re phi = 1 without the
    Coriolis factors), solved for h by bisection on the branch below the
    largest flux (x = h/delta < 1.57)."""
    phi = RAD_S * min(r, RAD_R) ** 2 / 2
    k = math.sqrt(RHO * COR_W / COR_MU)
    def F(h):
        f = ekman_phi(h * k).real if cor else 1.0
        return RHO * COR_W ** 2 * r * r * h ** 3 * f / (3 * COR_MU) - phi
    a, b = 1e-9, (1.57 / k if cor else 1e-2)
    for _ in range(200):
        m = 0.5 * (a + b)
        if F(m) > 0:
            b = m
        else:
            a = m
    return 0.5 * (a + b)


def check_spin_cor_radial(workdir, exe, nx=100, cor=True, ref=None, dt=2e-3, steps=1500):
    """The 1-D strip from the axis (Symmetry) to an Outlet at 5 mm, spinning
    at COR_W with the Coriolis factors, a supply S over r < 1 mm and no
    capillary pressure, run to the steady state. The strip's sideways
    outflow is the q/r of the axisymmetric divergence, so the steady film
    is radial_ref. Returns (largest relative error under the nozzle, where
    the film is uniform and the scheme exact, and beyond 1.5 R). ref: the
    reference with (True) or without (False) the Coriolis factors; cor by
    default."""
    s = quiet(case("nozzle_1d_fixed"), periodic=False)
    s = wave_film(s, 1.0, 0.0, 1.0)
    s = edit_toml(s, {}, {
        "Grid": {"Xmin": "0.0", "Xmax": repr(RAD_L), "Nx": str(nx)},
        "Substrate": {"TotalHeight": "0.0"},
        "Initial.SurfaceShape": {"TotalHeight": "1e-4"},
        "Physics.LaplacePressure": {"Enable": "false"},
        "Physics.ConcField": {"Model": '"None"'},
        "Fluid.Viscosity": {"BaseValue": repr(COR_MU), "Exponent": "0.0"},
        "Physics.Centrifugal": {"Enable": "true", "RotationRate": repr(COR_W),
                                "RotationAxis": arr(0.0, 0.0), "Coriolis": "true" if cor else "false"},
        "Physics.Source": {"Radius": repr(RAD_R), "InletRate": repr(RAD_S), "ArmLength": "0.0",
                           "ArmCenter": arr(0.0, 0.0), "TimeConstant": "1e-3", "SubRegions": "1"},
        "Boundary.XminBC": {"Type": '"Symmetry"'}, "Boundary.XmaxBC": {"Type": '"Outlet"'}})
    s = fixed_steps(s, dt, steps, dt * steps)
    d = os.path.join(workdir, "spin_cor_radial_%d_%d" % (nx, cor))
    if d not in _RADIAL_RUNS:
        rc, log = run(exe, d, "a", s, 900)
        if rc != 0:
            return None, "run failed: " + log[-400:]
        _RADIAL_RUNS[d] = fields(os.path.join(d, "a"), dt * steps)[-1]
    t, (f, n, _, _) = _RADIAL_RUNS[d]
    rf = cor if ref is None else ref
    inner, outer = 0.0, 0.0
    for i in range(n):
        r = (i + 0.5) * RAD_L / nx
        hr = radial_ref(r, rf)
        e = abs(f["HH"][i] * 1e-6 - hr) / hr
        if r < RAD_R:
            inner = max(inner, e)
        elif r > 1.5 * RAD_R:
            outer = max(outer, e)
    return (inner, outer), None


def check_spin_cor_radial_2d(workdir, exe, nx=40, cor=True, ref=None, dt=2e-3, steps=1000):
    """check_spin_cor_radial in 2-D: the square [-L, L]^2 about the axis,
    Outlet on every edge, the nozzle at the centre (SubRegions 10 for the
    cells its edge cuts). With the Coriolis factors the film also flows
    round the axis (the centrifugal force turned by Im phi, and the
    capillary-free potential terms across their gradient), a flux whose
    divergence vanishes. Returns (largest relative error under the nozzle,
    r < R - 2 dx, where the film is uniform and the scheme exact, and
    between 1.5 R and 0.8 L)."""
    s = quiet(case("nozzle_1d_fixed"), periodic=False)
    s = wave_film(s, 1.0, 0.0, 1.0)
    s = edit_toml(s, {}, {
        "Grid": {"Dimension": '"xyh"', "Xmin": repr(-RAD_L), "Xmax": repr(RAD_L), "Nx": str(nx),
                 "Ymin": repr(-RAD_L), "Ymax": repr(RAD_L), "Ny": str(nx)},
        "Substrate": {"TotalHeight": "0.0"},
        "Initial.SurfaceShape": {"TotalHeight": "1e-4"},
        "Physics.LaplacePressure": {"Enable": "false"},
        "Physics.ConcField": {"Model": '"None"'},
        "Fluid.Viscosity": {"BaseValue": repr(COR_MU), "Exponent": "0.0"},
        "Physics.Centrifugal": {"Enable": "true", "RotationRate": repr(COR_W),
                                "RotationAxis": arr(0.0, 0.0), "Coriolis": "true" if cor else "false"},
        "Physics.Source": {"Radius": repr(RAD_R), "InletRate": repr(RAD_S), "ArmLength": "0.0",
                           "ArmCenter": arr(0.0, 0.0), "TimeConstant": "1e-3", "SubRegions": "10"},
        "Boundary.XminBC": {"Type": '"Outlet"'}, "Boundary.XmaxBC": {"Type": '"Outlet"'},
        "Boundary.YminBC": {"Type": '"Outlet"'}, "Boundary.YmaxBC": {"Type": '"Outlet"'}})
    s = fixed_steps(s, dt, steps, dt * steps)
    d = os.path.join(workdir, "spin_cor_radial2d_%d_%d" % (nx, cor))
    if d not in _RADIAL_RUNS:
        rc, log = run(exe, d, "a", s, 1800)
        if rc != 0:
            return None, "run failed: " + log[-400:]
        _RADIAL_RUNS[d] = fields(os.path.join(d, "a"), dt * steps)[-1]
    t, (f, n, ny, _) = _RADIAL_RUNS[d]
    rf = cor if ref is None else ref
    dx = 2 * RAD_L / nx
    inner, outer = 0.0, 0.0
    for k in range(len(f["HH"])):
        x, y = f["xx"][k] * 1e-3, f["yy"][k] * 1e-3
        if abs(x) > RAD_L or abs(y) > RAD_L:
            continue                    # ghost cells, if written
        r = math.hypot(x, y)
        hr = radial_ref(max(r, 1e-12), rf)
        e = abs(f["HH"][k] * 1e-6 - hr) / hr
        if r < RAD_R - 2 * dx:
            inner = max(inner, e)
        elif 1.5 * RAD_R < r < 0.8 * RAD_L:
            outer = max(outer, e)
    return (inner, outer), None


def _gl(n):
    """Gauss-Legendre nodes and weights on [0, 1]."""
    xs, ws = [], []
    for i in range(n):
        z = math.cos(math.pi * (i + 0.75) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, 0.0
            for j in range(1, n + 1):
                p0, p1 = ((2 * j - 1) * z * p0 - (j - 1) * p1) / j, p0
            dp = n * (z * p0 - p1) / (z * z - 1)
            dz = p0 / dp
            z -= dz
            if abs(dz) < 1e-16:
                break
        xs.append(0.5 * (1 - z))
        ws.append(1.0 / ((1 - z * z) * dp * dp))
    return xs, ws


_GL8 = _gl(8)
RHEO = {"Ellis": {"HalfStress": 300.0, "Alpha": 2.5},
        "Carreau": {"TimeConstant": 1e-3, "PowerIndex": 0.5, "InfiniteViscosity": 0.0}}


def shear_rate(tau, model, mu0=MU):
    """gdot(tau) and dgdot/dtau of the generalized Newtonian liquid (tau >= 0),
    written here on their own: Ellis explicitly, Carreau by bisection."""
    p = RHEO[model]
    if model == "Ellis":
        r = (tau / p["HalfStress"]) ** (p["Alpha"] - 1)
        return tau / mu0 * (1 + r), (1 + p["Alpha"] * r) / mu0
    lam, n, mi = p["TimeConstant"], p["PowerIndex"], p["InfiniteViscosity"]
    mu = lambda g: mi + (mu0 - mi) * (1 + (lam * g) ** 2) ** ((n - 1) / 2)
    dmu = lambda g: (mu0 - mi) * (n - 1) * lam * lam * g * (1 + (lam * g) ** 2) ** ((n - 3) / 2)
    if tau <= 0:
        return 0.0, 1.0 / mu0
    lo, hi = 0.0, tau / mu0
    while mu(hi) * hi < tau:
        lo, hi = hi, 2 * hi
    g = 0.5 * (lo + hi)
    for _ in range(100):                # Newton, kept in the bracket
        r = mu(g) * g - tau
        if r < 0:
            lo = g
        else:
            hi = g
        gn = g - r / (mu(g) + g * dmu(g))
        if not lo < gn < hi:
            gn = 0.5 * (lo + hi)
        if abs(gn - g) <= 1e-15 * g:
            g = gn
            break
        g = gn
    return g, 1.0 / (mu(g) + g * dmu(g))


def rheo_flux(G, h, model, panels=40):
    """q = int_0^h z gdot(G z) dz and dq/dG = int_0^h z^2 gdot'(G z) dz."""
    q = dq = 0.0
    xs, ws = _GL8
    for k in range(panels):
        a, b = h * k / panels, h * (k + 1) / panels
        for x, w in zip(xs, ws):
            z = a + (b - a) * x
            g, dg = shear_rate(G * z, model)
            q += w * (b - a) * z * g
            dq += w * (b - a) * z * z * dg
    return q, dq


_RHEO_ODE = {}


def rheo_arm_ode(T, model, n=400):
    """The uniform film on the frozen arm with a generalized Newtonian
    viscosity: h' = -(q/r0 + rho w^2 dq/dG), G = rho w^2 r0 (the
    axisymmetric divergence (1/r) d(r q)/dr at r0 of a uniform film). Ellis:
    h' = -(2 rho w^2 h^3/3mu0)[1 + 3(alpha + 1)/(2(alpha + 2)) (tau_w/tau_1/2)^(alpha-1)],
    tau_w = rho w^2 r0 h. Returns h/h0 at T, by RK4."""
    key = (T, model)
    if key in _RHEO_ODE:
        return _RHEO_ODE[key]
    G = RHO * ARM_W ** 2 * ARM_R0
    def rhs(h):
        q, dq = rheo_flux(G, h, model, panels=12)
        return -(q / ARM_R0 + RHO * ARM_W ** 2 * dq)
    h, dt = H0, T / n
    for _ in range(n):
        k1 = rhs(h); k2 = rhs(h + 0.5 * dt * k1); k3 = rhs(h + 0.5 * dt * k2); k4_ = rhs(h + dt * k3)
        h += dt * (k1 + 2 * k2 + 2 * k3 + k4_) / 6
    _RHEO_ODE[key] = h / H0
    return h / H0


def rheo_sched_rate(h, w, dw, model, panels=12):
    """-h' of the uniform film on the frozen arm under a changing rate: the
    forcing G = rho r0 (w^2, -dw/dt) (centrifugal, Euler), the flux
    q = K2(|G|) G with K2 = int_0^h z^2 phi(|G| z) dz, phi = gdot/tau, and
    -h' = q_r/r0 + (dq_r/dG) . dG/dr, dG/dr = rho (w^2, -dw/dt)."""
    Gr, Gt = RHO * ARM_R0 * w * w, -RHO * ARM_R0 * dw
    Gm = math.hypot(Gr, Gt)
    K2 = dK2 = 0.0
    xs, ws = _GL8
    for k in range(panels):
        a, b = h * k / panels, h * (k + 1) / panels
        for x, wq in zip(xs, ws):
            z = a + (b - a) * x
            tau = Gm * z
            g, dg = shear_rate(tau, model)
            phi = g / tau if tau > 0 else dg
            dphi = (dg * tau - g) / (tau * tau) if tau > 0 else 0.0
            K2 += wq * (b - a) * z * z * phi
            dK2 += wq * (b - a) * z ** 3 * dphi
    dr, dt_ = RHO * w * w, -RHO * dw
    qr_r0 = K2 * Gr / ARM_R0
    if Gm == 0:
        return qr_r0 + K2 * dr
    return qr_r0 + (K2 + Gr * Gr * dK2 / Gm) * dr + (Gr * Gt * dK2 / Gm) * dt_


def rheo_sched_ode(T, model, n=400):
    """rheo_arm_ode with the rate of SCHED_T, SCHED_W (the Euler force across
    the arm adds to the stress the viscosity feels). RK4 in n steps per
    interval of the schedule, so that no step straddles a change of slope."""
    key = ("s", T, model)
    if key in _RHEO_ODE:
        return _RHEO_ODE[key]
    h, t = H0, 0.0
    cuts = [c for c in SCHED_T if 0 < c < T] + [T]
    for c in cuts:
        m = max(1, int(round(n * (c - t) / T)))
        dt = (c - t) / m
        for _ in range(m):
            def rhs(tt, hh):
                for k in range(len(SCHED_T) - 1):
                    if tt < SCHED_T[k + 1] or k == len(SCHED_T) - 2:
                        a, b = SCHED_T[k], SCHED_T[k + 1]
                        break
                sl = (SCHED_W[k + 1] - SCHED_W[k]) / (b - a) if tt < SCHED_T[-1] else 0.0
                return -rheo_sched_rate(hh, sched_w(tt), sl, model)
            tm = t + 0.5 * dt
            k1 = rhs(t + 1e-12 * dt, h); k2 = rhs(tm, h + 0.5 * dt * k1)
            k3 = rhs(tm, h + 0.5 * dt * k2); k4_ = rhs(t + dt * (1 - 1e-12), h + dt * k3)
            h += dt * (k1 + 2 * k2 + 2 * k3 + k4_) / 6
            t += dt
    _RHEO_ODE[key] = h / H0
    return h / H0


def check_spin_rheo_sched(workdir, exe, model, dt=1e-2, steps=40, twoD=False):
    """check_spin_rheo under the schedule SCHED_T, SCHED_W (up from rest,
    held, down): the Euler force across the arm stresses the film as well."""
    rh = dict({"Model": '"%s"' % model}, **{k: repr(v) for k, v in RHEO[model].items()})
    s = with_schedule(arm_flat(twoD, {"Fluid.Rheology": rh}))
    interval = dt * steps / 4
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "spin_rheo_sched_%s_%s_%g" % (model, "2d" if twoD else "1d", dt))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    worst = 0.0
    for t, (f, nx, ny, nz) in fields(os.path.join(d, "a"), interval):
        if t == 0:
            continue
        hr = rheo_sched_ode(t, model)
        for k in range(len(f["HH"])):
            if f["HH"][k] <= 0:
                continue
            worst = max(worst, abs(f["HH"][k] * 1e-6 / H0 - hr) / (1.0 - hr))
    return worst, None


def check_spin_rheo(workdir, exe, model, dt=1e-2, steps=30, twoD=False, ctrl=False):
    """A uniform periodic film spinning on the frozen arm with the
    generalized Newtonian viscosity of RHEO[model] ([Fluid.Rheology]): the
    wall stress rho w^2 r0 h is 600 Pa at the start, twice the Ellis
    tau_1/2, and the Carreau lambda gdot about 6. Against rheo_arm_ode; with
    ctrl, against the Newtonian thinning (it must miss)."""
    rh = dict({"Model": '"%s"' % model}, **{k: repr(v) for k, v in RHEO[model].items()})
    s = arm_flat(twoD, {"Fluid.Rheology": rh})
    interval = dt * steps / 3
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "spin_rheo_%s_%s_%g" % (model, "2d" if twoD else "1d", dt))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    worst = 0.0
    for t, (f, nx, ny, nz) in fields(os.path.join(d, "a"), interval):
        if t == 0:
            continue
        if ctrl:
            hr = 1.0 / math.sqrt(1.0 + 4.0 * RHO * ARM_W ** 2 * H0 * H0 * t / (3.0 * MU))
        else:
            hr = rheo_arm_ode(t, model)
        for k in range(len(f["HH"])):
            if f["HH"][k] <= 0:
                continue
            worst = max(worst, abs(f["HH"][k] * 1e-6 / H0 - hr) / (1.0 - hr))
    return worst, None


def check_spin_sched_cz(workdir, exe, dts=(4e-3, 2e-3), ref=5e-4):
    """ConcZ with the schedule: a 1-D closed box over a bump (closed_box,
    spinning about an axis off the box, the rate of the schedule), the film
    at 0.2 s against a run at a quarter of the smaller step: the order in
    dt."""
    def once(dt):
        s = with_schedule(cz_box(closed_box(False, spin=1000.0)))
        s = fixed_steps(s, dt, int(round(0.2 / dt)), 0.2)
        d = os.path.join(workdir, "spin_sched_cz_%g" % dt)
        rc, log = run(exe, d, "a", s, 900)
        if rc != 0:
            raise RuntimeError("run failed: " + log[-400:])
        t, (f, nx, ny, nz) = fields(os.path.join(d, "a"), 0.2)[-1]
        return f["HH"]
    r = once(ref)
    e = [max(abs(a - b) for a, b in zip(once(dt), r)) for dt in dts]
    return order(e[0], e[1], dts[0] / dts[1]), None


def check_spin_arm_balance(workdir, exe, cz=False):
    """A film over a patterned substrate, periodic, spinning with the arm
    frozen, drying (Raoult) with mu(c) and the Marangoni flux: the liquid of
    the spin-off sink is counted in OutflowedVol and its solute in
    OutflowedResin, so |VolErr| and |ResinVolErr| are at rounding; 1-D
    (periodic_1d_reg, adaptive dt) and 2-D (a plateau on a plateau). cz:
    the same with ConcZ, the patch at 1 mm (see check_spin_arm)."""
    cf = {"Enable": "true", "RotationRate": "3000.0", "Arm": "1e-3" if cz else "0.03"}
    one = edit_toml(case("periodic_1d_reg"), {}, {
        "Physics.Centrifugal": cf, "Grid": {"Nx": "100"},
        "Numerics": {"EndTime": "0.05"}})
    two = quiet(case("leveling_2d_reg"), twoD=True)
    for sec in ("Initial.SurfaceShape.EllipseBump", "Substrate.EllipseBump"):
        two = drop_section(two, sec)
    bump = {"Order": "2", "Base": "0.0", "Height": "0.5", "Center": arr(0.0, 0.0),
            "Width": arr(0.5e-3, 0.4e-3), "SlopeWidth": "0.2"}
    two = add_section(two, "Initial.SurfaceShape.EllipseBump", dict(bump, CreateType='"stack"'),
                      "Initial.SurfaceShape")
    two = add_section(two, "Substrate.EllipseBump", dict(bump, CreateType='"add"'), "Substrate")
    two = edit_toml(two, {}, {
        "Physics.Centrifugal": dict(cf, RotationRate="1500.0", ArmDirection="2.2"),
        "Grid": {"Nx": "24", "Ny": "20"},
        "Initial.SurfaceShape": {"PrecursorRatio": "0.5"},
        "Physics.SolutoCapillarity": {"Enable": "true"},
        "Fluid.Viscosity": {"Exponent": "10.0"}, "Fluid.SurfaceTension": {"Coef": "10e-3"},
        "Physics.Evaporation": {"Enable": "true", "Coef": "1e-6",
                                "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'}})
    two = fixed_steps(two, 1e-3, 50, 2.5e-2)
    if cz:
        one, two = cz_box(one), cz_box(two)
    worst = 0.0
    for tag, src in (("1d", one), ("2d", two)):
        d = os.path.join(workdir, "spin_arm_balance_%s%s" % (tag, "_cz" if cz else ""))
        rc, log = run(exe, d, "a", src, 900)
        if rc != 0:
            return None, "run failed: " + log[-400:]
        if max_volerr(os.path.join(d, "a"), "OutflowedVol") <= 0:
            return None, "%s: nothing was flung off" % tag
        worst = max(worst, max_volerr(os.path.join(d, "a")),
                    max_volerr(os.path.join(d, "a"), "ResinVolErr"))
    return worst, None


def check_arm_cz_vs_wm(workdir, exe, twoD, dt=2e-5, steps=100, nx=None):
    """The frozen arm (Physics.Centrifugal.Arm) in both models: a film over a
    patterned periodic substrate (in 2-D a film with waves of 30 % on a flat
    one) spinning on a patch at 1 mm, the viscosity
    and the surface tension uniform, no drying, so that ConcZ solves the
    film of the well-mixed model (tools/concz_vs_wm.py); the well-mixed
    body force taken centered (Central2), as ConcZ takes it. The largest
    |h_CZ - h_WM| at the end, relative to the largest change of h: the two
    discretizations differ at O(dx^2) (the sink of a cell from its own h^3
    in one, from the mobility of its x faces in the other)."""
    if twoD:
        #  a smooth periodic film, 30 % waves over the 1 mm square
        s = quiet(case("leveling_2d_reg"), twoD=True)
        s = wave_film(s, 0.5, 0.15, 1.0e-3, 1.0e-3)
        s = edit_toml(s, {}, {"Grid": {"Nx": str(nx or 24), "Ny": str(nx or 24),
                                       "Ymin": "-0.5e-3", "Ymax": "0.5e-3"}})
    else:
        s = quiet(case("periodic_1d_reg"), twoD=False)
        s = edit_toml(s, {}, {"Grid": {"Nx": str(nx or 60)}, "Fluid.Viscosity": {"Exponent": "0.0"},
                              "Physics.SolutoCapillarity": {"Enable": "false"},
                              "Physics.Evaporation": {"Enable": "false"}})
    cf = {"Enable": "true", "RotationRate": "3000.0", "Arm": "1e-3"}
    if twoD:
        cf["ArmDirection"] = "2.2"
    s = edit_toml(s, {}, {"Physics.Centrifugal": cf, "Initial.SurfaceShape": {"PrecursorRatio": "0.5"}})
    s = fixed_steps(s, dt, steps, dt * steps)
    out = {}
    for model in ("WM", "CZ"):
        src = cz_box(s) if model == "CZ" else edit_toml(s, {}, {"Numerics.Convection": {"Height": '"Central2"'}})
        d = os.path.join(workdir, "arm_cz_vs_wm_%s_n%d_%s" % ("2d" if twoD else "1d", nx or 0, model))
        rc, log = run(exe, d, "a", src, 900)
        if rc != 0:
            return None, "%s run failed: %s" % (model, log[-400:])
        fs = fields(os.path.join(d, "a"), dt * steps)
        out[model] = (fs[0][1][0]["HH"], fs[-1][1][0]["HH"])
    h0, hw = out["WM"]
    _, hc = out["CZ"]
    change = max(abs(a - b) for a, b in zip(hw, h0))
    return max(abs(a - b) for a, b in zip(hc, hw)) / change, None


def check_wall_balance(workdir, exe, twoD, pinned=None, schemes=("Koren", "KK", "UTOPIA", "QUICK"),
                       dt=2e-3, steps=50, slip=None):
    """closed_box() for each scheme, a fixed dt; the largest |VolErr|.
    slip: a Navier slip length [m] (Physics.Slip)."""
    worst = 0.0
    for sc in schemes:
        s = fixed_steps(closed_box(twoD, pinned, sc), dt, steps, dt * steps / 2)
        tag = ""
        if slip:
            s = edit_toml(s, {}, {"Physics.Slip": {"Enable": "true", "Length": repr(slip)}})
            tag = "_slip"
        d = os.path.join(workdir, "wall_%s_%s_%s%s" % ("2d" if twoD else "1d", pinned or "sym", sc, tag))
        rc, log = run(exe, d, "a", s, 900)
        if rc != 0:
            return None, "run failed: " + log[-400:]
        worst = max(worst, max_volerr(os.path.join(d, "a")))
    return worst, None


def cz_sums(f):
    """The volume sum h and the solute sum h mean(c) over the cell columns of
    a ConcZ field (the wall faces left out)."""
    nx, ny, nz = f[1], f[2], f[3]
    f = f[0]
    n2 = nx * ny
    vol = sol = 0.0
    for j in (range(1, ny - 1) if ny > 1 else [0]):
        for i in range(1, nx - 1):
            r = j * nx + i
            cs = [f["CC"][k * n2 + r] for k in range(1, nz - 1)]
            vol += f["HH"][r]
            sol += f["HH"][r] * sum(cs) / len(cs)
    return vol, sol


def check_wall_balance_cz(workdir, exe, twoD, evap, scheme="Koren", dt=1e-3, steps=40):
    """A closed ConcZ box (every edge Symmetry), every term of the model on:
    the capillary pressure over a relief, the Marangoni stress, the vertical
    gravity, an in-plane gravity toward the walls at Xmin (and Ymin), in 2-D
    a rotation about a point off the center, a viscosity and a diffusivity
    that depend on c; with evaporation (which makes c, and with it the
    Marangoni stress, vary) or without. Nothing may cross a wall: returns
    (the change of the volume, without evaporation, else 0; the change of
    the solute), from the first and the last field file, which carry every
    digit. (ConcZ took the in-plane body forces through a Symmetry wall from
    the ghosts: tools/proptest.py seed 1015.)"""
    s = closed_box(twoD, scheme=scheme)
    for sec in ("Substrate.EllipseBump",):
        s = drop_section(s, sec)
    s = add_section(s, "Substrate.EllipseBump", {
        "CreateType": '"add"', "Base": "0.0", "Height": "0.3",
        "Center": arr(0.1e-3, 0.05e-3 if twoD else 0.0),
        "Width": arr(0.5e-3, 0.4e-3 if twoD else 1.0), "SlopeWidth": "0.5"}, "Substrate")
    kv = {"Physics.ConcField": {"Model": '"CZ"'},
          "Grid": {"Nz": "6"},
          "Physics.SolutoCapillarity": {"Enable": "true"},
          "Fluid.SurfaceTension": {"Coef": "10e-3", "BaseConc": "0.5"},
          "Fluid.Viscosity": {"Exponent": "3.0", "BaseConc": "0.5"},
          "Fluid.Diffusivity": {"BaseValue": "1e-10", "Exponent": "-2.0", "BaseConc": "0.5"},
          "Physics.Evaporation": {"Enable": "true" if evap else "false", "Coef": "2e-5",
                                  "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'}}
    if not twoD:
        #  It flings the 1-D film into y, which the field files do not see
        #  (check_spin_balance counts it, from History.dat)
        kv["Physics.Centrifugal"] = {"Enable": "false"}
    s = edit_toml(s, {}, kv)
    #  The film-height equation of ConcZ takes no convection scheme
    out, cur = [], None
    for l in s.split("\n"):
        st = l.strip()
        if st.startswith("[") and st.endswith("]"):
            cur = st[1:-1]
        if cur == "Numerics.Convection" and st.startswith("Height"):
            continue
        out.append(l)
    s = "\n".join(out)
    s = fixed_steps(s, dt, steps, dt * steps)
    d = os.path.join(workdir, "wall_cz_%s_%s_%s" % ("2d" if twoD else "1d", "evap" if evap else "closed", scheme))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), dt * steps)
    (v0, s0), (v1, s1) = cz_sums(fs[0][1]), cz_sums(fs[-1][1])
    return (0.0 if evap else abs(v1 / v0 - 1.0), abs(s1 / s0 - 1.0)), None


def overshoot_film(twoD, nx, dt, steps, scheme, evap=0.0):
    """A flat well-mixed film of h0 = 5 um, periodic, carried by in-plane
    gravity at the uniform velocity U = 1 cm/s along x (in 2-D at
    (U, 0.6 U)) over L = 1 mm; nothing but the flow moves the solute (D =
    1e-13 m^2/s, no Marangoni), so the solute is kept to rounding by the
    advection itself. evap > 0: the film dries by Raoult's law at that
    coefficient (m/s), which takes solvent only."""
    L, U, mu, rho = 1.0e-3, 1.0e-2, 0.1, 1000.0
    g = 3.0 * mu * U / (rho * H0 ** 2)
    s = quiet(case("leveling_1d_reg"), twoD)
    s = wave_film(s, 0.5, 0.0, L, L if twoD else None)
    kv = {"Grid": {"Nx": str(nx), "Xmin": repr(-L / 2), "Xmax": repr(L / 2)},
          "Physics.ConcField": {"Model": '"WM"', "EnableConvection": "true", "EnableDiffusion": "true"},
          "Physics.LaplacePressure": {"Enable": "true"},
          "Physics.HorizontalGravity": {"Enable": "true", "Acceleration": arr(g, 0.6 * g if twoD else 0.0)},
          "Fluid.Density": {"Value": repr(rho)},
          "Fluid.Viscosity": {"BaseValue": repr(mu), "Exponent": "0.0"},
          "Fluid.Diffusivity": {"BaseValue": "1.0e-13", "Exponent": "0.0"},
          "Numerics.Convection": {"Concentration": '"%s"' % scheme}}
    if evap > 0.0:
        kv["Physics.Evaporation"] = {"Enable": "true", "Coef": repr(evap),
                                     "ConcFunc": '"Raoult"', "SpatialFunc": '"uniform"'}
    if twoD:
        kv["Grid"].update({"Dimension": '"xyh"', "Ny": str(nx), "Ymin": repr(-L / 2), "Ymax": repr(L / 2)})
    s = edit_toml(s, {}, kv)
    return fixed_steps(s, dt, steps, dt * steps), L, U


def check_conc_overshoot(workdir, exe, scheme, courant, twoD=False, nx=50, passage=0.3,
                         evap=0.0, front=(0.99, 0.3)):
    """overshoot_film() from a sharp front, c = 0.99 on half of the domain
    and 0.3 on the other (in 2-D along a diagonal, so that both directions
    carry it), for a fraction `passage` of the time the flow takes to cross
    the domain, at the Courant number u dt/dx = courant. An unbounded scheme
    overshoots past c = 1 at the front; the excess must be moved to the cells
    around, not cut. Returns (the largest |ResinVolErr| of History.dat, the
    solute moved from above c = 1 as JobInfo.txt reports it, the largest c
    of the run - 1). The cap that cut it lost 0.7 % of the solute over one
    crossing with UTOPIA on 100 cells (found; corrected), and the limited
    schemes past Courant 1 a further 1 % through a limiter frozen at the
    capped field (found; corrected).

    evap > 0 dries the film as it goes (overshoot_film); front gives the
    two concentrations. The fourth value returned is the solute moved into
    cells below c = 0, the fifth the smallest c of the run."""
    tag = "overshoot_%s_%s_C%g_n%d_e%g_f%g_%g" % ("2d" if twoD else "1d", scheme, courant, nx,
                                                 evap, front[0], front[1])
    d = os.path.join(workdir, tag)
    src, L, U = overshoot_film(twoD, nx, 1.0, 1, scheme, evap)
    dt = courant * (L / nx) / U
    steps = max(1, int(round(passage * L / U / dt)))
    #  The film, from a run of one step, its concentration replaced
    rc, log = run(exe, os.path.join(d, "init"), "a", overshoot_film(twoD, nx, dt, 1, scheme, evap)[0], 300)
    if rc != 0:
        return None, "initial run failed: " + log[-400:]
    with open(os.path.join(d, "init", "a", "field00000.dat"), encoding="utf-8") as f:
        lines = f.read().split("\n")
    names = [c.split("[")[0] for c in lines[0].lstrip("#").split()]
    ix, ic = names.index("xx"), names.index("CC")
    iy = names.index("yy") if "yy" in names else None
    out = [lines[0]]
    for ln in lines[1:]:
        v = ln.split()
        if len(v) == len(names):
            x = float(v[ix]) * 1e-3
            y = float(v[iy]) * 1e-3 if iy is not None else 0.0
            v[ic] = "%.17e" % (front[0] if math.cos(2 * math.pi * (x + y) / L) > 0 else front[1])
            ln = "\t".join(v)
        out.append(ln)
    with open(os.path.join(d, "start.dat"), "w", encoding="utf-8") as f:
        f.write("\n".join(out))
    s = overshoot_film(twoD, nx, dt, steps, scheme, evap)[0]
    s = edit_toml(s, {}, {"Restart": {"Enable": "true", "ASCII": "true", "FileName": '"../start.dat"',
                                      "RestartTime": "0", "FileIndex": "0"}})
    rc, log = run(exe, os.path.join(d, "run"), "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    r = os.path.join(d, "run", "a")
    #  (ConcZ moves solute above c = 1 within the column and does not
    #  report it)
    moved = jobinfo_value(os.path.join(r, "JobInfo.txt"), "Solute moved from c > 1 [-]", 0.0)
    under = jobinfo_value(os.path.join(r, "JobInfo.txt"), "Solute moved to c < 0 [-]")
    return (max_volerr(r, "ResinVolErr"), moved, max_volerr(r, "maxC") - 1.0, under,
            min_column(r, "minC")), None


def min_column(d, col):
    hist = [l.split("\t") for l in open(os.path.join(d, "History.dat"), encoding="utf-8")]
    k = [c.split("[")[0].strip() for c in hist[0]].index(col)
    return min(float(r[k]) for r in hist[1:])


def check_conc_uniform(workdir, exe, twoD, c0=0.37, dt=1e-3, steps=30):
    """A uniform c0 in closed_box() with a nozzle, the in-plane gravity
    (300 m/s^2 toward Xmin, and Ymin in 2-D) and, in 1-D, the spin as well.
    Returns the largest |c - c0| over the real cells of the fields written."""
    s = closed_box(twoD, nozzle=True)
    kv = {"Physics.HorizontalGravity": {"Enable": "true", "Acceleration": arr(-300.0, -180.0 if twoD else 0.0)},
          "Physics.ConcField": {"Model": '"WM"', "EnableConvection": "true", "EnableDiffusion": "true"},
          "Numerics.Convection": {"Concentration": '"UTOPIA"'}}
    if not twoD:
        kv["Physics.Centrifugal"] = {"Enable": "true", "RotationRate": "200.0",
                                     "RotationAxis": arr(-0.2e-3, 0.1e-3)}
    s = edit_toml(s, {}, kv)
    s = set_initial_conc(s, c0)
    interval = dt * steps / 3
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "conc_uniform_%s" % ("2d" if twoD else "1d"))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    worst = 0.0
    fs = fields(os.path.join(d, "a"), interval)
    if len(fs) < 3:
        return None, "too few fields written"
    for t, (f, nx, ny, nz) in fs:
        worst = max(worst, max(abs(c - c0) for c in f["CC"]))
    return worst, None


def set_initial_conc(src, c0):
    """The initial concentration made uniform at c0."""
    return edit_toml(src, {}, {"Initial.Concentration": {"Type": '"uniform"', "Value": repr(c0)}})


def conc_undershoot(runs, cz=False):
    """check_conc_overshoot() from the front 0.7 | 0.005, which the unbounded
    schemes carry below c = 0: the largest |ResinVolErr|, or 1 (a failure)
    where nothing was moved into cells below 0 or c was left below 0."""
    worst = 0.0
    for sc, co, t in runs:
        if cz:
            v, err = check_conc_overshoot_cz(W, X, sc, co, front=(0.7, 0.005))
        else:
            v, err = check_conc_overshoot(W, X, sc, co, t, nx=24 if t else 100, front=(0.7, 0.005))
        if v is None:
            raise RuntimeError(err)
        if v[3] < 1e-4 or v[4] < 0.0:
            return 1.0
        worst = max(worst, v[0])
    return worst


def check_conc_overshoot_cz(workdir, exe, scheme, courant, front):
    """check_conc_overshoot() with the film made ConcZ (cz_box), 1-D."""
    global overshoot_film
    plain = overshoot_film
    def cz(*a, **k):
        src, L, U = plain(*a, **k)
        return cz_box(src), L, U
    overshoot_film = cz
    try:
        return check_conc_overshoot(os.path.join(workdir, "cz"), exe, scheme, courant, False, nx=100, front=front)
    finally:
        overshoot_film = plain


def conc_drying(runs):
    """check_conc_overshoot() from the front 0.9 | 0.3 on a film drying by
    Raoult's law (2e-5 m/s): the largest |ResinVolErr| of the runs."""
    worst = 0.0
    for sc, t in runs:
        v, err = check_conc_overshoot(W, X, sc, 0.4, t, nx=24 if t else 50, evap=2e-5, front=(0.9, 0.3))
        if v is None:
            raise RuntimeError(err)
        worst = max(worst, v[0])
    return worst


def conc_overshoot(runs):
    """The largest |ResinVolErr| of the runs (scheme, Courant number, 2-D),
    or 1 (a failure) where nothing was moved (the overshoot not provoked) or
    c was left above 1."""
    worst = 0.0
    for sc, co, t in runs:
        v, err = check_conc_overshoot(W, X, sc, co, t)
        if v is None:
            raise RuntimeError(err)
        if v[1] < 1e-4 or v[2] > 0.0:
            return 1.0
        worst = max(worst, v[0])
    return worst


def check_nozzle_balance(workdir, exe, twoD=False, dt=1e-3, steps=60):
    """A nozzle in a closed box, the time step adapted (it is lengthened
    after accepted steps, which is where DT().now is no longer the step's
    dt): the largest |VolErr| and |ResinVolErr|."""
    s = fixed_steps(closed_box(twoD, nozzle=True), dt, steps, dt * steps / 2)
    s = edit_toml(s, {}, {"Numerics.TimeStepControl": {"Enable": "true", "KeepSteps": "3",
                                                        "ChangeFactor": "0.75", "Criterion": "1e-2",
                                                        "MaxDtFactor": "1e10", "MinDt": "1e-15"}})
    d = os.path.join(workdir, "nozzle_balance_%s" % ("2d" if twoD else "1d"))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    if "dt+" not in log:
        return None, "the time step was never lengthened: " + log[-200:]
    res = os.path.join(d, "a")
    return (max_volerr(res), max_volerr(res, "ResinVolErr")), None


def check_nozzle_thick(workdir, exe):
    """nozzle_1d_rotating with its arm turning (1 rad/s, so the nozzle
    moves half the domain and partly out of it): the film thickens from
    10 um to 1.1 mm over cells 3.3 um wide, the substrate spinning (the
    centrifugal term flings liquid into the y that is not solved for), the
    time step adapted. The largest |VolErr| and |ResinVolErr|. With A h
    formed as the product of the entries of A with h, the capillary term
    added eps |A| |h| per cell and step: VolErr 4e-5 at the end (of the
    initial volume; 2e-7 of the film); formed face by face it is at rounding."""
    s = case("nozzle_1d_rotating")
    s = edit_toml(s, {}, {"Physics.Source": {"RotationRate": "1.0"},
                          "Output.FieldData": {"TimeInterval": "1.0", "VTKFile": "false"}})
    d = os.path.join(workdir, "nozzle_thick")
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    res = os.path.join(d, "a")
    return (max_volerr(res), max_volerr(res, "ResinVolErr")), None


def check_nozzle_supplied(workdir, exe, twoD=False, cs=0.9):
    """check_nozzle_balance() (twoD = "thick": check_nozzle_thick()) with
    the liquid supplied at Physics.Source.Conc = cs (ConcType = "supplied")
    instead of at the concentration it lands on (the film starts at 0.5):
    the largest |VolErr| and |ResinVolErr|, SuppliedResin being the sum of
    dt S cs the solute balance took in, and how far c moved from 0.5 (the
    largest |c - 0.5| over the History rows). The plan checks |VolErr| of
    the closed boxes and the thick film alike. At cs = 0.1 the viscosity
    under the turning nozzle of the thick film falls e^4-fold (Exponent 10)
    and the Newton correction of some steps stagnates far from convergence
    (8e-4 to 1.9 times the first): such a step fails and is cut
    (C_NewtonKantorovich::NKLoop). The run also returns how many steps
    failed so (JobInfo.txt), which must be one or more on the thick film:
    found taken with a warning, the film keeping the residual as VolErr
    2.2e-8; corrected, VolErr 2e-13."""
    if twoD == "thick":
        s = case("nozzle_1d_rotating")
        s = edit_toml(s, {}, {"Physics.Source": {"RotationRate": "1.0", "ConcType": '"supplied"',
                                                 "Conc": repr(cs)},
                              "Output.FieldData": {"TimeInterval": "1.0", "VTKFile": "false"}})
        d = os.path.join(workdir, "nozzle_supplied_thick")
    else:
        s = fixed_steps(closed_box(twoD, nozzle=True), 1e-3, 60, 0.03)
        s = edit_toml(s, {}, {"Numerics.TimeStepControl": {"Enable": "true", "KeepSteps": "3",
                                                            "ChangeFactor": "0.75", "Criterion": "1e-2",
                                                            "MaxDtFactor": "1e10", "MinDt": "1e-15"},
                              "Physics.Source": {"ConcType": '"supplied"', "Conc": repr(cs)}})
        d = os.path.join(workdir, "nozzle_supplied_%s" % ("2d" if twoD else "1d"))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    res = os.path.join(d, "a")
    hist = [l.split("\t") for l in open(os.path.join(res, "History.dat"), encoding="utf-8")]
    cols = [c.split("[")[0].strip() for c in hist[0]]
    moved = max(abs(float(r[cols.index(k)]) - 0.5) for r in hist[1:] for k in ("minC", "maxC"))
    cuts = 0
    for l in open(os.path.join(res, "JobInfo.txt"), encoding="utf-8"):
        if l.startswith("Steps failed: the Newton correction stagnated :"):
            cuts = int(l.rsplit(":", 1)[1])
    return (max_volerr(res), max_volerr(res, "ResinVolErr"), moved, cuts), None


_SUPPLIED = {}


def nozzle_supplied(twoD):
    """check_nozzle_supplied, run once per film; a failure (1) where the
    supplied concentration did not move c (the mode not in effect), or
    where no step of the thick film failed on a stagnated correction (the
    path this film is there to exercise)."""
    if twoD not in _SUPPLIED:
        v, why = check_nozzle_supplied(W, X, twoD, cs=0.1 if twoD == "thick" else 0.9)
        if why:
            raise RuntimeError(why)
        _SUPPLIED[twoD] = v
    v = _SUPPLIED[twoD]
    if v[2] <= 1e-3 or (twoD == "thick" and v[3] < 1):
        return (1.0, 1.0, v[2], v[3])
    return v


def check_nozzle_mixing(workdir, exe, twoD, footprint, conc_type="supplied", h0=5e-6, c0=0.5,
                        cs=0.1, rate=1e-5, dt=1e-3, steps=300):
    """Liquid supplied onto a flat film that does not flow (no capillary
    pressure or any other term; no evaporation), at Physics.Source.Conc =
    cs (ConcType = "supplied", or "local"). footprint "all": a nozzle far
    wider than the domain, so S = InletRate in every cell and
        h(t) = h0 + S t,   c(t) = (h0 c0 + S t cs) / (h0 + S t);
    "part": a nozzle of radius 0.1 mm over 40 cells (2-D: 20 x 16), some
    covered in part, diffusion off, where every cell keeps its own balance,
        c = (h0 c0 + (h - h0) cs) / h
    with its own h, and h = h0 outside the footprint. Each step adds dt S to
    h and dt S cs to h c exactly (S is constant; no time-discretization
    error), so the error is rounding, to the digits of the field files.
    Returns the largest |c - exact| (and |h - exact| / h for "all") over
    the cells of the fields written, and the largest |c - c0| (how far the
    supply moved c)."""
    L = 1.0e-3
    s = flat(case("leveling_2d_reg" if twoD else "leveling_1d_reg"), {
        "Physics.LaplacePressure": {"Enable": "false"},
        "Physics.ConcField": {"Model": '"WM"', "EnableConvection": "true",
                              "EnableDiffusion": "true" if footprint == "all" else "false"},
        "Physics.Source": {"Enable": "true", "Radius": "20e-3" if footprint == "all" else "0.1e-3",
                           "InletRate": repr(rate), "ConcType": '"%s"' % conc_type, "Conc": repr(cs),
                           "TimeConstant": "0.0", "ArmLength": "0.0",
                           "ArmCenter": arr(0.05e-3, 0.03e-3 if twoD else 0.0), "RotationRate": "0.0",
                           "StartAngle": "0.0", "RampTime": "0.0", "PlateauTime": "1e10",
                           "SubRegions": "4"}}, nx=20 if twoD else 40)
    kv = {"Grid": {"Xmin": repr(-L / 2), "Xmax": repr(L / 2)}}
    if twoD:
        kv["Grid"].update({"Ny": "16", "Ymin": repr(-L / 2), "Ymax": repr(L / 2)})
    s = edit_toml(s, {}, kv)
    s = set_initial_conc(s, c0)
    interval = dt * steps / 3
    s = fixed_steps(s, dt, steps, interval)
    d = os.path.join(workdir, "nozzle_mixing_%s_%s_%s" % ("2d" if twoD else "1d", footprint, conc_type))
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    fs = fields(os.path.join(d, "a"), interval)
    if len(fs) < 4:
        return None, "too few fields written"
    want_cs = cs if conc_type == "supplied" else c0
    werr = moved = 0.0
    for t, (f, nx, ny, nz) in fs:
        for k in range(len(f["HH"])):
            i, j = k % nx, k // nx
            if i in (0, nx - 1) or (ny > 1 and j in (0, ny - 1)):
                continue
            h, c = f["HH"][k] * 1e-6, f["CC"][k]
            if footprint == "all":
                hx = h0 + rate * t
                werr = max(werr, abs(h - hx) / hx)
            else:
                hx = h
            cx = (h0 * c0 + (hx - h0) * want_cs) / hx
            werr = max(werr, abs(c - cx))
            moved = max(moved, abs(c - c0))
    return (werr, moved), None


def nozzle_mixing():
    """check_nozzle_mixing over 1-D and 2-D, both footprints, "supplied";
    and "local" (c stays c0). The largest error, or 1 (a failure) where the
    supplied liquid did not move c, or the local one did."""
    worst = 0.0
    for twoD in (False, True):
        for fp in ("all", "part"):
            v, why = check_nozzle_mixing(W, X, twoD, fp)
            if why:
                raise RuntimeError(why)
            if v[1] < 0.1:
                return 1.0
            worst = max(worst, v[0])
        v, why = check_nozzle_mixing(W, X, twoD, "part", conc_type="local")
        if why:
            raise RuntimeError(why)
        if v[1] > 0.0:
            return 1.0
        worst = max(worst, v[0])
    return worst


_NOZZLE = {}


def nozzle_balance(twoD):
    """check_nozzle_balance, run once per dimension for the two entries
    (twoD = "thick": check_nozzle_thick)."""
    if twoD not in _NOZZLE:
        v, why = check_nozzle_thick(W, X) if twoD == "thick" else check_nozzle_balance(W, X, twoD)
        if why:
            raise RuntimeError(why)
        _NOZZLE[twoD] = v
    return _NOZZLE[twoD]


def jobinfo_value(path, title, default=None):
    for line in open(path, encoding="utf-8"):
        if line.startswith(title + " :"):
            return float(line.split(":", 1)[1])
    if default is not None:
        return default
    raise ValueError("%s: no '%s'" % (path, title))


def check_leveling_adaptive(workdir, exe, model="WM", nx=32, criterion="1e-5"):
    """The sinusoid of leveling_1d over three e-folds, the time step adapted:
    started at a tenth of the output interval (too long: cut back), then
    lengthened every third accepted step. Returns (the largest relative time
    shift |t + ln(a/a0)/rate| / t over the outputs, |time run - sum of the
    steps solved| / time run). The rate is that of the discrete operator,
    (2 sin(k dx/2)/dx)^4 for k^4, so what is left is the error of the time
    integration."""
    L = 0.25e-3
    s = quiet(case("concz_1d_reg" if model == "CZ" else "leveling_1d_reg"))
    s = edit_toml(s, {}, {"Grid": {"Nx": str(nx), "Xmin": repr(-L / 2), "Xmax": repr(L / 2)}})
    s = wave_film(s, 0.5, 1e-3, L)
    dx = L / nx
    rate = SIG * H0 ** 3 * (2 * math.sin(math.pi / nx) / dx) ** 4 / (3 * MU)
    T = 3.0 / rate
    interval = T / 6
    s = fixed_steps(s, interval / 10, 10 ** 9, interval)
    s = edit_toml(s, {}, {"Numerics": {"EndTime": repr(T)},
                          "Numerics.TimeStepControl": {
                              "Enable": "true", "KeepSteps": "3", "ChangeFactor": "0.75",
                              "Criterion": criterion, "MaxDtFactor": "1e10", "MinDt": "1e-15"}})
    d = os.path.join(workdir, "leveling_adaptive_%s" % model)
    rc, log = run(exe, d, "a", s, 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    if "dt+" not in log or "dt-" not in log:
        return None, "the time step was not both cut back and lengthened"
    res = os.path.join(d, "a")
    ji = os.path.join(res, "JobInfo.txt")
    try:
        run_time = (jobinfo_value(ji, "Time at the end of the loop")
                    - jobinfo_value(ji, "Time at the start of the loop"))
        clock = abs(jobinfo_value(ji, "Sum of the steps solved") - run_time) / run_time
    except ValueError:
        clock = float("inf")        # a build that does not report the sum
    #  The field files and the History.dat rows are written at the same steps
    #  (the same interval); the time is taken from History.dat
    times = []
    for line in open(os.path.join(res, "History.dat"), encoding="utf-8"):
        if line.strip() and not line.startswith(("#", "Time")):
            times.append(float(line.split()[0]))
    fs = sorted(glob.glob(os.path.join(res, "field*.dat")))
    if len(fs) != len(times) or len(fs) < 6:
        return None, "%d field files and %d History rows" % (len(fs), len(times))
    kx = 2 * math.pi / L
    f0, nx0, ny0, _ = read_field(fs[0])
    a0 = abs(mode(f0, nx0, ny0, kx, 0.0))
    shift = 0.0
    for p, t in zip(fs[1:], times[1:]):
        f, nx_, ny_, _ = read_field(p)
        shift = max(shift, abs(t + math.log(abs(mode(f, nx_, ny_, kx, 0.0)) / a0) / rate) / t)
    return (shift, clock), None


_ADAPTIVE = {}


def leveling_adaptive(model="WM"):
    """check_leveling_adaptive, run once per model for the two entries."""
    if model not in _ADAPTIVE:
        v, why = check_leveling_adaptive(W, X, model)
        if why:
            raise RuntimeError(why)
        _ADAPTIVE[model] = v
    return _ADAPTIVE[model]


def state_time(path):
    """The time of a field*.state, dimensionless, to every digit."""
    with open(path, "rb") as f:
        m = re.search(rb"\ntime ([0-9.eE+-]+)", f.read())
    return float(m.group(1))


def check_leveling_logout(workdir, exe):
    """The shipped case leveling_1d_logout: a sinusoid of 0.375 mm on a
    periodic 5 um film, written at 141 times from 1e-7 to 1 s, 20 a decade,
    each landed on (ExactTimes). Returns the largest relative difference of
    an output time from its listed time, the largest relative error of the
    decay rate measured at any output against sigma h0^3 k^4 / 3 mu, and the
    steps taken."""
    d = os.path.join(workdir, "leveling_logout")
    rc, log = run(exe, d, "leveling_1d_logout", case("leveling_1d_logout"), 900)
    if rc != 0:
        return None, "run failed: " + log[-400:]
    job = os.path.join(d, "leveling_1d_logout")
    L0 = math.sqrt(SIG / (RHO * G))
    T0 = MU * L0 ** 4 / (SIG * 10e-6 ** 3)
    want = [1e-7 * 10 ** (i / 20.0) for i in range(141)]
    paths = sorted(glob.glob(os.path.join(job, "field*.dat")))
    if len(paths) != 143:
        return None, "%d field files, not 143 (the start, 141 listed, the end)" % len(paths)
    k = 2 * math.pi / 0.375e-3
    rate = SIG * H0 ** 3 * k ** 4 / (3 * MU)
    f0, nx, ny, _ = read_field(paths[0])
    a0 = abs(mode(f0, nx, ny, k, 0.0))
    terr, rerr = 0.0, 0.0
    for i, p in enumerate(paths[1:142]):
        t = state_time(p[:-4] + ".state") * T0
        terr = max(terr, abs(t - want[i]) / want[i])
        f, nx, ny, _ = read_field(p)
        got = -math.log(abs(mode(f, nx, ny, k, 0.0)) / a0) / t
        rerr = max(rerr, abs(got - rate) / rate)
    steps = int(jobinfo_value(os.path.join(job, "JobInfo.txt"), "Time steps", 0))
    return (terr, rerr, steps), None


_LOGOUT = {}


def leveling_logout():
    if not _LOGOUT:
        v, why = check_leveling_logout(W, X)
        if why:
            raise RuntimeError(why)
        _LOGOUT["v"] = v
        print("     leveling_1d_logout: %d steps for 141 outputs from 1e-7 to 1 s" % v[2])
    return _LOGOUT["v"]


def order(e_coarse, e_fine, ratio=2.0):
    return math.log(e_coarse / e_fine) / math.log(ratio)


def plan():
    """(name, what, function returning the measured value, lower, upper)."""
    def lv1():
        a, _ = check_leveling_1d(W, X, nx=16, dt=2e-6, steps=2000)
        b, _ = check_leveling_1d(W, X, nx=32, dt=2e-6, steps=2000)
        return order(a[0], b[0])
    def lv2():
        a, _ = check_leveling_2d(W, X, nx=12, dt=2e-6, steps=1000)
        b, _ = check_leveling_2d(W, X, nx=24, dt=2e-6, steps=1000)
        return order(a[0], b[0])
    def lvt():
        T, r = 0.16, {}
        for dt in (8e-3, 4e-3, 2.5e-4):
            v, _ = check_leveling_1d(W, X, nx=32, dt=dt, steps=int(round(T / dt)))
            r[dt] = v[2]
        return order(abs(r[8e-3] - r[2.5e-4]), abs(r[4e-3] - r[2.5e-4]))
    def lvs():
        a, _ = check_leveling_slip_1d(W, X, nx=16, dt=2e-6, steps=2000)
        b, _ = check_leveling_slip_1d(W, X, nx=32, dt=2e-6, steps=2000)
        return order(a[0], b[0])
    def lvst():
        T, r = 0.064, {}
        for dt in (3.2e-3, 1.6e-3, 1e-4):
            v, _ = check_leveling_slip_1d(W, X, nx=32, dt=dt, steps=int(round(T / dt)))
            r[dt] = v[2]
        return order(abs(r[3.2e-3] - r[1e-4]), abs(r[1.6e-3] - r[1e-4]))
    def spin(p):
        return lambda: order(check_spinodal(W, X, p, nx=16)[0][0], check_spinodal(W, X, p, nx=32)[0][0])
    def spin_dt(p):
        def f():
            T, r = 4.0, {}
            for dt in (0.4, 0.2, 0.0125):
                r[dt] = check_spinodal(W, X, p, nx=32, dt=dt, steps=int(round(T / dt)))[0][2]
            return order(abs(r[0.4] - r[0.0125]), abs(r[0.2] - r[0.0125]))
        return f
    def lvcz():
        a, _ = check_leveling_1d(W, X, nx=32)
        b, _ = check_leveling_cz(W, X, nx=32)
        return abs(a[2] - b[2]) / a[2]
    #  The linear third-order scheme, whose damping and dispersion are
    #  known, and the default (Koren), which clips the extrema of the wave
    def wv1(height=None):
        def f():
            a, _ = check_wave_1d(W, X, nx=32, height=height)
            b, _ = check_wave_1d(W, X, nx=64, height=height)
            return order(a[0], b[0])
        return f
    def wvph(height=None, nx=32):
        return lambda: check_wave_1d(W, X, nx=nx, height=height)[0][1]
    def wvpho(height=None):
        return lambda: order(check_wave_1d(W, X, nx=32, height=height)[0][1],
                             check_wave_1d(W, X, nx=64, height=height)[0][1])
    def wv2(height=None):
        return lambda: check_wave_2d(W, X, nx=24, height=height)[0][1]
    def wvcz():
        a, _ = check_wave_cz(W, X, nx=32)
        b, _ = check_wave_cz(W, X, nx=64)
        return order(a[0], b[0])
    def wvczph():
        a, _ = check_wave_cz(W, X, nx=32)
        return a[1]
    def arm(twoD, evap, cz=False):
        def f():
            T = 0.3
            a, _ = check_spin_arm(W, X, dt=1e-2, steps=int(round(T / 1e-2)), twoD=twoD, evap=evap, cz=cz)
            b, _ = check_spin_arm(W, X, dt=5e-3, steps=int(round(T / 5e-3)), twoD=twoD, evap=evap, cz=cz)
            return order(a, b)
        return f
    def sch(twoD, evap, cz=False):
        def f():
            T = 0.4
            a, _ = check_spin_sched(W, X, dt=1e-2, steps=int(round(T / 1e-2)), twoD=twoD, evap=evap, cz=cz)
            b, _ = check_spin_sched(W, X, dt=5e-3, steps=int(round(T / 5e-3)), twoD=twoD, evap=evap, cz=cz)
            return order(a, b)
        return f
    def cor(sched):
        def f():
            a, _ = check_spin_cor(W, X, dt=1e-4, steps=40, sched=sched)
            b, _ = check_spin_cor(W, X, dt=5e-5, steps=80, sched=sched)
            return order(a, b)
        return f
    def rho(model, twoD, sched=False):
        def f():
            if sched:
                a, _ = check_spin_rheo_sched(W, X, model, dt=1e-2, steps=40, twoD=twoD)
                b, _ = check_spin_rheo_sched(W, X, model, dt=5e-3, steps=80, twoD=twoD)
            else:
                a, _ = check_spin_rheo(W, X, model, dt=1e-2, steps=30, twoD=twoD)
                b, _ = check_spin_rheo(W, X, model, dt=5e-3, steps=60, twoD=twoD)
            return order(a, b)
        return f
    def evo(fn):
        def f():
            T = 0.4
            a, _ = fn(W, X, dt=1e-2, steps=int(round(T / 1e-2)))
            b, _ = fn(W, X, dt=5e-3, steps=int(round(T / 5e-3)))
            return order(a, b)
        return f
    return [
        ("leveling_1d", "capillary decay, order in dx (16, 32 cells)", lv1, 1.9, 2.1),
        ("leveling_2d", "capillary decay in 2-D, order in dx (12, 24)", lv2, 1.9, 2.1),
        ("leveling_dt", "capillary decay, order in dt (Crank-Nicolson)", lvt, 1.9, 2.1),
        ("leveling_cz", "ConcZ decay rate against well-mixed", lvcz, 0.0, 1e-8),
        ("leveling_slip_1d", "Navier slip (Lambda 0.25): decay (H0^3/3 + lam H0^2) k^4, order in dx (16, 32)",
         lvs, 1.9, 2.1),
        ("leveling_slip_dt", "the same, order in dt", lvst, 1.9, 2.1),
        ("energy_leveling", "Output.Energy, 30 % sinusoid, capillary, periodic: |F(T)-F(0)+int D| / int D, order in dt",
         lambda: energy_order("leveling", 32, 2e-3, 40)[2], 1.9, 2.1),
        ("energy_leveling_mono", "... F never rises (largest rise / fall of F, both dt)",
         lambda: max(energy_order("leveling", 32, 2e-3, 40)[0][0], energy_order("leveling", 32, 2e-3, 40)[1][0]), 0.0, 1e-12),
        ("energy_slip", "the same with Navier slip: order in dt", lambda: energy_order("slip", 32, 1e-3, 40)[2], 1.9, 2.1),
        ("energy_box", "capillary + vertical gravity between Symmetry walls: order in dt",
         lambda: energy_order("box", 32, 1e-3, 40)[2], 1.9, 2.1),
        ("energy_2d", "the same in 2-D, periodic: order in dt", lambda: energy_order("2d", 16, 1e-3, 40)[2], 1.9, 2.1),
        ("energy_dewetting", "dewetting (disjoining pressure, h0 = 5.5 h*) through rupture: order in dt",
         lambda: energy_order("dewetting", 128, 0.125, 320)[2], 1.9, 2.1),
        ("energy_dewetting_mono", "... F never rises (both dt)",
         lambda: max(energy_order("dewetting", 128, 0.125, 320)[0][0], energy_order("dewetting", 128, 0.125, 320)[1][0]),
         0.0, 1e-12),
        ("energy_saturate_mono", "capillary + disjoining, h0 = 2 h*, grown to a steady film over 40 s: F never rises, D >= 0",
         lambda: check_energy(W, X, "saturate", 64, 1.0, 40)[0][0], 0.0, 1e-12),
        ("energy_full", "the full curvature on a steep film (slopes up to 1), periodic: order in dt",
         lambda: energy_order("full", 32, 1e-3, 80)[2], 1.9, 2.1),
        ("energy_full_mono", "... F never rises (both dt)",
         lambda: max(energy_order("full", 32, 1e-3, 80)[0][0], energy_order("full", 32, 1e-3, 80)[1][0]), 0.0, 1e-12),
        ("energy_full2d_mono", "the same in 2-D: F never rises, D >= 0",
         lambda: check_energy(W, X, "full2d", 16, 2e-3, 40)[0][0], 0.0, 1e-12),
        ("curv_drop_1d", "full curvature, 60 deg: the ridge at rest against the exact one of its area, apex",
         lambda: check_curv_drop_1d(W, X)[0][0], 0.0, 1e-3),
        ("curv_drop_1d_width", "... its half-width at half height",
         lambda: check_curv_drop_1d(W, X)[0][1], 0.0, 1e-3),
        ("curv_drop_1d_slope", "... its steepest slope (the contact angle it shows)",
         lambda: check_curv_drop_1d(W, X)[0][2], 0.0, 1e-3),
        ("curv_drop_1d_linear", "... the steepest slope the linear curvature's drop of that area would have",
         lambda: check_curv_drop_1d(W, X)[0][4], 0.1, 1.0),
        ("eq_slip", "the equilibrium droplet (section 5.3) with slip 1 um, to 0.01 s: max|dh| / max h",
         lambda: check_eq_slip(W, X)[0][0], 0.0, 1e-4),
        ("leveling_slip_1d_err", "... its error at 32 cells (no slip: the rate is 2.5 times smaller)",
         lambda: check_leveling_slip_1d(W, X, nx=32, dt=2e-6, steps=2000)[0][0], 0.0, 2e-2),
        ("gravity_1d", "decay with vertical gravity, error at 32 cells",
         lambda: check_gravity_1d(W, X)[0][0], 0.0, 1e-2),
        ("potential_1d", "WritePotential: PHI against sigma lap h + Pi(h) - rho g h, initial field",
         lambda: check_potential(W, X)[0], 0.0, 1e-12),
        ("potential_full_1d", "... with the full curvature on a steep film, the weights 1/sqrt(1 + slope^2)",
         lambda: check_potential(W, X, full=True)[0], 0.0, 1e-12),
        ("spinodal_1d_unstable", "disjoining pressure, h0 = 2 h*: growth rate, order in dx (16, 32)",
         spin(1.0 / 3.0), 1.9, 2.1),
        ("spinodal_1d_unstable_dt", "the same, order in dt", spin_dt(1.0 / 3.0), 1.9, 2.1),
        ("spinodal_1d_stable", "disjoining pressure, h0 = 1.25 h*: decay rate, order in dx (16, 32)",
         spin(2.0 / 3.0), 1.9, 2.1),
        ("spinodal_1d_stable_dt", "the same, order in dt", spin_dt(2.0 / 3.0), 1.9, 2.1),
        ("wave_1d", "UTOPIA: damping of the upwinded in-plane gravity, order in dx (32, 64)",
         wv1("UTOPIA"), 2.8, 3.3),
        ("wave_1d_speed", "UTOPIA: wave speed rho g h0^2/mu, error at 32 cells",
         wvph("UTOPIA"), 0.0, 1e-4),
        ("wave_2d_speed", "UTOPIA: wave speed along Acceleration in 2-D, error at 24 cells",
         wv2("UTOPIA"), 0.0, 2e-4),
        ("wave_1d_koren", "Koren (default): damping, order in dx (32, 64)", wv1(), 2.8, 3.6),
        ("wave_1d_koren_speed", "Koren: wave speed, error at 32 cells", wvph(), 0.0, 1e-3),
        ("wave_1d_koren_speed_order", "Koren: wave speed error, order in dx (32, 64)",
         wvpho(), 2.5, 3.5),
        ("wave_2d_koren_speed", "Koren: wave speed in 2-D, error at 24 cells", wv2(), 0.0, 2e-3),
        ("wave_cz", "ConcZ decay rate with in-plane gravity, order in dx (32, 64)",
         wvcz, 1.9, 2.3),
        ("wave_cz_speed", "ConcZ wave speed, error at 32 cells", wvczph, 0.0, 1e-2),
        ("spin_1d", "spin-off thinning h0/sqrt(1 + 4 rho w^2 h0^2 t/3mu)",
         lambda: check_spin_1d(W, X)[0], 0.0, 1e-5),
        ("spin_arm_1d", "frozen arm, periodic: EBP thinning h0/sqrt(1 + 4 rho w^2 h0^2 t/3mu), order in dt",
         arm(False, False), 1.9, 2.1),
        ("spin_arm_1d_err", "... its error at dt = 5 ms, relative to h0 - h",
         lambda: check_spin_arm(W, X, dt=5e-3, steps=60)[0], 0.0, 2e-5),
        ("spin_arm_2d", "the same in 2-D, the arm along 0.7 rad, order in dt",
         arm(True, False), 1.9, 2.1),
        ("spin_arm_evap_1d", "frozen arm with Raoult drying and mu(c), against the ODE, order in dt",
         arm(False, True), 1.9, 2.1),
        ("spin_arm_evap_2d", "the same in 2-D, order in dt", arm(True, True), 1.9, 2.1),
        ("spin_arm_cz_1d", "frozen arm with ConcZ: EBP thinning, order in dt", arm(False, False, True), 1.9, 2.1),
        ("spin_arm_cz_2d", "the same in 2-D, order in dt", arm(True, False, True), 1.9, 2.1),
        ("spin_sched_arm_cz_2d", "ConcZ, frozen arm under the schedule (the Euler force uniform), order in dt",
         sch(True, False, True), 1.9, 2.1),
        ("spin_arm_cz_evap_1d", "ConcZ, frozen arm with Raoult drying and mu(c), against the ODE, order in dt",
         arm(False, True, True), 1.9, 2.1),
        ("spin_sched_1d", "rotation schedule (up, hold, down), frozen arm: 1/h^2 = 1/h0^2 + 4 rho int w^2 dt/3mu, order in dt",
         sch(False, False), 1.9, 2.1),
        ("spin_sched_2d", "the same in 2-D (the Euler force moves a uniform film nowhere), order in dt",
         sch(True, False), 1.9, 2.1),
        ("spin_sched_evap_1d", "rotation schedule with Raoult drying and mu(c), against the ODE, order in dt",
         sch(False, True), 1.9, 2.1),
        ("spin_cor_1d", "Coriolis factors, frozen arm, 160-um water film at h0/delta = 1.6: sink 2 rho w^2 h^3 Re phi/3mu against the ODE, order in dt",
         cor(False), 1.9, 2.1),
        ("spin_cor_hdelta", "... History.dat column maxHdelta against maxH/delta; passing 1 reported",
         lambda: check_cor_hdelta(W, X)[0], 0.0, 1e-12),
        ("spin_cor_1d_ctrl", "... the reference without the Coriolis factors must miss it (error relative to the change)",
         lambda: check_spin_cor(W, X, dt=5e-5, steps=80, ctrl=True)[0], 0.1, float("inf")),
        ("spin_cor_sched_1d", "the same under a schedule up from rest and reversed through rest: the Euler force turned outwards by Im phi, order in dt",
         cor(True), 1.9, 2.1),
        ("spin_cor_sched_1d_ctrl", "... the reference without the Coriolis factors must miss it",
         lambda: check_spin_cor(W, X, dt=5e-5, steps=80, sched=True, ctrl=True)[0], 0.1, float("inf")),
        ("spin_cor_radial_in", "Coriolis factors, steady radial film fed over r < R, no capillary pressure (strip from the axis): uniform under the nozzle, error there",
         lambda: check_spin_cor_radial(W, X, nx=100)[0][0], 0.0, 1e-10),
        ("spin_cor_radial_ctrl", "... the reference without the Coriolis factors must miss it",
         lambda: check_spin_cor_radial(W, X, nx=100, ref=False)[0][0], 0.1, float("inf")),
        ("spin_cor_radial_2d_in", "the same in 2-D, the square about the axis, Outlet edges (the film also flows round the axis): uniform under the nozzle, error there",
         lambda: check_spin_cor_radial_2d(W, X, nx=40)[0][0], 0.0, 1e-10),
        ("spin_cor_radial_2d_out", "... between 1.5 R and 0.8 L on 40 x 40 cells, against the root of r q = S R^2/2",
         lambda: check_spin_cor_radial_2d(W, X, nx=40)[0][1], 0.0, 2e-2),
        ("spin_cor_radial_2d_ctrl", "... the reference without the Coriolis factors misses it under the nozzle",
         lambda: check_spin_cor_radial_2d(W, X, nx=40, ref=False)[0][0], 0.1, float("inf")),
        ("spin_cor_radial_out", "... beyond 1.5 R against the root of r q = S R^2/2, order in dx (100, 200 cells; first order from the kink at R)",
         lambda: order(check_spin_cor_radial(W, X, nx=100)[0][1], check_spin_cor_radial(W, X, nx=200)[0][1]), 0.9, 1.2),
        ("spin_rheo_ellis_1d", "Ellis viscosity (tau_w = 2 tau_1/2, alpha 2.5), frozen arm, uniform film: h' = -(2 rho w^2 h^3/3mu0)[1 + 3(alpha+1)/(2(alpha+2)) (tau_w/tau_1/2)^(alpha-1)], order in dt",
         rho("Ellis", False), 1.9, 2.1),
        ("spin_rheo_ellis_2d", "the same in 2-D, the arm along 0.7 rad (the tangent of the flux along it), order in dt",
         rho("Ellis", True), 1.9, 2.1),
        ("spin_rheo_ellis_ctrl", "... the Newtonian thinning misses it (error relative to the change)",
         lambda: check_spin_rheo(W, X, "Ellis", dt=5e-3, steps=60, ctrl=True)[0], 0.3, float("inf")),
        ("spin_rheo_carreau_1d", "Carreau viscosity (lambda gdot ~ 6, n 0.5), frozen arm, uniform film, against q/r0 + rho w^2 dq/dG integrated here, order in dt",
         rho("Carreau", False), 1.9, 2.1),
        ("spin_rheo_sched_ellis_1d", "Ellis under the schedule (up from rest): the Euler force across the arm stresses the film too, order in dt",
         rho("Ellis", False, True), 1.9, 2.1),
        ("spin_rheo_sched_carreau_2d", "Carreau under the schedule, 2-D, order in dt",
         rho("Carreau", True, True), 1.9, 2.1),
        ("spin_sched_cz", "ConcZ with the schedule, a spinning closed box: order in dt (4, 2 ms)",
         lambda: check_spin_sched_cz(W, X)[0], 1.8, 2.3),
        ("evap_wm", "drying flat film against the ODE, order in dt (10, 5 ms)",
         evo(check_evap_wm), 1.9, 2.3),
        ("evap_cz", "the same with ConcZ, order in dt",
         evo(check_evap_cz), 1.9, 2.3),
        ("dry_cz", "ConcZ drying at Pe ~ 1, D(c): profile, order in Nz (16, 32)",
         lambda: order(check_dry_cz(W, X, nz=16)[0], check_dry_cz(W, X, nz=32)[0]), 1.8, 2.3),
        ("evap_cap", "evaporation capped at h/2 and at the solvent: h1 = 2/3 h0, solute kept",
         lambda: check_evap_cap(W, X)[0], 0.0, 1e-6),
        ("evap_threshold", "the cap acts from E dt > h/2, on h and on c: E dt/h0 = 0.3, 0.45, 0.75",
         lambda: max(check_evap_threshold(W, X, a)[0] for a in (0.3, 0.45, 0.75)), 0.0, 1e-6),
        ("evap_threshold_2d", "the same in 2-D (WM2D concentration equation)",
         lambda: max(check_evap_threshold(W, X, a, twoD=True)[0] for a in (0.45, 0.75)),
         0.0, 1e-6),
        ("evap_solvent", "the solvent limit E dt <= h (1 - c), c0 = 0.5: E dt/h0 = 0.3, 0.75, 1-D and 2-D",
         lambda: max(check_evap_threshold(W, X, a, twoD=t, c0=0.5)[0]
                     for a in (0.3, 0.75) for t in (False, True)), 0.0, 1e-6),
        ("dried_wm", "a film dried out to c = 1 (rate independent of c): solute kept, c <= 1, 1-D and 2-D",
         lambda: max(max(v[0], v[1] * 10.0, v[2] * 1e-3) for v in
                     (check_dried_out(W, X, "WM", t)[0] for t in (False, True))), 0.0, 1e-11),
        ("dried_wm_adapt", "... with dt lengthened by the time-step control (E dt/h0 = 0.05 at first)",
         lambda: max(max(v[0], v[1] * 10.0, v[2] * 1e-3) for v in
                     (check_dried_out(W, X, "WM", t, a=0.05, adaptive=True)[0] for t in (False, True))),
         0.0, 1e-11),
        ("dried_cz", "the same with ConcZ",
         lambda: max(max(v[0], v[1] * 10.0, v[2] * 1e-3) for v in
                     (check_dried_out(W, X, "CZ", t)[0] for t in (False, True))), 0.0, 1e-11),
        ("dried_cz_adapt", "... ConcZ with dt lengthened",
         lambda: max(max(v[0], v[1] * 10.0, v[2] * 1e-3) for v in
                     (check_dried_out(W, X, "CZ", t, a=0.05, adaptive=True)[0] for t in (False, True))),
         0.0, 1e-11),
        ("negpow_rim", "negPow evaporation across NegPowRmax, against its definition",
         lambda: check_negpow_rim(W, X)[0][0], 0.0, 1e-9),
        ("negpow_rim_slope", "... the slope carried into the blend (jump / slope)",
         lambda: check_negpow_rim(W, X)[0][1], 0.0, 0.2),
        ("negpow_rim_flat", "... and constant past NegPowRmax (spread / value)",
         lambda: check_negpow_rim(W, X)[0][2], 0.0, 1e-9),
        ("inlet_outlet", "FreshInlet/Outlet, a bump carried out: max |VolErr|, |ResinVolErr|",
         lambda: max(check_inlet_outlet(W, X, nx=100)[0][:2]), 0.0, 1e-12),
        ("inlet_outlet_left", "the same: film uniform again, c untouched, after the bump left",
         lambda: max(check_inlet_outlet(W, X, nx=100)[0][2:]), 0.0, 1e-3),
        ("inlet_steps", "FreshInlet under step control: the film behind the waves is the inlet's, extrap or not",
         lambda: check_inlet_steps(W, X)[0], 0.0, 1e-9),
        ("solute_balance", "... drying: max |VolErr|, |ResinVolErr| (UTOPIA, Koren, adaptive dt, no c)",
         lambda: open_balance([dict(variant=v) for v in ("UTOPIA", "Koren", "adaptive", "none")]),
         0.0, 1e-12),
        ("solute_balance_2d", "the same in 2-D: uniform in y; open on all four sides (corners)",
         lambda: open_balance([dict(twoD=True), dict(variant="Koren", twoD=True),
                               dict(nx=24, dt=5e-4, corners=True),
                               dict(variant="none", nx=24, dt=5e-4, corners=True)]), 0.0, 1e-12),
        ("wall_balance", "closed box, gravity + spin toward Symmetry walls: |VolErr|, 4 schemes, 1-D",
         lambda: check_wall_balance(W, X, False)[0], 0.0, 1e-12),
        ("wall_balance_2d", "the same in 2-D, every edge and corner (with the centrifugal force)",
         lambda: check_wall_balance(W, X, True)[0], 0.0, 1e-12),
        ("wall_balance_pinned", "the same toward a Pinning wall (EdgeBump), 1-D: |VolErr|",
         lambda: check_wall_balance(W, X, False, "Xmin")[0], 0.0, 1e-12),
        ("wall_balance_pinned_2d", "... and in 2-D, pinned at Ymin",
         lambda: check_wall_balance(W, X, True, "Ymin", schemes=("Koren", "KK"))[0], 0.0, 1e-12),
        ("wall_balance_slip", "the closed boxes with Navier slip (lam = 3 um): |VolErr|, 1-D, 2-D, pinned",
         lambda: max(check_wall_balance(W, X, False, slip=3e-6)[0], check_wall_balance(W, X, True, slip=3e-6)[0],
                     check_wall_balance(W, X, False, "Xmin", slip=3e-6)[0],
                     check_wall_balance(W, X, True, "Ymin", schemes=("Koren", "KK"), slip=3e-6)[0]), 0.0, 1e-12),
        ("wall_balance_cz", "ConcZ closed box, every term (body forces toward the walls): volume, 1-D, 2-D",
         lambda: max(check_wall_balance_cz(W, X, t, False, scheme=sc)[0][0]
                     for t, sc in ((False, "Koren"), (False, "QUICK"), (True, "Koren"))), 0.0, 1e-12),
        ("wall_balance_cz_solute", "... its solute, without and with evaporation",
         lambda: max(check_wall_balance_cz(W, X, t, ev, scheme=sc)[0][1]
                     for t, sc in ((False, "Koren"), (False, "QUICK"), (True, "Koren"))
                     for ev in (False, True)), 0.0, 1e-11),
        ("conc_overshoot", "a front c = 0.99 | 0.3 carried by the flow (UTOPIA, Central4; UTOPIA 2-D): c > 1 moved, |ResinVolErr|",
         lambda: conc_overshoot([("UTOPIA", 0.4, False), ("Central4", 0.4, False), ("UTOPIA", 0.4, True)]),
         0.0, 1e-12),
        ("conc_overshoot_koren", "... Koren at Courant 1.5 (limiter frozen at the iterate as solved): |ResinVolErr|",
         lambda: conc_overshoot([("Koren", 1.5, False)]), 0.0, 1e-12),
        ("conc_drying", "the front 0.9 | 0.3 on a film drying as it is carried (UTOPIA, Koren; UTOPIA 2-D): |ResinVolErr|",
         lambda: conc_drying([("UTOPIA", False), ("Koren", False), ("UTOPIA", True)]), 0.0, 1e-12),
        ("conc_uniform", "a uniform c in a closed box, nozzle, strong gravity (and spin, 1-D): max |c - c0|, 1-D and 2-D",
         lambda: max(check_conc_uniform(W, X, t)[0] for t in (False, True)), 0.0, 1e-12),
        ("conc_undershoot", "a front 0.7 | 0.005 (UTOPIA, KK, Central4; UTOPIA 2-D): c < 0 filled, |ResinVolErr|",
         lambda: conc_undershoot([("UTOPIA", 0.4, False), ("KK", 0.4, False), ("Central4", 0.4, False),
                                  ("UTOPIA", 0.4, True)]), 0.0, 1e-12),
        ("conc_undershoot_cz", "... ConcZ (UTOPIA, 1-D): c < 0 filled, |ResinVolErr|",
         lambda: conc_undershoot([("UTOPIA", 0.4, False)], cz=True), 0.0, 1e-12),
        ("spin_balance", "1-D closed box spinning: |VolErr|, |ResinVolErr| count the outflow into y",
         lambda: check_spin_balance(W, X)[0], 0.0, 1e-12),
        ("spin_arm_balance", "frozen arm on a patterned periodic substrate, drying, 1-D and 2-D: |VolErr|, |ResinVolErr|",
         lambda: check_spin_arm_balance(W, X)[0], 0.0, 1e-12),
        ("spin_arm_balance_cz", "the same with ConcZ: |VolErr|, |ResinVolErr|",
         lambda: check_spin_arm_balance(W, X, cz=True)[0], 0.0, 1e-12),
        ("arm_cz_vs_wm_1d", "frozen arm over a patterned periodic substrate: ConcZ against well-mixed (Central2), the difference, order in dx (60, 120)",
         lambda: order(check_arm_cz_vs_wm(W, X, False, nx=60)[0], check_arm_cz_vs_wm(W, X, False, nx=120)[0]), 1.8, 2.5),
        ("arm_cz_vs_wm_2d", "the same in 2-D on a film with waves, order in dx (16, 32)",
         lambda: order(check_arm_cz_vs_wm(W, X, True, nx=16)[0], check_arm_cz_vs_wm(W, X, True, nx=32)[0]), 1.8, 2.5),
        ("nozzle_balance", "a nozzle in a closed box, adaptive dt, and on a turning arm thickening the film 100x: |VolErr|",
         lambda: max(nozzle_balance(False)[0], nozzle_balance(True)[0], nozzle_balance("thick")[0]), 0.0, 1e-12),
        ("nozzle_solute", "... |ResinVolErr| counts the solute that came with it",
         lambda: max(nozzle_balance(False)[1], nozzle_balance(True)[1], nozzle_balance("thick")[1]), 0.0, 1e-12),
        ("nozzle_supplied", "the same, the liquid supplied at Source.Conc (ConcType \"supplied\"; stagnated steps cut): |VolErr|, |ResinVolErr|",
         lambda: max(max(nozzle_supplied(t)[0] for t in (False, True, "thick")),
                     max(nozzle_supplied(t)[1] for t in (False, True, "thick"))), 0.0, 1e-12),
        ("nozzle_mixing", "liquid at Source.Conc on a film that does not flow: c = (h0 c0 + S t cs) / (h0 + S t), 1-D, 2-D",
         lambda: nozzle_mixing(), 0.0, 1e-12),
        ("leveling_logout_times", "LogSchedule with ExactTimes: |output time - listed| / listed",
         lambda: leveling_logout()[0], 0.0, 1e-12),
        ("leveling_logout", "... decay rate at each of the 141 outputs, 64 cells (as at a fixed dt)",
         lambda: leveling_logout()[1], 0.0, 2e-3),
        ("leveling_adaptive", "adaptive dt: decay at the reported times, |time shift| / t",
         lambda: leveling_adaptive()[0], 0.0, 5e-4),
        ("leveling_adaptive_clock", "... |time run - sum of the steps solved| / time run",
         lambda: leveling_adaptive()[1], 0.0, 1e-12),
        ("leveling_adaptive_cz", "the same with ConcZ: |time shift| / t",
         lambda: leveling_adaptive("CZ")[0], 0.0, 5e-4),
        ("leveling_adaptive_cz_clock", "... clock = sum of the steps solved",
         lambda: leveling_adaptive("CZ")[1], 0.0, 1e-12),
        ("nozzle_arm", "rotating nozzle: where the liquid lands (steady turn, stop)",
         lambda: check_nozzle_arm(W, X)[0], 0.0, 2e-3),
        ("nozzle_area", "2-D nozzle on square and on long thin cells: |supplied / (InletRate pi R^2 t) - 1|",
         lambda: check_nozzle_area(W, X)[0], 0.0, 1e-2),
        ("slab_cz", "ConcZ profile against the slab series, Nz = 20",
         lambda: check_slab_cz(W, X, nz=20)[0], 0.0, 1e-3),
    ]


W = X = None


def main():
    global W, X
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--only", action="append", help="run only this check (repeatable)")
    args = ap.parse_args()
    X = os.path.abspath(args.exe)
    W = args.workdir
    shutil.rmtree(W, ignore_errors=True)
    bad = 0
    for name, what, fn, lo, hi in plan():
        if args.only and name not in args.only:
            continue
        try:
            v = fn()
        except Exception as e:          # a failed run surfaces as a None result
            print("FAIL %-14s %s: %s" % (name, what, e))
            bad += 1
            continue
        ok = lo <= v <= hi
        bad += not ok
        print("%s %-14s %-62s %.3g  (allowed %g .. %g)" % ("ok  " if ok else "FAIL", name, what, v, lo, hi))
    print("%d failure(s)" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
