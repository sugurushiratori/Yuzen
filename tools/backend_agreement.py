#!/usr/bin/env python3
"""Run representative cases with each linear-solver backend and compare.

    python3 tools/backend_agreement.py --exe build/bin/yuzen --workdir /tmp/ba

The same input is run twice, once with Backend = "eigen" and once with
Backend = "amgcl" for both the film-height and the concentration equation,
on one thread, and the two results are compared: every physical column of
the last field file and of History.dat, relative to the largest value of
the column, must agree to TOL; the conservation errors (VolErr,
ResinVolErr), which are rounding, must both stay below ABS_BALANCE. The two
backends stop their iterations at different points inside the same
tolerance, so the answers differ by about that tolerance and no more; a
backend that solved a different system, dropped a boundary row or lost
solute would show far more.

The cases cover the well-mixed model in one and two dimensions with every
term but the disjoining pressure (allphys_*), and the CZ model in one and
two dimensions; and the terms of 1.1 (VARIANTS): allphys_2d_reg with a
Carreau viscosity and the full curvature, with an Ellis viscosity and the
arm frozen, with the Coriolis factors under a schedule of the rate that
reverses it, and the shipped spin_patch_1d (frozen arm, schedule, 1-D). Needs a build with AMGCL (-DYUZEN_WITH_AMGCL=ON); ctest
registers it as backend_agreement only then.

Then a breakdown of AMGCL's BiCGStab, which AMGCL reports by throwing
("Zero rho in BiCGStab"), is made to happen (YUZEN_FAULT_AMGCL=k:m: m solves
from the k-th throw) in a well-mixed and a CZ case (FAULTS). The run must not
stop: each system that broke down is solved with the eigen backend instead,
and amgcl is skipped for the solves after it, so no step is cut. The run
reaches EndTime with its balances within ABS_BALANCE and its fields within
FAULT_TOL of the run without the breakdowns (they differ only by what the two
backends leave within the solver tolerance), and Warnings.txt names the
breakdown and the eigen backend that took over.

Copyright 2017-2026 Suguru Shiratori, Tokyo City University
SPDX-License-Identifier: Apache-2.0
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = os.path.join(os.path.dirname(HERE), "cases")

#  (case, EndTime or None for the case's own); concz_2d is cut short, it is
#  the expensive one
PLAN = [("leveling_1d_reg", None),
        ("allphys_1d_reg", None),
        ("concz_1d_reg", None),
        ("allphys_2d_reg", None),
        ("concz_2d", "5e-4")]

#  The terms of 1.1, on top of a shipped case: (name, case, EndTime, keys
#  set as (table, key, TOML value)). With a viscosity law the Jacobian
#  reaches 21 points in 2-D; the full curvature; the arm frozen; the
#  Coriolis factors under a rotation schedule (the shipped spin_patch_1d
#  has the frozen arm and a schedule in 1-D). On 20 x 20 cells to 0.1 s:
#  the 2-D variants of 40 x 40 to 0.3 s took two to three minutes each.
VARIANTS = [("carreau_full_2d", "allphys_2d_reg", "0.1",
             [("Grid", "Nx", "20"), ("Grid", "Ny", "20"),
              ("Fluid.Rheology", "Model", '"Carreau"'), ("Fluid.Rheology", "TimeConstant", "1.0"),
              ("Fluid.Rheology", "PowerIndex", "0.5"),
              ("Physics.LaplacePressure", "Curvature", '"full"')]),
            ("ellis_arm_2d", "allphys_2d_reg", "0.1",
             [("Grid", "Nx", "20"), ("Grid", "Ny", "20"),
              ("Fluid.Rheology", "Model", '"Ellis"'), ("Fluid.Rheology", "HalfStress", "0.1"),
              ("Fluid.Rheology", "Alpha", "2.5"), ("Physics.Centrifugal", "RotationRate", "15.0"),
              ("Physics.Centrifugal", "Arm", "0.01"), ("Physics.Centrifugal", "ArmDirection", "0.5")]),
            ("coriolis_sched_2d", "allphys_2d_reg", "0.1",
             [("Grid", "Nx", "20"), ("Grid", "Ny", "20"),
              ("Fluid.Viscosity", "Exponent", "0.0"),
              ("Physics.Centrifugal", "RotationRate", "0.0"), ("Physics.Centrifugal", "Coriolis", "true"),
              ("Physics.Centrifugal.Schedule", "Times", "[0.0, 0.03, 0.1]"),
              ("Physics.Centrifugal.Schedule", "Rates", "[2.0, -3.0, 1.0]")]),
            ("spin_patch_1d", "spin_patch_1d", "1.0", [])]

TOL = 1e-7              # physical columns, relative to the column's scale
#  The velocities of spin_patch_1d: on 2-um lines at a pitch of 100 um the
#  velocity is the third derivative of h + s over cells of 0.5 um, and the
#  two backends' answers, which agree to 1e-13 in h, give velocities 2e-7
#  apart, alternating from face to face
VEL_TOL = {"spin_patch_1d": 1e-6}
FAULT_TOL = 1e-5        # the same, a run with breakdowns against one without
#  (case, YUZEN_FAULT_AMGCL): the breakdowns made to happen
FAULTS = [("allphys_2d_reg", "30:2"),
          ("concz_1d_reg", "40:3"),
          #  breakdowns again after amgcl was tried again: the back-off
          #  doubles (16, then 32 solves on eigen)
          ("allphys_2d_reg", "30:40")]
ABS_BALANCE = 1e-11     # VolErr, ResinVolErr: absolute, both runs
BALANCE = {"VolErr", "ResinVolErr"}
#  How the solve went, not what it found: reported, not judged
DIAG = {"NK_iter", "NK_resid", "BCG_iter", "BCG_resid"}


def with_keys(text, keys):
    """The case with each (table, key, value) set: replaced where the table
    has the key, added under its header where it has not, the table added
    at the end where there is none."""
    for table, key, value in keys:
        head = "[%s]" % table
        m = re.search(r"^%s\s*\n" % re.escape(head), text, flags=re.M)
        if not m:
            text = text.rstrip("\n") + "\n\n%s\n%s = %s\n" % (head, key, value)
            continue
        nxt = re.search(r"^\[", text[m.end():], flags=re.M)
        body_end = m.end() + (nxt.start() if nxt else len(text) - m.end())
        body = text[m.end():body_end]
        body, n = re.subn(r"^%s\s*=[^\n]*$" % re.escape(key), "%s = %s" % (key, value), body, count=1, flags=re.M)
        if n == 0:
            body = "%s = %s\n" % (key, value) + body
        text = text[:m.end()] + body + text[body_end:]
    return text


def with_backend(text, backend, end_time):
    """The case with Backend set in both LinearSolver blocks (added to each
    block, or the block created) and, if given, a shorter EndTime."""
    for blk in ("Numerics.HeightEquation.LinearSolver", "Numerics.ConcEquation.LinearSolver"):
        head = "[%s]" % blk
        if re.search(r"^%s\s*$" % re.escape(head), text, flags=re.M):
            text = re.sub(r"^(%s\s*\n)(?:Backend = [^\n]*\n)?" % re.escape(head),
                          lambda m: m.group(1) + 'Backend = "%s"\n' % backend,
                          text, count=1, flags=re.M)
        else:
            text = text.rstrip("\n") + '\n\n%s\nBackend = "%s"\n' % (head, backend)
    if end_time:
        text, n = re.subn(r"^EndTime = [^\n]*$", "EndTime = " + end_time, text, count=1, flags=re.M)
        assert n == 1
    return text


def run(exe, d, name, text, env_extra=None):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, name + ".toml"), "w", encoding="utf-8") as f:
        f.write(text)
    for dat in set(re.findall(r'"([^"]+\.dat)"', text)):
        if os.path.exists(os.path.join(CASES, dat)):
            shutil.copy(os.path.join(CASES, dat), d)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    env.update(env_extra or {})
    r = subprocess.run([exe, name + ".toml"], cwd=d, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", env=env, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError("%s in %s ended rc=%d:\n%s" % (name, d, r.returncode, (r.stdout + r.stderr)[-1500:]))
    jobs = [p for p in glob.glob(os.path.join(d, "*")) if os.path.isfile(os.path.join(p, "History.dat"))]
    assert len(jobs) == 1, jobs
    return jobs[0]


def table(path):
    with open(path, encoding="utf-8") as f:
        head = [h.split("[")[0].strip() for h in f.readline().lstrip("#").rstrip("\n").split("\t")]
        rows = [[float(x) for x in line.split()] for line in f if line.strip()]
    return head, rows


def compare(pa, pb):
    """{column: (difference over scale, largest |value| of either run)}"""
    ha, ra = table(pa)
    hb, rb = table(pb)
    if ha != hb or len(ra) != len(rb):
        return None
    out = {}
    for j, name in enumerate(ha):
        if not name:
            continue
        a = [r[j] for r in ra]
        b = [r[j] for r in rb]
        scale = max(max(abs(x) for x in a), max(abs(x) for x in b))
        d = max(abs(x - y) for x, y in zip(a, b))
        out[name] = (d / scale if scale > 0 else 0.0, scale)
    return out


def check_fault(args, case, fault, ref):
    """The case with breakdowns made to happen, against ref (without)."""
    end = dict(PLAN)[case]
    src = open(os.path.join(CASES, case + ".toml"), encoding="utf-8").read()
    d = os.path.join(args.workdir, case, "amgcl-fault-" + fault.replace(":", "_"))
    shutil.rmtree(d, ignore_errors=True)
    tag = "%s breakdown %s" % (case, fault)
    try:
        got = run(args.exe, d, case, with_backend(src, "amgcl", end), {"YUZEN_FAULT_AMGCL": fault})
    except RuntimeError as e:
        print("FAIL %-16s %s" % (tag, e))
        return 1
    problems, worst, worst_col = [], 0.0, ""
    try:
        warn = open(os.path.join(got, "Warnings.txt"), encoding="utf-8").read()
    except OSError:
        warn = ""
    if 'LinearSolver (amgcl): "Zero rho in BiCGStab' not in warn:
        problems.append("Warnings.txt does not name the breakdown")
    if "solved with the eigen backend instead" not in warn:
        problems.append("Warnings.txt does not say that eigen took over")
    #  The last field file both runs wrote (the run without may write one
    #  more, at the end of a step that passed EndTime after an output time)
    fa = sorted(glob.glob(os.path.join(ref, "field*.dat")))
    fb = sorted(glob.glob(os.path.join(got, "field*.dat")))
    both = sorted(set(os.path.basename(p) for p in fa) & set(os.path.basename(p) for p in fb))
    if len(both) < 2:
        problems.append("no field file after the first in both runs")
    else:
        c = compare(os.path.join(ref, both[-1]), os.path.join(got, both[-1]))
        if c is None:
            problems.append("%s: layout differs" % both[-1])
        else:
            for col, (rel, _) in c.items():
                if col in ("Time", "time"):
                    continue
                if rel > worst:
                    worst, worst_col = rel, "%s %s" % (both[-1], col)
                if rel > FAULT_TOL:
                    problems.append("%s %s differs by %.2e of its scale" % (both[-1], col, rel))
    head, rows = table(os.path.join(got, "History.dat"))
    href, rref = table(os.path.join(ref, "History.dat"))
    end_ref = float(re.search(r"^EndTime = ([^\n]*)$", with_backend(src, "amgcl", end), re.M).group(1))
    if rows[-1][0] < end_ref * (1 - 1e-9):
        problems.append("ended at t = %.6e, before EndTime %.6e" % (rows[-1][0], end_ref))
    for col in BALANCE:
        if col in head:
            v = max(abs(r[head.index(col)]) for r in rows)
            if v > ABS_BALANCE:
                problems.append("History %s reaches %.2e" % (col, v))
    if problems:
        print("FAIL %-16s %s" % (tag, "; ".join(problems)))
        return 1
    print("ok   %-16s ran through; Warnings.txt names it; largest difference from the run"
          " without %.1e (%s)" % (tag, worst, worst_col))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--exe", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--only", action="append", help="this case only (repeatable)")
    args = ap.parse_args()
    args.exe = os.path.abspath(args.exe)
    bad = 0
    clean = {}      # case -> the amgcl run, for the breakdown checks
    for case, base, end, keys in [(c, c, e, []) for c, e in PLAN] + VARIANTS:
        if args.only and case not in args.only:
            continue
        src = with_keys(open(os.path.join(CASES, base + ".toml"), encoding="utf-8").read(), keys)
        res = {}
        try:
            for be in ("eigen", "amgcl"):
                d = os.path.join(args.workdir, case, be)
                shutil.rmtree(d, ignore_errors=True)
                res[be] = run(args.exe, d, case, with_backend(src, be, end))
        except RuntimeError as e:
            print("FAIL %-16s %s" % (case, e))
            bad += 1
            continue
        problems, worst, worst_col = [], 0.0, ""
        fa = sorted(glob.glob(os.path.join(res["eigen"], "field*.dat")))
        fb = sorted(glob.glob(os.path.join(res["amgcl"], "field*.dat")))
        if [os.path.basename(p) for p in fa] != [os.path.basename(p) for p in fb]:
            problems.append("different field files written")
        for label, pa, pb in (("field", fa[-1], fb[-1]),
                              ("History", os.path.join(res["eigen"], "History.dat"),
                               os.path.join(res["amgcl"], "History.dat"))):
            c = compare(pa, pb)
            if c is None:
                problems.append("%s: layout or row count differs" % label)
                continue
            for col, (rel, scale) in c.items():
                if col in DIAG or col in ("Time", "time", "Step"):
                    continue
                if col in BALANCE:
                    if scale > ABS_BALANCE:
                        problems.append("%s %s reaches %.2e" % (label, col, scale))
                    continue
                if rel > worst:
                    worst, worst_col = rel, "%s %s" % (label, col)
                tol = VEL_TOL.get(case, TOL) if col.startswith("U") else TOL
                if rel > tol:
                    problems.append("%s %s differs by %.2e of its scale" % (label, col, rel))
        if problems:
            print("FAIL %-16s %s" % (case, "; ".join(problems)))
            bad += 1
        else:
            print("ok   %-16s largest difference %.1e (%s)" % (case, worst, worst_col))
        clean[case] = res["amgcl"]
    for case, fault in FAULTS:
        if case not in clean:
            continue
        bad += check_fault(args, case, fault, clean[case])
    print("%d failure(s)" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
