#!/usr/bin/env python3
"""Compare two result directories numerically.

usage: compare.py <runA> <runB> [--job <result-dir-name>]

Matches up History.dat (scalar time series) and the final field*.dat
(spatial distribution) and reports the largest relative error per column.
Intended as a regression check, to confirm that a change to the code has
not changed the numbers.

Copyright 2017-2026 Suguru Shiratori, Tokyo City University
SPDX-License-Identifier: Apache-2.0
"""
import sys, os, glob


def read_table(path):
    with open(path, encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        rows = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            rows.append([float(x) for x in line.split("\t")])
    return [h.strip() for h in head], rows


def reldiff(a, b):
    d = abs(a - b)
    s = max(abs(a), abs(b))
    return d if s < 1e-300 else d / s


def compare_table(pa, pb, label):
    """Compare column by column as (largest difference) / (largest absolute
    value in that column). Normalizing by the column scale avoids the
    relative error blowing up on entries close to zero. Columns are matched
    by name; returns (worst, mismatch), mismatch a list of what did not
    match up (a column in one file only, a different number of rows)."""
    ha, ra = read_table(pa)
    hb, rb = read_table(pb)
    mismatch = []
    only_a = [h for h in ha if h and h not in hb]
    only_b = [h for h in hb if h and h not in ha]
    if only_a or only_b:
        mismatch.append("column layout differs: only in A %s, only in B %s"
                        % (only_a or "-", only_b or "-"))
        print(f"  [{label}] {mismatch[-1]}; the shared columns are compared")
    if len(ra) != len(rb):
        mismatch.append(f"row count differs: {len(ra)} vs {len(rb)}")
        print(f"  [{label}] {mismatch[-1]}; the first {min(len(ra), len(rb))} are compared")
    n = min(len(ra), len(rb))
    # Iteration counts and residuals are diagnostics of how the solve
    # proceeded, not physical quantities. They may legitimately change, so
    # they are reported but excluded from the pass/fail decision.
    DIAG = {"NK_iter", "NK_resid", "BCG_iter", "BCG_resid"}
    worst = 0.0
    worst_col = ""
    diag_worst = 0.0
    for ja, name in enumerate(ha):
        if not name or name not in hb:
            continue
        jb = hb.index(name)
        scale = 0.0
        d = 0.0
        for i in range(n):
            if ja >= len(ra[i]) or jb >= len(rb[i]):
                continue
            scale = max(scale, abs(ra[i][ja]), abs(rb[i][jb]))
            d = max(d, abs(ra[i][ja] - rb[i][jb]))
        if scale > 0.0:
            r = d / scale
            if name in DIAG:
                diag_worst = max(diag_worst, r)
            elif r > worst:
                worst, worst_col = r, name
    msg = f"  [{label}] rows={n} max diff/column scale={worst:.3e}"
    msg += f"  ({worst_col})" if worst > 0 else "  (exact match)"
    if diag_worst > 0:
        msg += f"   [diagnostics (iterations/residual) diff={diag_worst:.1e}]"
    print(msg)
    return worst, mismatch


def find_job(d):
    """The result directory inside a run directory.

    Each case sets JobName to its own file name, so the directory is named
    after the case rather than being one fixed name. Find it instead of
    assuming it: the one subdirectory holding a History.dat.
    """
    if not os.path.isdir(d):
        return None
    cand = [n for n in sorted(os.listdir(d))
            if os.path.isfile(os.path.join(d, n, "History.dat"))]
    if len(cand) == 1:
        return cand[0]
    if not cand:
        return None
    print("  !! %s holds more than one result directory (%s); "
          "name one with --job" % (d, ", ".join(cand)))
    return None


def main():
    args = [x for x in sys.argv[1:] if x != "--job" and (sys.argv.index(x) == 0 or sys.argv[sys.argv.index(x) - 1] != "--job")]
    if "-h" in sys.argv or "--help" in sys.argv or len(args) < 2:
        print("usage: compare.py <runA> <runB> [--job <JobName>]")
        return 0 if ("-h" in sys.argv or "--help" in sys.argv) else 2
    a, b = args[0], args[1]
    job = None
    if "--job" in sys.argv:
        job = sys.argv[sys.argv.index("--job") + 1]
    else:
        job = find_job(a) or find_job(b)
        if job is None:
            print("  !! no result directory found under %s or %s" % (a, b))
            return 2
    da, db = os.path.join(a, job), os.path.join(b, job)
    print(f"comparing: {a}  vs  {b}")

    # Do not report "zero difference" when the directory or the target
    # files are missing. Passing over this silently makes a comparison
    # against a non-existent reference look like a pass.
    for d in (da, db):
        if not os.path.isdir(d):
            print(f"  !! directory missing: {d}")
            return 2

    worst = 0.0
    compared = 0
    mismatch = []
    for name in ("History.dat", "CalcInfo.dat"):
        pa, pb = os.path.join(da, name), os.path.join(db, name)
        if os.path.exists(pa) and os.path.exists(pb):
            w, m = compare_table(pa, pb, name)
            compared += 1
            worst = max(worst, w)
            mismatch += ["%s: %s" % (name, x) for x in m]
        elif os.path.exists(pa) or os.path.exists(pb):
            mismatch.append("%s only in %s" % (name, "A" if os.path.exists(pa) else "B"))
            print(f"  !! {mismatch[-1]}")
    fa = sorted(glob.glob(os.path.join(da, "field*.dat")))
    fb = sorted(glob.glob(os.path.join(db, "field*.dat")))
    if len(fa) != len(fb):
        mismatch.append(f"number of field files differs: {len(fa)} vs {len(fb)}")
        print(f"  !! {mismatch[-1]}; the last of each is compared")
    if fa and fb:
        w, m = compare_table(fa[-1], fb[-1], os.path.basename(fa[-1]))
        compared += 1
        worst = max(worst, w)
        mismatch += ["%s: %s" % (os.path.basename(fa[-1]), x) for x in m]

    if compared == 0:
        print("  !! no comparable files at all")
        return 2

    print(f"  => overall max diff/column scale = {worst:.3e}  ({compared} files)")
    if mismatch:
        #  A file, a column or rows that one run has and the other has not:
        #  the runs did not write the same thing, whatever the numbers say.
        print(f"  !! the two runs did not write the same files and columns ({len(mismatch)} mismatch)")
        return 1
    return 0 if worst == 0.0 else (1 if worst > 1e-10 else 0)


if __name__ == "__main__":
    sys.exit(main())
