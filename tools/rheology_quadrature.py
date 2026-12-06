#!/usr/bin/env python3
"""The accuracy of the quadrature of the rheology factors.

    python3 tools/rheology_quadrature.py --workdir /tmp/rq [--cxx c++]

f_G = 3 int_0^1 x^2 g dx and f_T = 2 int_0^1 x g dx, g the fluidity at
|T + u x| (Rheology.h), are taken by 12-point Gauss-Legendre quadrature on
each side of the point where |T + u x| is smallest. This compiles a small
program around Rheology.h, has it evaluate the integrals over a sweep of
stress states, and compares them with a reference made here: the same
integrals with 400 nodes on each piece, graded toward the stress minimum
(x = end + L xi^2), where the fluidity of Ellis has its kink and that of
Carreau its knee; the fluidity of Carreau by bracketed root finding in
ln(gdot). (The reference agrees with one in 30 digits, mpmath.quad, to
1e-12 on these states.)

The states, u = (1, 0) and T:
    T0        T = 0: the stress from 0 at the surface
    Tpos      T = (0.3, 0): no zero in the film
    Tneg      T = (-0.5, 0): the stress through zero at mid-depth
    2d_small  T = (-0.5, 1e-3): its minimum 1e-3, in 2-D
    2d_big    T = (-0.5, 0.1)
Ellis with E |u| (the wall stress over tau_1/2) from 0.1 to 1000 and alpha
1.5, 2, 2.6, 3.5; Carreau with Wi |u| from 0.1 to 1e4, n 0.2, 0.4, 0.7 and
beta (mu_inf/mu_0) 0 and 0.01. It prints, for each law and exponent, the
largest relative error of f_G and f_T over the states.

numpy and scipy are needed; a C++17 compiler.

Copyright 2017-2026 Suguru Shiratori, Tokyo City University
SPDX-License-Identifier: Apache-2.0
"""
import argparse
import math
import os
import subprocess

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "yuzen", "src", "model")

PROGRAM = r'''
#include "Rheology.h"
#include <cstdio>
int main()
{
	char m[16]; double a, b, c, T0, T1, u0, u1; int dim;
	while(std::scanf("%15s %lf %lf %lf %lf %lf %lf %lf %d", m, &a, &b, &c, &T0, &T1, &u0, &u1, &dim) == 9)
	{
		yuzen::Rheology r;
		if(m[0] == 'E') r.SetEllis(a, b); else r.SetCarreau(a, b, c);
		const double T[2] = {T0, T1}, u[2] = {u0, u1};
		double I1, I2;
		r.Integrals(T, u, dim, 1.0, I1, I2);
		std::printf("%.17e %.17e\n", I1, I2);
	}
}
'''

STATES = {"T0": ((0.0, 0.0), 1), "Tpos": ((0.3, 0.0), 1), "Tneg": ((-0.5, 0.0), 1),
          "2d_small": ((-0.5, 1e-3), 2), "2d_big": ((-0.5, 0.1), 2)}


def g_ellis(s, E, alpha):
    return 1.0 + (E * s) ** (alpha - 1.0)


def g_carreau(s, Wi, n, beta):
    if s == 0:
        return 1.0
    m = lambda gd: beta + (1.0 - beta) * (1.0 + (Wi * gd) ** 2) ** (0.5 * (n - 1.0))
    f = lambda t: math.log(m(math.exp(t))) + t - math.log(s)
    t = brentq(f, math.log(s) - 1.0, (abs(math.log(s)) + 10.0) / n + 10.0, xtol=1e-15, rtol=1e-15)
    return 1.0 / m(math.exp(t))


def reference(g, T, u, dim, nodes=400):
    """The integrals with nodes graded toward the stress minimum on each piece."""
    uu = sum(u[i] ** 2 for i in range(dim))
    tu = sum(T[i] * u[i] for i in range(dim))
    xs = -tu / uu if uu > 0 else -1.0
    pieces = [(0.0, xs, "hi"), (xs, 1.0, "lo")] if 0 < xs < 1 else [(0.0, 1.0, "lo" if xs <= 0 else "hi")]
    x0, w0 = np.polynomial.legendre.leggauss(nodes)
    x0, w0 = 0.5 * (x0 + 1.0), 0.5 * w0
    I1 = I2 = 0.0
    for a, b, toward in pieces:
        L = b - a
        for xi, wi in zip(x0, w0):
            x = a + L * xi * xi if toward == "lo" else b - L * xi * xi
            wt = wi * L * 2.0 * xi
            s = math.sqrt(sum((T[i] + u[i] * x) ** 2 for i in range(dim)))
            gv = g(s)
            I1 += wt * x * gv
            I2 += wt * x * x * gv
    return I1, I2


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--cxx", default="c++")
    args = ap.parse_args()
    os.makedirs(args.workdir, exist_ok=True)
    cpp = os.path.join(args.workdir, "quadrature.cpp")
    exe = os.path.join(args.workdir, "quadrature")
    with open(cpp, "w", encoding="utf-8") as f:
        f.write(PROGRAM)
    subprocess.run([args.cxx, "-O2", "-std=c++17", "-ffp-contract=off", "-I", SRC, cpp, "-o", exe], check=True)
    cases = []
    for alpha in (1.5, 2.0, 2.6, 3.5):
        for Eu in (0.1, 1.0, 10.0, 100.0, 1000.0):
            for st in STATES:
                cases.append(("E", Eu, alpha, 0.0, st))
    for n in (0.2, 0.4, 0.7):
        for beta in (0.0, 0.01):
            for Wu in (0.1, 1.0, 10.0, 100.0, 1e3, 1e4):
                for st in STATES:
                    cases.append(("C", Wu, n, beta, st))
    lines = []
    for m, a, b, c, st in cases:
        (T, dim), u = STATES[st], (1.0, 0.0)
        lines.append("%s %r %r %r %r %r %r %r %d" % (m, a, b, c, T[0], T[1], u[0], u[1], dim))
    out = subprocess.run([exe], input="\n".join(lines) + "\n", capture_output=True, text=True,
                         encoding="utf-8", check=True).stdout.split("\n")
    worst = {}
    for (m, a, b, c, st), line in zip(cases, out):
        I1, I2 = map(float, line.split())
        (T, dim), u = STATES[st], (1.0, 0.0)
        g = (lambda s: g_ellis(s, a, b)) if m == "E" else (lambda s: g_carreau(s, a, b, c))
        r1, r2 = reference(g, T, u, dim)
        e = max(abs(I1 - r1) / r1, abs(I2 - r2) / r2)
        key = ("Ellis alpha %g" % b) if m == "E" else ("Carreau n %g beta %g" % (b, c))
        if e >= worst.get(key, (0.0,))[0]:
            worst[key] = (e, a, st)
    for key in sorted(worst):
        e, a, st = worst[key]
        print("%-26s largest error %.1e  (at %s |u| = %g, %s)"
              % (key, e, "E" if key.startswith("Ellis") else "Wi", a, st))


if __name__ == "__main__":
    main()
