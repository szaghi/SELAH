#!/usr/bin/env python3
"""The coefficients of SELAH's Nordsieck form (#11, phase 5), in exact rationals, and a check of the method.

The Nordsieck array of order q holds z_j = h^j y^(j) / j!, j = 0 .. q. A step predicts z by the Pascal matrix,
z_j <- sum_{i >= j} C(i, j) z_i, then corrects z = z_pred + l Delta, Delta = h f(y) - z_pred[1] (l_1 = 1), so that
the corrected value solves y = E + gamma f(y), E = y_pred - l_0 z_pred[1], gamma = h l_0 (fixed coefficients: a step
change rescales z_j by eta^j; Byrne & Hindmarsh 1975, Gear 1971). The vectors l:

- Adams of order q: the coefficients of Lambda(x) = int_{-1}^{x} prod_{i=1}^{q-1} (s + i) ds / (q - 1)!;
- BDF of order q: the coefficients of prod_{i=1}^{q} (1 + x / i), divided by its x coefficient (so that l_1 = 1).

The error constant C_{p} of an LMM y_{n+1} = sum a_j y_{n+1-j} + h sum b_j f_{n+1-j} is its residual on t^p / p! at
t_{n+1} = 0, h = 1 (SELAH's am-(q-1) for Adams of order q, bdf-q for BDF). With h^{q+1} y^(q+1) = q! l_q Delta the
local error estimates at the orders q - 1, q, q + 1 are C^{(q-1)}_q q! z_q, C^{(q)}_{q+1} q! l_q Delta and
C^{(q+1)}_{q+2} q! l_q (Delta_n - Delta_{n-1}).

The check, in exact rationals: (1) polynomials of degree <= q are reproduced exactly through a random +-30 % step
sequence (linear f = p'(t), so the corrector is exact); (2) at a constant step the method equals the LMM (am-(q-1),
bdf-q) started from the same exact history, on y' = -y; (3) the observed order on y' = -y at a constant step.

Usage: python3 notes/nordsieck-check.py [--fortran]   (--fortran prints the l vectors and constants as literals)
"""

from fractions import Fraction as F
from math import comb, factorial
import random
import sys


def polymul(p, r):
    out = [F(0)] * (len(p) + len(r) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(r):
            out[i + j] += a * b
    return out


def adams_l(q):
    p = [F(1)]
    for i in range(1, q):
        p = polymul(p, [F(i), F(1)])                       # (s + i)
    # integral from -1 to x: antiderivative P(x) - P(-1)
    ant = [F(0)] + [c / (k + 1) for k, c in enumerate(p)]
    at_m1 = sum(c * (-1) ** k for k, c in enumerate(ant))
    ant[0] -= at_m1
    return [c / factorial(q - 1) for c in ant]


def bdf_l(q):
    p = [F(1)]
    for i in range(1, q + 1):
        p = polymul(p, [F(1), F(1, i)])                    # (1 + x/i)
    return [c / p[1] for c in p]


def am_coeffs(k):
    """Adams-Moulton with k previous derivatives (order k + 1): a = [1], b_0..b_k (exact, by Lagrange integrals)."""
    nodes = [F(-j) for j in range(0, k + 1)]               # f at t_{n+1-j}, t_{n+1} = 0, h = 1; interval [-1, 0]
    b = []
    for j in range(k + 1):
        p = [F(1)]
        den = F(1)
        for m in range(k + 1):
            if m != j:
                p = polymul(p, [-nodes[m], F(1)])
                den *= nodes[j] - nodes[m]
        ant = [F(0)] + [c / (i + 1) for i, c in enumerate(p)]
        val = sum(c * F(0) ** i if i else c for i, c in enumerate(ant)) - sum(c * F(-1) ** i for i, c in enumerate(ant))
        b.append(val / den)
    return [F(1)], b


def bdf_coeffs(k):
    """BDF-k: y_{n+1} = sum_{j=1}^k a_j y_{n+1-j} + h beta f_{n+1}."""
    # sum_{j=1}^k (1/j) nabla^j y_{n+1} = h f_{n+1}
    alpha = [F(0)] * (k + 1)                               # coefficients of y_{n+1-m}
    for j in range(1, k + 1):
        for m in range(j + 1):
            alpha[m] += F(1, j) * comb(j, m) * (-1) ** m
    beta = 1 / alpha[0]
    a = [-alpha[m] * beta for m in range(1, k + 1)]
    return a, [beta] + [F(0)] * k


def error_constant(a, b, p):
    """Residual of y_{n+1} = sum a_j y_{n+1-j} + h sum b_j f_{n+1-j} on t^p/p! at t_{n+1} = 0, h = 1."""
    r = F(0)
    for j, aj in enumerate(a, start=1):
        r -= aj * F(-j) ** p / factorial(p)
    for j, bj in enumerate(b):
        r -= bj * (F(-j) ** (p - 1) if (p - 1) > 0 or j > 0 else F(1)) / factorial(p - 1)
    return r


def method(family, q):
    if family == 'adams':
        a, b = am_coeffs(q - 1)
        return adams_l(q), a, b
    a, b = bdf_coeffs(q)
    return bdf_l(q), a, b


def pascal(z):
    z = list(z)
    q = len(z) - 1
    for k in range(q):
        for j in range(q - 1, k - 1, -1):
            z[j] += z[j + 1]
    return z


def step(z, l, h, f, t_new):
    """One step of the fixed-coefficient Nordsieck method (z already scaled to h), the corrector solved exactly for
    a linear f(t, y) = c y + g(t): y = E + gamma f(t, y)."""
    zp = pascal(z)
    gamma = h * l[0]
    E = zp[0] - l[0] * zp[1]
    c, g = f
    y = (E + gamma * g(t_new)) / (1 - gamma * c)
    delta = h * (c * y + g(t_new)) - zp[1]
    return [zp[j] + l[j] * delta for j in range(len(z))]


def check_polynomial(family, q, seed=1):
    rnd = random.Random(seed)
    coef = [F(rnd.randint(-9, 9), rnd.randint(1, 9)) for _ in range(q + 1)]   # p(t) of degree q
    p = lambda t: sum(c * t ** i for i, c in enumerate(coef))
    def dk(t, k):                                          # p^(k)(t)
        return sum(c * F(factorial(i), factorial(i - k)) * t ** (i - k) for i, c in enumerate(coef) if i >= k)
    l, _, _ = method(family, q)
    t, h = F(0), F(1, 10)
    z = [dk(t, j) * h ** j / factorial(j) for j in range(q + 1)]
    worst = F(0)
    for n in range(40):
        eta = F(rnd.randint(70, 130), 100)                 # +-30 %
        z = [zj * eta ** j for j, zj in enumerate(z)]
        h = h * eta
        z = step(z, l, h, (F(0), lambda tt: dk(tt, 1)), t + h)
        t += h
        worst = max(worst, abs(z[0] - p(t)))
    return worst


def check_lmm_equivalence(family, q, n=20):
    """At a constant step, y' = -y: the Nordsieck method from the interpolant of the LMM's exact history equals the
    LMM (floats, to rounding)."""
    import math
    l, a, b = method(family, q)
    h = 0.05
    lam = -1.0
    ex = lambda t: math.exp(lam * t)
    k = max(len(a), len(b) - 1)
    # LMM history: y at t = 0, -h, .., f at 0, -h, ..
    ys = {j: ex(-j * h) for j in range(k + q + 2)}
    # Nordsieck array: the polynomial interpolating the same history the LMM uses
    # Adams: y_n and f at t_n .. t_{n-q+1}; BDF: y at t_n .. t_{n-q}
    import numpy as np
    if family == 'adams':
        rows, rhs = [], []
        rows.append([1.0] + [0.0] * q); rhs.append(ys[0])
        for j in range(q):
            tt = -j * h
            rows.append([0.0] + [m * tt ** (m - 1) if m > 0 else 0.0 for m in range(1, q + 1)]); rhs.append(lam * ys[j])
    else:
        rows, rhs = [], []
        for j in range(q + 1):
            tt = -j * h
            rows.append([tt ** m for m in range(q + 1)]); rhs.append(ys[j])
    c = np.linalg.solve(np.array(rows), np.array(rhs))   # polynomial coefficients in t
    z = [c[j] * h ** j for j in range(q + 1)]
    lf = [float(x) for x in l]
    # LMM, floats
    yh = [ys[j] for j in range(k + 1)]                     # y_n, y_{n-1}, ..
    fh = [lam * ys[j] for j in range(k + 1)]
    af = [float(x) for x in a]; bf = [float(x) for x in b]
    worst = 0.0
    for _ in range(n):
        zp = pascal(z)
        gamma = h * lf[0]
        E = zp[0] - lf[0] * zp[1]
        y = E / (1 - gamma * lam)
        delta = h * lam * y - zp[1]
        z = [zp[j] + lf[j] * delta for j in range(q + 1)]
        # LMM step
        expl = sum(af[j] * yh[j] for j in range(len(af))) + h * sum(bf[j + 1] * fh[j] for j in range(len(bf) - 1))
        ynew = expl / (1 - h * bf[0] * lam)
        yh = [ynew] + yh[:-1]
        fh = [lam * ynew] + fh[:-1]
        worst = max(worst, abs(z[0] - ynew))
    return worst


def observed_order(family, q):
    import math
    l, _, _ = method(family, q)
    lf = [float(x) for x in l]
    errs = []
    for h in (0.1, 0.05):
        z = [h ** j * (-1) ** j / factorial(j) for j in range(q + 1)]    # exact start, y = e^-t
        t = 0.0
        while t < 1.0 - 1e-12:
            zp = pascal(z)
            E = zp[0] - lf[0] * zp[1]
            y = E / (1 + h * lf[0])
            delta = -h * y - zp[1]
            z = [zp[j] + lf[j] * delta for j in range(q + 1)]
            t += h
        errs.append(abs(z[0] - math.exp(-t)))
    return math.log(errs[0] / errs[1]) / math.log(2), errs


if __name__ == '__main__':
    fortran = '--fortran' in sys.argv
    for family, qmax in (('adams', 12), ('bdf', 5)):
        for q in range(1, qmax + 1):
            l, a, b = method(family, q)
            cq1 = error_constant(a, b, q + 1)
            assert all(error_constant(a, b, p) == 0 for p in range(1, q + 1)), (family, q)
            if fortran:
                print(f'{family} {q}: l = ' + ', '.join(f'{float(x):.36e}_R_P' for x in l) + f'; C = {float(cq1):.36e}')
                continue
            ex = check_polynomial(family, q)
            eq = check_lmm_equivalence(family, q)
            p, errs = observed_order(family, q)
            print(f'{family:5s} q={q:2d} l0={str(l[0]):>22s} C_q+1={float(cq1): .3e}  poly exact: {ex == 0}  '
                  f'vs LMM {eq:.1e}  order {p:.2f}')
