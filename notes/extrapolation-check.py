#!/usr/bin/env python3
"""Extrapolation and deferred correction as explicit Runge-Kutta tableaux (SELAH issue #14, step 4.3, a design).

Why this script exists: extrapolation and deferred correction are Runge-Kutta methods (Ketcheson & bin Waheed 2014,
CAMCoS 9(2), 175-200): every value they compute is u^n plus dt times a linear combination of the residuals they
evaluate. Written as Butcher tableaux they run in SELAH's existing stage contract, with no new code, as long as their
stage count stays near the catalogue's cap (about 16). This script builds those tableaux in exact rational arithmetic,
writes them as JSON files and tabulates their stages, registers and memory traffic against the cap; methods-check.py
then checks each against every order condition. The members #18 took into the library (D1 = A: euler-ex-3..6,
midpoint-ex-4/6/8, idc-3/4) go to notes/methods/<name>.json, where methods-check.py --module generates them into
selah_schemes_fixed (the IDC schemes) and selah_schemes_pairs (the extrapolations, with their embedded estimates); the
others (euler-ex-2 and midpoint-ex-2, which repeat catalogue schemes, and idc-5, above the cap) stay in the subfolder
notes/methods/extrapolation/, which --module never reads (python3 -I notes/methods-check.py extrapolation/<name>).

The schemes, for a step dt from u^n:
- Euler extrapolation of order p (Hairer, Norsett & Wanner I, II.9): chain j = 1..p takes n_j = j forward-Euler steps
  of dt/n_j; the step is sum_j g_j T_j, g_j = prod_{i != j} n_j / (n_j - n_i) (the error expands in powers of dt).
  The chains share F(u^n): s = 1 + p(p - 1)/2 stages (16 for order 6).
- Midpoint (Gragg) extrapolation of order 2q: chain j = 1..q takes n_j = 2j steps of the explicit midpoint rule
  (z_1 = z_0 + h F(z_0), z_{i+1} = z_{i-1} + 2h F(z_i)), no smoothing; g_j = prod_{i != j} n_j^2 / (n_j^2 - n_i^2)
  (the error expands in even powers): s = 1 + q^2 stages (17 for order 8).
- Deferred correction of order p (IDC, Christlieb, Ong & Qiu 2010; the explicit SDC of Dutt, Greengard & Rokhlin
  2000 with equispaced nodes): M = p - 1 equal substeps, a forward-Euler prediction and K = p - 1 Euler correction
  sweeps on the error equation, the integral of the previous sweep's residuals by the interpolant through all M + 1
  nodes: s = p(p - 1) stages (20 for order 5).

Usage:
    python3 -I notes/extrapolation-check.py            write the JSONs and print the table
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / 'methods' / 'extrapolation'
LIBRARY = HERE / 'methods'
IN_LIBRARY = {'euler-ex-3', 'euler-ex-4', 'euler-ex-5', 'euler-ex-6', 'midpoint-ex-4', 'midpoint-ex-6', 'midpoint-ex-8',
              'idc-3', 'idc-4'}  # #18 D1 = A
CAP = 17


class Builder:
    """Values as u^n + dt sum_k w_k K_k over the stages created so far; a stage is K = F(value)."""

    def __init__(self) -> None:
        self.rows: list[list[Fraction]] = []   # the weights of each stage's state
        self.cache: dict[object, int] = {}

    def stage(self, state: list[Fraction], key: object = None) -> int:
        if key is not None and key in self.cache:
            return self.cache[key]
        self.rows.append(list(state))
        k = len(self.rows) - 1
        if key is not None:
            self.cache[key] = k
        return k

    def unit(self, k: int, h: Fraction) -> list[Fraction]:
        v = [Fraction(0)] * len(self.rows)
        v[k] = h
        return v


def add(*terms: tuple[Fraction, list[Fraction]]) -> list[Fraction]:
    n = max(len(v) for _, v in terms)
    out = [Fraction(0)] * n
    for c, v in terms:
        for i, x in enumerate(v):
            out[i] += c * x
    return out


def tableau(bld: Builder, final: list[Fraction]) -> tuple[list[list[Fraction]], list[Fraction]]:
    s = len(bld.rows)
    a = [[x for x in r] + [Fraction(0)] * (i - len(r)) for i, r in enumerate(bld.rows)]
    a = [r[:i] for i, r in enumerate(a)]
    b = list(final) + [Fraction(0)] * (s - len(final))
    return a, b


def euler_extrapolation(p: int):
    bld = Builder()
    k0 = bld.stage([], key='u')
    results = []
    for n in range(1, p + 1):
        h = Fraction(1, n)
        z: list[Fraction] = []
        k = k0
        for i in range(n):
            z = add((Fraction(1), z), (Fraction(1), bld.unit(k, h)))
            if i < n - 1:
                k = bld.stage(z)
        results.append((n, z))
    return combine(bld, results, 1)


def combine(bld: Builder, results, power: int):
    """The extrapolated step from every chain (order p) and from the first p - 1 (the embedded estimate, order p - 1):
    the Lagrange weights at h = 0 in the variable h^power."""
    def weights(rs):
        return [prod(Fraction(nj ** power, nj ** power - ni ** power) for ni, _ in rs if ni != nj) for nj, _ in rs]
    a, b = tableau(bld, add(*[(gj, z) for gj, (_, z) in zip(weights(results), results, strict=True)]))
    if len(results) < 2:
        return a, b, None
    lower = results[:-1]
    _, bh = tableau(bld, add(*[(gj, z) for gj, (_, z) in zip(weights(lower), lower, strict=True)]))
    return a, b, bh


def midpoint_extrapolation(q: int):
    bld = Builder()
    k0 = bld.stage([], key='u')
    results = []
    for j in range(1, q + 1):
        n = 2 * j
        h = Fraction(1, n)
        zm1: list[Fraction] = []                       # z_0 = u^n (no dt part)
        z = bld.unit(k0, h)                            # z_1 = z_0 + h F(z_0)
        for _ in range(1, n):
            k = bld.stage(z)
            zm1, z = z, add((Fraction(1), zm1), (Fraction(1), bld.unit(k, 2 * h)))
        results.append((n, z))
    return combine(bld, results, 2)


def lagrange_integrals(nodes: list[Fraction]) -> list[list[Fraction]]:
    """S[m][l] = integral over [nodes[m], nodes[m+1]] of the Lagrange basis l through every node."""
    def poly_mul(p1, p2):
        out = [Fraction(0)] * (len(p1) + len(p2) - 1)
        for i, x in enumerate(p1):
            for j, y in enumerate(p2):
                out[i + j] += x * y
        return out
    basis = []
    for jl, tl in enumerate(nodes):
        pl = [Fraction(1)]
        for i, ti in enumerate(nodes):
            if i != jl:
                pl = poly_mul(pl, [-ti / (tl - ti), 1 / (tl - ti)])
        basis.append(pl)
    def integ(pl, x0, x1):
        return sum(c * (x1 ** (i + 1) - x0 ** (i + 1)) / (i + 1) for i, c in enumerate(pl))
    return [[integ(basis[jl], nodes[m], nodes[m + 1]) for jl in range(len(nodes))] for m in range(len(nodes) - 1)]


def deferred_correction(p: int):
    big_m, big_k = p - 1, p - 1
    nodes = [Fraction(m, big_m) for m in range(big_m + 1)]
    dtau = Fraction(1, big_m)
    smat = lagrange_integrals(nodes)
    bld = Builder()
    bld.stage([], key='u')
    def kstage(sweep, m, state):
        return bld.stage(state, key='u' if m == 0 else (sweep, m))
    prev = [[] for _ in range(big_m + 1)]                 # the previous sweep's values
    vals: list[list[Fraction]] = [[]]
    for m in range(big_m):                                  # the prediction: forward Euler
        k = kstage(0, m, vals[m])
        vals.append(add((Fraction(1), vals[m]), (Fraction(1), bld.unit(k, dtau))))
    prev = vals
    for sweep in range(1, big_k + 1):
        kprev = [kstage(sweep - 1, m, prev[m]) for m in range(big_m + 1)]
        vals = [[]]
        for m in range(big_m):
            k = kstage(sweep, m, vals[m])
            terms = [(Fraction(1), vals[m]), (Fraction(1), bld.unit(k, dtau)), (Fraction(-1), bld.unit(kprev[m], dtau))]
            terms += [(Fraction(1), bld.unit(kprev[jl], smat[m][jl])) for jl in range(big_m + 1)]
            vals.append(add(*terms))
        prev = vals
    a, b = tableau(bld, prev[big_m])
    return a, b, None


def fmt(x: Fraction) -> str:
    return str(x.numerator) if x.denominator == 1 else f'{x.numerator}/{x.denominator}'


def write(name: str, title: str, source: str, order: int, a, b, bh=None, embedded=0) -> int:
    s = len(b)
    c = [sum(r, Fraction(0)) for r in a]
    data = {'name': name, 'title': title, 'source': source,
            'provenance': 'Generated by notes/extrapolation-check.py in exact rational arithmetic (#14 4.3'
                          + (', in the library since #18 1.1).' if name in IN_LIBRARY else ', a design: not in the library).'),
            'exact': True, 'digits': None, 'stages': s, 'order': order, 'embedded_order': embedded if bh else 0,
            'c': [fmt(x) for x in c], 'a': [[fmt(x) for x in r] for r in a], 'b': [fmt(x) for x in b]}
    if bh:
        data['b_hat'] = [fmt(x) for x in bh]
    out = LIBRARY if name in IN_LIBRARY else OUT
    out.mkdir(parents=True, exist_ok=True)
    (out / f'{name}.json').write_text(json.dumps(data, indent=1) + '\n')
    return s


def stability(a, b) -> tuple[float, float]:
    """The real- and imaginary-axis bounds of R(z) = 1 + sum_k (b^T A^{k-1} 1) z^k, from its exact coefficients:
    the end of the stability interval on the negative real axis, and the largest y with |R(iy)| <= 1 on [0, y]."""
    import numpy as np
    s = len(b)
    full = [list(r) + [Fraction(0)] * (s - len(r)) for r in a]
    v = [Fraction(1)] * s
    g = [Fraction(1)]
    for _ in range(s):
        g.append(sum((bi * x for bi, x in zip(b, v, strict=True)), Fraction(0)))
        v = [sum((full[i][j] * v[j] for j in range(s)), Fraction(0)) for i in range(s)]
    while len(g) > 1 and g[-1] == 0:
        g.pop()
    c = np.array([float(x) for x in g[::-1]])
    roots = []
    for sign in (1, -1):
        cc = c.copy()
        cc[-1] -= sign
        roots += [r.real for r in np.roots(cc) if abs(r.imag) < 1e-9 and r.real < -1e-9]
    real = -max(roots)
    ys = np.linspace(0, 2 * s + 2, 40001)
    mod = np.abs(np.polyval(c, 1j * ys))
    bad = np.nonzero(mod > 1 + 1e-12)[0]
    imag = ys[bad[0] - 1] if len(bad) else ys[-1]
    if imag < 0.2: # |R(iy)| > 1 from y = 0 on (the scan resolves y^(p+1) growth only above ~1e-3): no interval
        imag = 0.0
    return real, float(imag)


def traffic(s: int, chains: int) -> tuple[int, int, int, int]:
    """Field accesses of a step and registers: the Butcher form (stage k's state reads q and k - 1 residuals and
    writes the state; the update reads q and s residuals and writes q) against a chain form (each stage one fused
    pass reading the chain's state and its residual and writing the state, 3; each chain's end folded into a
    combination register, 3 more; u^n kept, 2)."""
    butcher = sum(k + 1 for k in range(2, s + 1)) + s + 2
    chain = 3 * s + 3 * chains + 2
    return butcher, s + 1, chain, 4


def main() -> int:
    rows = []
    for p in range(2, 7):
        a, b, bh = euler_extrapolation(p)
        s = write(f'euler-ex-{p}', f'Euler extrapolation, harmonic sequence, order {p}({p - 1})',
                  'E. Hairer, S. P. Norsett & G. Wanner, Solving ODEs I (2nd ed.), II.9; D. I. Ketcheson & U. bin '
                  'Waheed (2014), CAMCoS 9(2), 175-200', p, a, b, bh, p - 1)
        rows.append(('euler-ex', p, p, s, p, stability(a, b)))
    for q in range(1, 5):
        a, b, bh = midpoint_extrapolation(q)
        s = write(f'midpoint-ex-{2 * q}', f'Midpoint (Gragg) extrapolation, sequence 2, 4, ..., order {2 * q}'
                  + (f'({2 * q - 2})' if bh else ''),
                  'W. B. Gragg (1965), SIAM J. Numer. Anal. 2, 384-403; Hairer, Norsett & Wanner I, II.9', 2 * q, a, b,
                  bh, 2 * q - 2)
        rows.append(('midpoint-ex', 2 * q, 2 * q, s, q, stability(a, b)))
    for p in range(3, 6):
        a, b, _ = deferred_correction(p)
        s = write(f'idc-{p}', f'Integral deferred correction, {p - 1} equispaced substeps, {p - 1} Euler corrections, '
                  f'order {p}', 'A. Christlieb, B. Ong & J.-M. Qiu (2010), Math. Comp. 79, 761-783; Dutt, '
                  'Greengard & Rokhlin (2000), BIT 40, 241-266; Ketcheson & bin Waheed (2014)', p, a, b)
        rows.append(('idc', p, p, s, p, stability(a, b)))
    print('name             order stages  cap  real bound  /stage  imag bound  Butcher: accesses regs  chain: accesses regs')
    for fam, tag, order, s, chains, (re, im) in rows:
        bt, br, ct, cr = traffic(s, chains)
        print(f'{fam + "-" + str(tag):16s} {order:5d} {s:6d}  {"yes" if s <= CAP else "no ":3s} {re:10.4f} '
              f'{re / s:7.4f} {im:11.4f} {bt:18d} {br:4d} {ct:16d} {cr:4d}')
    print(f'written to {LIBRARY.relative_to(HERE.parent)}/ (the library\'s: {", ".join(sorted(IN_LIBRARY))}) and '
          f'{OUT.relative_to(HERE.parent)}/ (the others)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
