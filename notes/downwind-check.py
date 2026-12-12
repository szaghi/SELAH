#!/usr/bin/env python3
"""Explicit downwind-biased SSP Runge-Kutta schemes, derived by optimization (SELAH issue #14, step 4.2: a design).

Why this script exists: a scheme of order 5 or more cannot be SSP with nonnegative coefficients; with a downwind
residual F~ (an approximation of the same derivative whose forward-Euler step in reverse, u - dt F~(u), is
contractive for dt <= dt_FE) it can (Shu 1988; Gottlieb & Shu 1998; Ruuth & Spiteri 2004). The published tables of
those schemes were not reachable tonight (SIAM and AMS refuse automated access), so this script derives explicit
downwind SSP schemes itself, in the Shu-Osher form

    u^(i) = sum_{k<i} alpha_ik u^(k) + dt (beta+_ik F(u^(k)) - beta-_ik F~(u^(k))),   alpha, beta+, beta- >= 0,

with SSP coefficient C = min alpha_ik / (beta+_ik + beta-_ik) (a term uses F or F~, never both, at the optimum), the
order conditions on the Butcher form of beta = beta+ - beta- (F~ = F for consistency). It maximizes C by SLSQP from
many feasible starts (a local optimizer: each C is a lower bound on the optimum, not the optimum), compares with a
published value (Gottlieb & Shu's four-stage fourth-order downwind scheme, C = 0.936), and writes the best scheme of
each (s, p) asked for as data for notes/downwind-proto.F90.

Usage:
    python3 -I notes/downwind-check.py              the table, and notes/downwind-schemes.txt (the prototype's input)
"""

from __future__ import annotations

import os
import sys
from multiprocessing import Pool
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize

HERE = Path(__file__).resolve().parent
SEED = 20261211


def trees(order: int) -> list[tuple]:
    """Rooted trees with `order` nodes as sorted tuples of subtrees."""
    if order == 1:
        return [()]
    out = set()
    def parts(n, largest):
        if n == 0:
            yield []
            return
        for k in range(min(n, largest), 0, -1):
            for rest in parts(n - k, k):
                yield [k] + rest
    for p in parts(order - 1, order - 1):
        groups = {}
        for k in p:
            groups[k] = groups.get(k, 0) + 1
        choices = [list(combinations_with_replacement(trees(k), m)) for k, m in groups.items()]
        def product(cs):
            if not cs:
                yield ()
                return
            for first in cs[0]:
                for rest in product(cs[1:]):
                    yield first + rest
        for combo in product(choices):
            out.add(tuple(sorted(combo)))
    return sorted(out)


def gamma(t) -> int:
    n = 1 + sum(nodes(u) for u in t)
    g = n
    for u in t:
        g *= gamma(u)
    return g


def nodes(t) -> int:
    return 1 + sum(nodes(u) for u in t)


TREES = {p: [t for q in range(1, p + 1) for t in trees(q)] for p in range(1, 6)}


def butcher(s: int, alpha: np.ndarray, beta: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The Butcher arrays of the Shu-Osher form (rows i = 1..s, columns k = 0..s-1)."""
    kmat = np.zeros((s + 1, s))
    for i in range(1, s + 1):
        kmat[i] = alpha[i - 1, :] @ kmat[:s] + beta[i - 1, :]
    return kmat[:s, :s], kmat[s]


def residuals(a: np.ndarray, b: np.ndarray, p: int) -> np.ndarray:
    s = len(b)
    cache = {}
    def phi(t):
        if t in cache:
            return cache[t]
        v = np.ones(s)
        for u in t:
            v = v * (a @ phi(u))
        cache[t] = v
        return v
    return np.array([b @ phi(t) - 1.0 / gamma(t) for t in TREES[p]])


def unpack(x, s):
    n = s * (s + 1) // 2
    idx = np.tril_indices(s)
    al, bp, bm = np.zeros((s, s)), np.zeros((s, s)), np.zeros((s, s))
    al[idx], bp[idx], bm[idx] = x[:n], x[n:2 * n], x[2 * n:3 * n]
    return al, bp, bm, x[-1]


def random_tableau(s: int, p: int, rng) -> tuple[np.ndarray, np.ndarray] | None:
    """An explicit s-stage tableau of order p from a random start, by least squares on the order conditions."""
    il = np.tril_indices(s, -1)
    m = len(il[0])
    def f(x):
        a = np.zeros((s, s))
        a[il] = x[:m]
        return residuals(a, x[m:], p)
    for _ in range(50):
        x0 = np.concatenate([rng.random(m) * 0.6, rng.random(s) / s])
        res = least_squares(f, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.max(np.abs(res.fun)) < 1e-13:
            a = np.zeros((s, s))
            a[il] = res.x[:m]
            return a, res.x[m:]
    return None


def climb(args: tuple[int, int, int]) -> tuple[float, tuple] | None:
    """One start: a random order-p tableau and a random positive alpha give beta = K - alpha K; splitting beta into
    beta+ - beta- makes r = min alpha/|beta| > 0 a feasible point, from which SLSQP maximizes r. (Random points in
    (alpha, beta+, beta-) are almost never feasible at order 5, and SLSQP rarely recovers from them.)"""
    s, p, seed = args
    rng = np.random.default_rng(seed)
    tab = random_tableau(s, p, rng)
    if tab is None:
        return None
    k = np.vstack(tab)                                   # rows 0..s: stage j's Butcher row (row 0: u^n), then b
    n = s * (s + 1) // 2
    idx = np.tril_indices(s)
    al, be = np.zeros((s, s)), np.zeros((s, s))
    for i in range(s):
        al[i, :i + 1] = rng.dirichlet(np.full(i + 1, 0.7))
        be[i] = k[i + 1] - al[i, :i + 1] @ k[:i + 1]
    ab = np.abs(be)[idx]
    r0 = 0.999 * min(1.0, float(np.min(np.where(ab > 1e-14, al[idx] / np.maximum(ab, 1e-300), np.inf))))
    x0 = np.concatenate([al[idx], np.maximum(be, 0)[idx], np.maximum(-be, 0)[idx], [r0]])
    cons = [{'type': 'eq', 'fun': lambda x: unpack(x, s)[0].sum(axis=1) - 1.0},
            {'type': 'eq', 'fun': lambda x: residuals(*butcher(s, unpack(x, s)[0], unpack(x, s)[1] - unpack(x, s)[2]), p)},
            {'type': 'ineq', 'fun': lambda x: (unpack(x, s)[0] - x[-1] * (unpack(x, s)[1] + unpack(x, s)[2]))[idx]}]
    res = minimize(lambda x: -x[-1], x0, method='SLSQP', constraints=cons, bounds=[(0, None)] * (3 * n + 1),
                   options={'maxiter': 3000, 'ftol': 1e-15})
    al, bp, bm, _ = unpack(res.x, s)
    a, b = butcher(s, al, bp - bm)
    if (np.max(np.abs(residuals(a, b, p))) > 1e-12 or np.max(np.abs(al.sum(axis=1) - 1)) > 1e-12
            or min(al.min(), bp.min(), bm.min()) < -1e-14):
        return None
    ratio = np.where(bp + bm > 1e-14, al / np.maximum(bp + bm, 1e-300), np.inf)[idx]
    return float(np.min(ratio)), (al, bp, bm, a, b)


def optimize(s: int, p: int, starts: int, workers: int) -> tuple[float, tuple] | None:
    """The best of `starts` climbs; start q uses the seed SEED + 1000 s + q, so the result does not depend on the
    worker count."""
    with Pool(workers) as pool:
        found = [r for r in pool.map(climb, [(s, p, SEED + 1000 * s + q) for q in range(starts)]) if r is not None]
    return max(found, key=lambda r: r[0]) if found else None


def record(s: int, p: int, c: float, sch) -> list[str]:
    """The scheme as text for notes/downwind-proto.F90: a header line 's p C', then for i = 1..s one line per array
    (alpha, beta+, beta-) holding row i, k = 0..i-1, at 17 digits."""
    al, bp, bm, _, _ = sch
    lines = [f'{s} {p} {c:.17e}']
    for i in range(s):
        for arr in (al, bp, bm):
            lines.append(' '.join(f'{(arr[i, k] if abs(arr[i, k]) > 1e-15 else 0.0):.17e}' for k in range(i + 1)))
    return lines


def main() -> int:
    workers = max(1, min(8, (os.cpu_count() or 2) // 2))
    cases = [(2, 2, 16), (3, 3, 16), (4, 4, 16), (6, 5, 48), (7, 5, 48), (8, 5, 48)]
    data = []
    print('s  p   C (derived)   published                   order residual  downwind terms  F~ stages d  C/(s+d)')
    for s, p, starts in cases:
        best = optimize(s, p, starts, workers)
        if best is None:
            print(f'{s}  {p}   none found from {starts} starts', flush=True)
            continue
        c, sch = best
        al, bp, bm, a, b = sch
        pub = {(4, 4): 'Gottlieb & Shu 1998: 0.936'}.get((s, p), '')
        ndown = int(np.sum(bm > 1e-12))
        d = int(np.sum(bm.max(axis=0) > 1e-12))      # stage states whose F~ some later stage reads
        print(f'{s}  {p}   {c:11.6f}   {pub:26s}  {np.max(np.abs(residuals(a, b, p))):10.1e}   {ndown:13d}  '
              f'{d:11d}  {c / (s + d):7.4f}', flush=True)
        data += record(s, p, c, sch)
    (HERE / 'downwind-schemes.txt').write_text('\n'.join(data) + '\n')
    print('written notes/downwind-schemes.txt')
    return 0


if __name__ == '__main__':
    sys.exit(main())
