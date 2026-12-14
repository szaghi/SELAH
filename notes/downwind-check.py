#!/usr/bin/env python3
"""Explicit downwind-biased SSP Runge-Kutta schemes: derived by optimization and checked against Ruuth & Spiteri
(2004) (SELAH issue #14, step 4.2: a design).

Why this script exists: a scheme of order 5 or more cannot be SSP with nonnegative coefficients (Ruuth & Spiteri
2002); with a downwind residual F~ (the same derivative, with u - dt F~(u) contractive for dt <= dt_FE) it can (Shu
1988; Ruuth & Spiteri 2004). As in Ruuth & Spiteri (2004, Eq. (2.3)) every stage evaluates either F or F~, never
both: the Butcher column of stage k has one sign, F~ where it is negative, and the number of stages is the number
of evaluations. The script

- computes the SSP coefficient of such a tableau exactly (monotonicity(): Kraaijevanger's characterization applied to
  |K|) and its canonical Shu-Osher form (shu_osher()), the prototype's input;
- derives the best scheme it can find for each (s, p) asked for: for every sign pattern with at most a given number
  of F~ stages, SLSQP over (a, b, r) from random tableaux with those column signs, which are feasible at r = 0; a
  local optimizer, so each C is a lower bound;
- checks the search against Ruuth & Spiteri's theorems ((3,3): no gain from F~; (4,4): no scheme) and against their
  published SSP(7,5), SSP(8,5), SSP(9,5) (Tables 1-3, read from notes/methods/ssp-downwind-<s>5.json into
  PUBLISHED), whose C it recomputes;
- writes every scheme (derived dw-s-p, published rs-s-p) to notes/downwind-schemes.txt for notes/downwind-proto.F90.

Usage:
    python3 -I notes/downwind-check.py              the table, and notes/downwind-schemes.txt (the prototype's input)
    python3 -I notes/downwind-check.py --compare    derived against published, from notes/downwind-schemes.txt
"""

from __future__ import annotations

import json
import os
import sys
from multiprocessing import Pool
from itertools import combinations, combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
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


def random_tableau(s: int, p: int, signs: np.ndarray, rng, tries: int = 10) -> tuple[np.ndarray, np.ndarray] | None:
    """An explicit s-stage tableau of order p whose column k (a_ik for i > k, and b_k) has the sign signs[k], by
    bounded least squares on the order conditions from random starts."""
    il = np.tril_indices(s, -1)
    m = len(il[0])
    sg = np.concatenate([signs[il[1]], signs])
    lo = np.where(sg > 0, 0.0, -np.inf)
    hi = np.where(sg > 0, np.inf, 0.0)
    def f(x):
        a = np.zeros((s, s))
        a[il] = x[:m]
        return residuals(a, x[m:], p)
    for _ in range(tries):
        x0 = sg * np.concatenate([0.05 + rng.random(m) * 0.6, (0.05 + rng.random(s)) / s])
        res = least_squares(f, x0, bounds=(lo, hi), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.max(np.abs(res.fun)) < 1e-13:
            a = np.zeros((s, s))
            a[il] = res.x[:m]
            return a, res.x[m:]
    return None


def abs_k(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """|K|, K the (s+1) x (s+1) matrix of the stage-value form (rows: the s stages, then b; last column 0)."""
    s = len(b)
    k = np.zeros((s + 1, s + 1))
    k[:s, :s], k[s, :s] = a, b
    return np.abs(k)


def monotonicity(a: np.ndarray, b: np.ndarray, r: float) -> np.ndarray:
    """The conditions (I + r|K|)^-1 |K| >= 0 and (I + r|K|)^-1 1 >= 0, entrywise.

    With one sign per column, K = K+ - K- (K+, K- >= 0, disjoint columns) and |K| = K+ + K-. Adding r|K| Y to both
    sides of the stage equations Y = 1 y_n + h K+ F - h K- F~ gives Y = P 1 y_n + r P K+ (Y + h F/r) +
    r P K- (Y - h F~/r), P = (I + r|K|)^-1: a convex combination of forward Euler steps with F and backward Euler
    steps with F~ of size h/r whenever these conditions hold. This is Kraaijevanger's characterization of the SSP
    coefficient applied to |K|; the largest such r is the method's C, attained by this (canonical) Shu-Osher form."""
    ka = abs_k(a, b)
    m = np.eye(len(ka)) + r * ka
    big = solve_triangular(m, ka, lower=True)
    v = solve_triangular(m, np.ones(len(ka)), lower=True)
    return np.concatenate([big[np.tril_indices(len(ka), -1)], v])


def ssp_coefficient(a: np.ndarray, b: np.ndarray) -> float:
    """The SSP coefficient of the tableau with downwinding, one sign per column: the largest r for which
    monotonicity() holds to 1e-14, by bisection (0 if the columns mix signs). The tolerance absorbs rounding: in
    Ruuth & Spiteri's 15-digit tables an entry that vanishes at the optimum comes out as -1.2e-15, which at 1e-15
    would cost 1e-7 in C; at 1e-14 the printed C are reproduced to 1e-13."""
    s = len(b)
    kmat = np.vstack([a, b])
    for k in range(s):
        col = kmat[k + 1:, k]
        if col.max() > 1e-15 and col.min() < -1e-15:
            return 0.0
    lo, hi = 0.0, float(s)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if monotonicity(a, b, mid).min() >= -1e-14 else (lo, mid)
    return lo


def shu_osher(a: np.ndarray, b: np.ndarray, r: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The canonical Shu-Osher form at r (rows i = 1..s, levels k = 0..s-1): alpha_ik = r (P|K|)_ik plus (P 1)_i at
    k = 0, beta = P K split into beta+ (levels with F) and beta- (levels with F~), P = (I + r|K|)^-1."""
    s = len(b)
    kmat = np.zeros((s + 1, s + 1))
    kmat[:s, :s], kmat[s, :s] = a, b
    pmat = solve_triangular(np.eye(s + 1) + r * np.abs(kmat), np.eye(s + 1), lower=True)
    al = r * (pmat @ np.abs(kmat))
    al[:, 0] += pmat @ np.ones(s + 1)
    be = pmat @ kmat
    al, be = al[1:, :s], be[1:, :s]
    return al, np.maximum(be, 0.0), np.maximum(-be, 0.0)


def climb(args: tuple[int, int, tuple, int]) -> tuple[float, np.ndarray, np.ndarray] | None:
    """One start for the sign pattern `signs` (signs[k] = -1: stage k + 1 evaluates F~, else F; one evaluation per
    stage, Ruuth & Spiteri 2004, Eq. (2.3)): a random tableau of order p with those column signs is feasible at
    r = 0, and SLSQP maximizes r over (a, b, r) subject to the order conditions, the column signs (bounds) and
    monotonicity() (Ketcheson's formulation for the SSP coefficient, with |K| for downwinding)."""
    s, p, signs, seed = args
    signs = np.array(signs, dtype=float)
    rng = np.random.default_rng(seed)
    tab = random_tableau(s, p, signs, rng)
    if tab is None:
        return None
    il = np.tril_indices(s, -1)
    m = len(il[0])
    def split(x):
        a = np.zeros((s, s))
        a[il] = x[:m]
        return a, x[m:m + s], x[-1]
    sg = np.concatenate([signs[il[1]], signs])
    cons = [{'type': 'eq', 'fun': lambda x: residuals(*split(x)[:2], p)},
            {'type': 'ineq', 'fun': lambda x: monotonicity(*split(x))}]
    res = minimize(lambda x: -x[-1], np.concatenate([tab[0][il], tab[1], [0.0]]), method='SLSQP',
                   constraints=cons, bounds=[(0, None) if g > 0 else (None, 0) for g in sg] + [(0, None)],
                   options={'maxiter': 3000, 'ftol': 1e-15})
    a, b, _ = split(res.x)
    if np.max(np.abs(residuals(a, b, p))) > 1e-12:
        return None
    return ssp_coefficient(a, b), a, b


def patterns(s: int, max_down: int) -> list[tuple]:
    """Sign patterns with at most max_down downwind levels (F~ stages) among the s levels."""
    out = []
    for d in range(max_down + 1):
        for ks in combinations(range(s), d):
            out.append(tuple(-1 if k in ks else 1 for k in range(s)))
    return out


def optimize(s: int, p: int, max_down: int, starts: tuple[int, int], workers: int):
    """Two phases: starts[0] climbs on every sign pattern with at most max_down F~ stages, then starts[1] more on
    the two patterns with the best phase-1 result. Start q of pattern j uses the seed SEED + 10000 s + 1000 j + q,
    so the result does not depend on the worker count. Returns (best C, a, b, signs) or None, and the phase-1
    best C per pattern."""
    pats = patterns(s, max_down)
    def run(js, q0, n):
        jobs = [(s, p, pats[j], SEED + 10000 * s + 1000 * j + q) for j in js for q in range(q0, q0 + n)]
        with Pool(workers) as pool:
            return [(job[2], r) for job, r in zip(jobs, pool.map(climb, jobs)) if r is not None]
    found = run(range(len(pats)), 0, starts[0])
    first = {pt: max((r[0] for pp, r in found if pp == pt), default=None) for pt in pats}
    ranked = sorted((c, j) for j, pt in enumerate(pats) if (c := first[pt]) is not None)[::-1][:2]
    if starts[1] and ranked:
        found += run([j for _, j in ranked], starts[0], starts[1])
    if not found:
        return None, first
    signs, (c, a, b) = max(found, key=lambda f: f[1][0])
    return (c, a, b, signs), first


# Ruuth & Spiteri (2004), Tables 1-3: Butcher tableaux of SSP(7,5), SSP(8,5), SSP(9,5) as printed (15 digits), read
# from the catalogue's files notes/methods/ssp-downwind-<s>5.json (#16 1.1): s -> (a, b, the printed C).
def _published() -> dict[int, tuple[list[list[str]], list[str], float]]:
    out = {}
    for s in (7, 8, 9):
        d = json.loads((HERE / 'methods' / f'ssp-downwind-{s}5.json').read_text())
        out[s] = (d['a'][1:], d['b'], float(d['downwind']['ssp_coefficient']))
    return out


PUBLISHED = _published()


def published(s: int) -> tuple[np.ndarray, np.ndarray, float]:
    rows, bline, c = PUBLISHED[s]
    a = np.zeros((s, s))
    for i, vals in enumerate(rows, start=1):
        a[i, :len(vals)] = [float(v) for v in vals]
    return a, np.array([float(v) for v in bline]), c


def record(name: str, s: int, p: int, c: float, sch) -> list[str]:
    """The scheme as text for notes/downwind-proto.F90: a header line 'name s p C', then for i = 1..s one line per
    array (alpha, beta+, beta-) holding row i, k = 0..i-1, at 17 digits."""
    al, bp, bm = sch
    lines = [f'{name} {s} {p} {c:.17e}']
    for i in range(s):
        for arr in (al, bp, bm):
            lines.append(' '.join(f'{(arr[i, k] if abs(arr[i, k]) > 1e-15 else 0.0):.17e}' for k in range(i + 1)))
    return lines


def main() -> int:
    workers = max(1, min(8, (os.cpu_count() or 2) // 2))
    # (s, p, at most this many F~ stages, (phase-1 starts per pattern, phase-2 starts on the two best patterns)).
    # (3,3) and (4,4) check the search against Ruuth & Spiteri's theorems: downwinding cannot raise SSP(3,3)'s
    # C = 1 (Thm. 3.5), and no four-stage fourth-order scheme has C > 0 with any four evaluations (Thm. 3.9).
    cases = [(3, 3, 2, (32, 0)), (4, 4, 2, (32, 0)), (7, 5, 1, (64, 400)), (8, 5, 1, (64, 400)), (9, 5, 1, (64, 400))]
    data = []
    print('scheme    s  p   C            F~ stages   C/s     order residual  source')
    for s, p, max_down, starts in cases:
        best, first = optimize(s, p, max_down, starts, workers)
        ph1 = ', '.join(f"{''.join('-' if g < 0 else '+' for g in pt)} {'none' if c is None else f'{c:.4f}'}"
                        for pt, c in first.items())
        print(f'  ({s},{p}) phase 1, best C per sign pattern (- marks an F~ stage): {ph1}', flush=True)
        if best is None or best[0] < 1e-9:
            print(f'dw-{s}-{p}    {s}  {p}   no scheme with C > 0 ({len(first)} sign patterns with <= {max_down} '
                  f'F~ stages)', flush=True)
        else:
            c, a, b, signs = best
            down = [k + 1 for k, g in enumerate(signs) if g < 0] or '-'
            print(f'dw-{s}-{p}    {s}  {p}   {c:11.9f}  {str(down):10s}  {c / s:6.4f}  '
                  f'{np.max(np.abs(residuals(a, b, p))):10.1e}      derived here', flush=True)
            data += record(f'dw-{s}-{p}', s, p, c, shu_osher(a, b, c))
        if p == 5 and s in PUBLISHED:
            a, b, cp = published(s)
            c = ssp_coefficient(a, b)
            down = [k + 1 for k in range(s) if b[k] < 0]
            print(f'rs-{s}-{p}    {s}  {p}   {c:11.9f}  {str(down):10s}  {c / s:6.4f}  '
                  f'{np.max(np.abs(residuals(a, b, p))):10.1e}      Ruuth & Spiteri 2004, Table {s - 6} '
                  f'(printed C {cp:.15f})', flush=True)
            data += record(f'rs-{s}-{p}', s, p, c, shu_osher(a, b, c))
    (HERE / 'downwind-schemes.txt').write_text('\n'.join(data) + '\n')
    print('written notes/downwind-schemes.txt')
    return 0


def read_schemes(path: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """The Butcher arrays of every scheme in notes/downwind-schemes.txt (from their Shu-Osher rows)."""
    lines = path.read_text().split('\n')
    out, i = {}, 0
    while i < len(lines) and lines[i].strip():
        name, s = lines[i].split()[:2]
        s, i = int(s), i + 1
        kmat = np.zeros((s + 1, s))
        for r in range(1, s + 1):
            al, bp, bm = (np.array([float(v) for v in lines[i + j].split()]) for j in range(3))
            i += 3
            kmat[r] = al @ kmat[:r] + np.concatenate([bp - bm, np.zeros(s - r)])
        out[name] = (kmat[:s, :s], kmat[s])
    return out


def compare() -> int:
    """Whether each derived order-5 scheme is the published one: the elementary weights b^T Phi(t) of all 85 trees
    up to order 7 (equal weights: the same B-series to order 7, whatever the stage order)."""
    sch = read_schemes(HERE / 'downwind-schemes.txt')
    ts = [t for q in range(1, 8) for t in trees(q)]
    def weights(a, b):
        cache = {}
        def phi(t):
            if t not in cache:
                v = np.ones(len(b))
                for u in t:
                    v = v * (a @ phi(u))
                cache[t] = v
            return cache[t]
        return np.array([b @ phi(t) for t in ts])
    print('derived vs published: max |difference| of the elementary weights of the 85 trees up to order 7')
    for s in sorted(PUBLISHED):
        wd, wr = weights(*sch[f'dw-{s}-5']), weights(*sch[f'rs-{s}-5'])
        six = max(abs(w - 1.0 / gamma(t)) for w, t in zip(wr, ts) if nodes(t) == 6)
        print(f'  SSP({s},5): {np.max(np.abs(wd - wr)):.1e}   (largest order-6 residual of the published scheme {six:.1e})')
    return 0


if __name__ == '__main__':
    sys.exit(compare() if sys.argv[1:] == ['--compare'] else main())
