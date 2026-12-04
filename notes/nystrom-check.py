#!/usr/bin/env python3
"""The order conditions of SELAH's Runge-Kutta-Nystrom schemes (#11, 6.1), checked tree by tree in 60 digits.

A Runge-Kutta-Nystrom (RKN) method for y'' = f(y) (no y' dependence: D6 of #11) is

    Y_i = y + c_i h v + h^2 sum_j abar_ij f(Y_j),  y1 = y + h v + h^2 sum_i bbar_i f(Y_i),  v1 = v + h sum_i b_i f(Y_i).

Expanding f(Y_i) in its increment Y_i - y = c_i h v + h^2 sum_j abar_ij f(Y_j) gives the elementary differentials of
a tree whose nodes are forces (f and its derivatives): a node has k velocity leaves (the c_i h v terms) and child
subtrees (the h^2 abar f terms). The method's weight of a tree is Phi_i(t) = c_i^k prod_children sum_j abar_ij Phi_j;
the exact flow has the same recursion with integrals, y(s) - y = s v + int_0^s (s - r) f(y(r)) dr, so its weight is
the polynomial Phi(t)(s) = s^k prod_children int_0^s (s - r) Phi(child)(r) dr. The conditions (Hairer, Norsett &
Wanner I, II.14, special Nystrom trees) are, for every tree of degree d (Phi ~ s^d):

    velocity, order p:  sum_i b_i Phi_i(t) = int_0^1 Phi(t)(s) ds          for d + 1 <= p
    position, order p:  sum_i bbar_i Phi_i(t) = int_0^1 (1 - s) Phi(t)(s) ds  for d + 2 <= p

and the same for the embedded weights at the embedded order. A tableau passes when every residual, relative to the
sum of the magnitudes of its terms, is below 64 eps of 64-digit arithmetic for exact rationals, or 10 times the
published digits' precision for decimals (SELAH's rule for tableaux, plan section 4).

Usage: python3 -I notes/nystrom-check.py [names...]        check notes/methods/rkn/<name>.json (default: all)
       python3 -I notes/nystrom-check.py --fortran NAME    the Fortran assignments of one scheme (40 digits)
"""

import argparse
import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp

mp.mp.dps = 64
DATA = Path(__file__).parent / 'methods' / 'rkn'


def trees(maxdeg):
    """Every tree of degree <= maxdeg as (k, children) with children a sorted tuple; degree = k + sum (deg(child) + 2)."""
    by_deg = {}

    def deg(t):
        k, ch = t
        return k + sum(deg(c) + 2 for c in ch)

    # build by increasing degree: a tree is k leaves plus a multiset of smaller trees
    all_t = []
    for d in range(0, maxdeg + 1):
        found = set()
        for k in range(0, d + 1):
            rest = d - k                                  # to fill with children, each costing deg(c) + 2
            for ms in multisets(all_t, rest):
                found.add((k, tuple(sorted(ms))))
        by_deg[d] = sorted(found)
        all_t.extend(by_deg[d])
        all_t.sort()
    return by_deg, deg


def multisets(pool, budget, start=0):
    """Multisets of trees from pool (sorted, each with deg + 2 <= budget) whose costs sum exactly to budget."""
    if budget == 0:
        yield ()
        return
    for i in range(start, len(pool)):
        t = pool[i]
        cost = tdeg(t) + 2
        if cost > budget:
            continue
        for rest in multisets(pool, budget - cost, i):
            yield (t,) + rest


def tdeg(t):
    k, ch = t
    return k + sum(tdeg(c) + 2 for c in ch)


def exact_poly(t):
    """The exact weight Phi(t)(s) = coef s^deg: (coef as Fraction, deg)."""
    k, ch = t
    coef, d = Fraction(1), k
    for c in ch:
        cc, cd = exact_poly(c)
        # int_0^s (s - r) cc r^cd dr = cc s^(cd+2) / ((cd+1)(cd+2))
        coef *= cc / ((cd + 1) * (cd + 2))
        d += cd + 2
    return coef, d


def weights(t, c, abar):
    s = len(c)
    k, ch = t
    phi = [c[i] ** k for i in range(s)]
    for child in ch:
        pc = weights(child, c, abar)
        for i in range(s):
            phi[i] *= mp.fsum(abar[i][j] * pc[j] for j in range(i))
    return phi


def num(x):
    if '/' in x or x.lstrip('-').isdigit():
        return mp.mpf(Fraction(x).numerator) / Fraction(x).denominator
    return mp.mpf(x)


def check(data):
    c = [num(x) for x in data['c']]
    abar = [[num(x) for x in row] for row in data['abar']]
    tol = mp.mpf(64) * mp.eps if data['exact'] else mp.mpf(10) * mp.mpf(10) ** (-data['digits'])
    sets = [('', data['order'], [num(x) for x in data['b']], [num(x) for x in data['bbar']])]
    if data.get('embedded_order'):
        sets.append(('embedded ', data['embedded_order'], [num(x) for x in data['b_hat']],
                     [num(x) for x in data['bbar_hat']]))
    by_deg, _ = trees(data['order'] - 1)
    ok, report = True, []
    # the row sums: sum_j abar_ij = c_i^2 / 2 (the tree "one child, no leaves" at the node, a simplifying condition)
    worst_row = max(abs(mp.fsum(r) - ci ** 2 / 2) / max(mp.fsum(abs(x) for x in r) + ci ** 2 / 2, mp.mpf(1))
                    for r, ci in zip(abar, c))
    report.append(f'row sums: worst relative residual {mp.nstr(worst_row, 3)}')
    for label, p, b, bb in sets:
        worst, count = mp.mpf(0), 0
        for d, ts in by_deg.items():
            for t in ts:
                coef, dd = exact_poly(t)
                phi = weights(t, c, abar)
                if d + 1 <= p:                            # velocity
                    terms = [b[i] * phi[i] for i in range(len(c))]
                    exact = mp.mpf(coef.numerator) / coef.denominator / (dd + 1)
                    r = abs(mp.fsum(terms) - exact) / max(mp.fsum(abs(x) for x in terms), abs(exact))
                    worst = max(worst, r) ; count += 1
                if d + 2 <= p:                            # position
                    terms = [bb[i] * phi[i] for i in range(len(c))]
                    exact = mp.mpf(coef.numerator) / coef.denominator / ((dd + 1) * (dd + 2))
                    r = abs(mp.fsum(terms) - exact) / max(mp.fsum(abs(x) for x in terms), abs(exact))
                    worst = max(worst, r) ; count += 1
        good = worst <= tol
        ok = ok and good
        report.append(f'{label}order {p}: {count} conditions, worst relative residual {mp.nstr(worst, 3)} '
                      f'(tolerance {mp.nstr(tol, 2)}) {"ok" if good else "FAIL"}')
    return ok, report


def fortran(data):
    name = data['name']
    lines = [f"   case('{name}')"]
    for key in ('c', 'bbar', 'b', 'bbar_hat', 'b_hat'):
        if key not in data:
            continue
        for i, x in enumerate(data[key], start=1):
            v = num(x)
            if v != 0:
                lines.append(f'      nt%{key}({i}) = {mp.nstr(v, 40, min_fixed=-5, max_fixed=5)}_R_P')
    for i, row in enumerate(data['abar'], start=1):
        for j, x in enumerate(row, start=1):
            v = num(x)
            if v != 0:
                lines.append(f'      nt%abar({i},{j}) = {mp.nstr(v, 40, min_fixed=-5, max_fixed=5)}_R_P')
    return '\n'.join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('names', nargs='*')
    ap.add_argument('--fortran', action='store_true')
    args = ap.parse_args()
    files = [DATA / f'{n}.json' for n in args.names] if args.names else sorted(DATA.glob('*.json'))
    allok = True
    for f in files:
        data = json.loads(f.read_text())
        if args.fortran:
            print(fortran(data))
            continue
        ok, report = check(data)
        allok = allok and ok
        print(f"{data['name']} ({data['stages']} stages, {'exact' if data['exact'] else str(data['digits']) + ' digits'})")
        for r in report:
            print('   ' + r)
    raise SystemExit(0 if allok else 1)


if __name__ == '__main__':
    main()
