#!/usr/bin/env python3
"""The diagonally implicit and the IMEX (additive) Runge-Kutta tableaux of SELAH issue #13, checked as published.

Why this script exists: every tableau #13 adds is typed from its paper, and an implicit scheme's worth is not only its
classical order. Its stage order, its weak stage order, its stiff accuracy and its limits at infinite stiffness decide
whether it keeps its order on a stiff problem, and an IMEX pair adds coupling conditions between its two tableaux.
This script reads each tableau as published (notes/methods/dirk/<name>.json, notes/methods/imex/<name>.json), checks
it in 100-digit arithmetic and computes what the library's tests later compare with (notes/dirk-imex.md says why each
quantity matters).

What it checks, per tableau:

- the order conditions up to the stated order: rooted trees for a DIRK; two-coloured trees for a pair (each vertex
  takes the explicit or the implicit tableau, the condition b^[root colour] . Phi(t) = 1/gamma(t), with
  Phi(t)_i = prod over the children u of (A^[colour of u] Phi(u))_i); within 1e-60 for exact coefficients, 10 * 10^-d
  for decimals published to d digits, scaled as notes/methods-check.py scales them; some condition of the next order
  missed by more than 1e-6 (relative), so the stated order is the order; the embedded weights the same way;
- c = A 1 for every tableau;
- the stage order q (C(k): A c^(k-1) = c^k / k for k <= q), the weak stage order q_w (b^T A^j tau^(k) = 0 for
  j < s, k <= q_w, tau^(k) = A c^(k-1) - c^k / k), stiff accuracy (the last row of A is b), R(-inf), A-stability (the
  E-polynomial E(y) = |Q(iy)|^2 - |P(iy)|^2 >= 0 for real y, R = P/Q, and the poles 1/a_ii in the right half-plane),
  the internal stability of the stages at -inf; for a pair also R(z_E, -inf) at three z_E and, for a type-II implicit
  tableau, R_inf = e^T A_hat^-1 a_hat; the explicit tableau's SSP coefficient (Kraaijevanger's radius), which a pair
  stated SSP (Pareschi and Russo's) must have positive; a tableau published as decimals and polished keeps the printed
  entries as <key>_printed, each polished entry within the printed digits ("digits_printed");
- what the source states ("stated" in the JSON: stage order, stiff accuracy, A- and L-stability, R(inf)) against what
  is computed: a disagreement fails the tableau, unless its file is marked "expect": "fail" (a known misprint, which
  must then fail: the check's own test).

Usage:
    python3 -I notes/dirk-imex-check.py [names...]        check (default: every JSON of notes/methods/dirk and imex)
    python3 -I notes/dirk-imex-check.py --trees           count the coloured trees and the coupling conditions
    python3 -I notes/dirk-imex-check.py --pr NAME         Prothero-Robinson errors and slopes (lambda = -1e4)
    python3 -I notes/dirk-imex-check.py --pr-fortran NAMES  the same errors, as selah_vv_dirk's parameter
    python3 -I notes/dirk-imex-check.py --polish NAME     a DIRK published as decimals, projected onto its conditions
    python3 -I notes/dirk-imex-check.py --fortran NAME    the Fortran select-case block of one DIRK tableau
    python3 -I notes/dirk-imex-check.py --module-imex [NAMES]  selah_schemes_imex.F90, the IMEX pairs
    python3 -I notes/dirk-imex-check.py --module-firk [NAMES]  selah_schemes_firk.F90, the fully implicit tableaux

The JSON format is notes/methods-check.py's with these differences: a DIRK's row i of "a" holds a(i,1:i), its
diagonal included; a pair has "c_ex", "a_ex" (row i: a_ex(i,1:i-1)), "b_ex", "b_hat_ex" and "c_im", "a_im" (row i:
a_im(i,1:i)), "b_im", "b_hat_im", and "type" (I, II or ARS); "symbols" names algebraic numbers, as
"root(6,-18,9,-1; 0.43)" (the root of 6x^3 - 18x^2 + 9x - 1 nearest 0.43), that the coefficients may use
("-3/2*g**2+4*g-1/4"). A fully implicit tableau (notes/methods/firk/<name>.json, SELAH issue #17) has
"fully_implicit": true and every row of "a" full (s entries): its A-stability takes the poles of R from A's
eigenvalues, and its algebraic stability (b >= 0, M = BA + A^T B - bb^T >= 0) is checked against "stated". A fully
implicit tableau that no source prints (the four-stage ones of SELAH issue #19) has "construction" in place of "a"
and "b": "collocation" (Gauss, Radau IIA: C(s) and B(s) on the nodes "c") or "lobatto-iiic" (a_i1 = b_1, C(s-1),
B(s)), and is built in 100 digits from its nodes; the construction is first checked against every printed fully
implicit tableau, rebuilt from its own nodes within 1e-60. Exit status: 0 when every tableau passes (and every
"expect": "fail" fails), 1 otherwise.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
DATA = HERE / 'methods'
mp.mp.dps = 100
EXACT_TOL = mp.mpf(10) ** -60
NEXT_MISS = mp.mpf(10) ** -6
BIG = mp.mpf(10) ** 40                 # |z| standing for infinity: the limits are read to ~1e-40
RATIONAL = re.compile(r'^\s*([+-]?\d+)\s*(?:/\s*(\d+))?\s*$')
DECIMAL = re.compile(r'^\s*[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?\s*$')
EXPLICIT, IMPLICIT = 'E', 'I'


# ------------------------------------------------------------------------------------------------ numbers
def symbol_value(text: str):
    """root(c_n,...,c_0; guess): the root of the polynomial nearest the guess, in 100 digits."""
    m = re.fullmatch(r'\s*root\(([^;]+);([^)]+)\)\s*', text)
    if not m:
        return parse(text, {})
    coeffs = [to_mp(Fraction(x.strip())) if '.' not in x else mp.mpf(x) for x in m.group(1).split(',')]
    return mp.findroot(lambda x: mp.polyval(coeffs, x), mp.mpf(m.group(2).strip()))


def parse(text, symbols: dict):
    """A coefficient: Fraction when rational, mpf otherwise (decimals, surds, expressions in the symbols)."""
    text = str(text).strip()
    m = RATIONAL.match(text)
    if m:
        return Fraction(int(m.group(1)), int(m.group(2) or 1))
    if DECIMAL.match(text):
        return mp.mpf(text.replace('d', 'e').replace('D', 'e'))
    names = '|'.join(sorted(symbols, key=len, reverse=True))
    stripped = re.sub(rf'\b({names})\b', '', text) if names else text
    if not re.fullmatch(r'[0-9+\-*/(). ^sqrt]*', stripped):
        raise ValueError(f'coefficient {text!r}: only rationals, decimals, sqrt and the declared symbols')
    expr = text.replace('^', '**')
    expr = re.sub(r'(?<![\w.])(\d+\.?\d*)', r"M('\1')", expr)  # every literal an mpf
    env = {'sqrt': mp.sqrt, 'M': mp.mpf, **symbols}
    return eval(expr, {'__builtins__': {}}, env)  # noqa: S307 (characters checked above)


def to_mp(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, Fraction) else mp.mpf(x)


# ------------------------------------------------------------------------------------------------ coloured trees
@lru_cache(maxsize=None)
def ctrees(order: int, colours: tuple) -> tuple:
    """Rooted trees of a given order with a colour on every vertex: (colour, sorted children) (canonical form)."""
    if order == 1:
        return tuple((col, ()) for col in colours)
    out = set()
    for parts in partitions(order - 1):
        for combo in multiset_products(parts, colours):
            for col in colours:
                out.add((col, tuple(sorted(combo))))
    return tuple(sorted(out))


def partitions(n: int, largest: int | None = None):
    largest = n if largest is None else largest
    if n == 0:
        yield ()
        return
    for k in range(min(n, largest), 0, -1):
        for rest in partitions(n - k, k):
            yield (k, *rest)


def multiset_products(parts, colours):
    if not parts:
        yield ()
        return
    first, rest = parts[0], parts[1:]
    for t in ctrees(first, colours):
        for tail in multiset_products(rest, colours):
            if tail and rest[0] == first and tail[0] < t:
                continue
            yield (t, *tail)


def order_of(t) -> int:
    return 1 + sum(order_of(u) for u in t[1])


@lru_cache(maxsize=None)
def gamma(t) -> int:
    g = order_of(t)
    for u in t[1]:
        g *= gamma(u)
    return g


def coupling_count(order: int) -> int:
    """Coupling conditions of a 2-additive method with b and c shared: the trees whose vertices that are neither the
    root (b shared) nor a leaf (c shared) carry both colours, counted up to the tree's symmetries."""
    def canon(t, root):
        kids = tuple(sorted(canon(u, False) for u in t[1]))
        return ('*' if root or not t[1] else t[0], kids)

    def colours_used(t):
        own = set() if t[0] == '*' else {t[0]}
        for u in t[1]:
            own |= colours_used(u)
        return own

    forms = {canon(t, True) for t in ctrees(order, (EXPLICIT, IMPLICIT))}
    return sum(1 for f in forms if colours_used(f) == {EXPLICIT, IMPLICIT})


# ------------------------------------------------------------------------------------------------ constructions
FAMILIES = {'gauss': 'collocation', 'radau-iia': 'collocation', 'lobatto-iiic': 'lobatto-iiic'}


def construct(kind: str, c: list) -> tuple[list, list]:
    """A and b of a fully implicit tableau from its nodes (SELAH issue #19), in the working precision.

    collocation: B(s) and C(s), the Gauss and Radau IIA methods on their nodes (Hairer & Wanner IV.5, Theorem 5.2);
    lobatto-iiic: B(s), a_i1 = b_1 and C(s-1) (Chipman 1971; Hairer & Wanner IV.5, (5.12))."""
    s = len(c)
    c = [to_mp(x) for x in c]
    v = mp.matrix([[c[j] ** k for j in range(s)] for k in range(s)])
    b = mp.lu_solve(v, mp.matrix([mp.mpf(1) / (k + 1) for k in range(s)]))
    a = [[mp.mpf(0)] * s for _ in range(s)]
    for i in range(s):
        if kind == 'collocation':
            row = mp.lu_solve(v, mp.matrix([c[i] ** (k + 1) / (k + 1) for k in range(s)]))
            a[i] = [row[j] for j in range(s)]
        elif kind == 'lobatto-iiic':
            m = mp.matrix([[c[j] ** k for j in range(1, s)] for k in range(s - 1)])
            row = mp.lu_solve(m, mp.matrix([c[i] ** (k + 1) / (k + 1) - b[0] * c[0] ** k for k in range(s - 1)]))
            a[i] = [b[0]] + [row[j] for j in range(s - 1)]
        else:
            raise ValueError(f'construction {kind!r}: collocation or lobatto-iiic')
    return a, [b[j] for j in range(s)]


def construction_selftest() -> list[str]:
    """Each printed fully implicit tableau rebuilt from its own nodes: A and b within 1e-60, else a failure line."""
    out = []
    for f in sorted(DATA.glob('firk/*.json')):
        d = json.loads(f.read_text())
        if d.get('construction'):
            continue
        sc = Scheme(d)
        t = sc.tab[IMPLICIT]
        kind = next(v for k, v in FAMILIES.items() if d['name'].startswith(k + '-'))
        a, b = construct(kind, t['c'])
        err = max([abs(a[i][j] - t['am'][i, j]) for i in range(sc.s) for j in range(sc.s)] +
                  [abs(b[j] - t['wm']['b'][j]) for j in range(sc.s)])
        if err > EXACT_TOL:
            out.append(f"construction {kind} of {d['name']}'s nodes: off the printed tableau by {mp.nstr(err, 3)}  FAIL")
    return out


# ------------------------------------------------------------------------------------------------ tableaux
class Scheme:
    """A DIRK (one tableau, colour I) or an additive pair (E and I) as published."""

    def __init__(self, data: dict):
        self.data = data
        self.name = data['name']
        self.s = int(data['stages'])
        self.symbols = {k: symbol_value(v) for k, v in data.get('symbols', {}).items()}
        self.pair = 'a_im' in data
        if self.pair:
            self.tab = {EXPLICIT: self.read(data, '_ex', strict=True), IMPLICIT: self.read(data, '_im', strict=False)}
        else:
            self.tab = {IMPLICIT: self.read(data, '', strict=False)}
        self.colours = tuple(self.tab)
        nums = [x for t in self.tab.values() for x in t['all']]
        self.exact = all(isinstance(x, Fraction) for x in nums)
        self.decimal = any(isinstance(x, mp.mpf) and data.get('digits') for x in nums)
        self.cache: dict = {}

    def read(self, data, sfx, strict):
        s = self.s
        if data.get('construction'):  # built from its nodes (#19): no printed A or b
            if 'a' in data or 'b' in data:
                raise ValueError(f'{self.name}: a constructed tableau has no printed a or b')
            c = [parse(x, self.symbols) for x in data['c']]
            if len(c) != s or len({to_mp(x) for x in c}) != s:
                raise ValueError(f'{self.name}: a construction needs {s} distinct nodes')
            a, b = construct(data['construction'], c)
            t = {'a': a, 'c': c, 'w': {'b': b}}
            t['all'] = [x for r in a for x in r] + t['c'] + b
            t['am'] = mp.matrix(a)
            t['cm'] = [to_mp(x) for x in t['c']]
            t['wm'] = {'b': list(b)}
            return t
        rows = data['a' + sfx]
        full = bool(data.get('fully_implicit'))
        want = [s if full else (i if strict else i + 1) for i in range(s)]
        if len(rows) != s or [len(r) for r in rows] != want:
            raise ValueError(f"{self.name}: a{sfx} rows must hold {want} entries")
        a = [[Fraction(0)] * s for _ in range(s)]
        for i, row in enumerate(rows):
            for j, x in enumerate(row):
                a[i][j] = parse(x, self.symbols)
        t = {'a': a, 'c': [parse(x, self.symbols) for x in data['c' + sfx]], 'w': {}}
        t['w']['b'] = [parse(x, self.symbols) for x in data['b' + sfx]]
        if data.get('b_hat' + sfx):
            t['w']['b_hat'] = [parse(x, self.symbols) for x in data['b_hat' + sfx]]
        for key, w in t['w'].items():
            if len(w) != s:
                raise ValueError(f'{self.name}: {key}{sfx} has {len(w)} entries, not {s}')
        t['all'] = [x for r in a for x in r] + t['c'] + [x for w in t['w'].values() for x in w]
        t['am'] = mp.matrix([[to_mp(x) for x in r] for r in a])
        t['cm'] = [to_mp(x) for x in t['c']]
        t['wm'] = {k: [to_mp(x) for x in w] for k, w in t['w'].items()}
        return t

    # -------------------------------------------------------------------------------- order conditions
    def phi(self, t, absolute=False):
        key = (t, absolute)
        if key in self.cache:
            return self.cache[key]
        v = [mp.mpf(1)] * self.s
        for u in t[1]:
            pu = self.phi(u, absolute)
            a = self.tab[u[0]]['am']
            au = [sum(((abs(a[i, j]) if absolute else a[i, j]) * pu[j] for j in range(self.s)), mp.mpf(0))
                  for i in range(self.s)]
            v = [v[i] * au[i] for i in range(self.s)]
        self.cache[key] = v
        return v

    def defects(self, key: str, order: int):
        """Per order k <= order: the largest scaled |b^[root] . Phi(t) - 1/gamma(t)|."""
        out = []
        for k in range(1, order + 1):
            worst = mp.mpf(0)
            for t in ctrees(k, self.colours):
                w = self.tab[t[0]]['wm'][key]
                r = abs(sum(w[i] * self.phi(t)[i] for i in range(self.s)) - mp.mpf(1) / gamma(t))
                sc = max(mp.mpf(1), sum(abs(w[i]) * self.phi(t, True)[i] for i in range(self.s)))
                worst = max(worst, r / sc)
            out.append(worst)
        return out

    def next_miss(self, key: str, order: int):
        worst = mp.mpf(0)
        for t in ctrees(order, self.colours):
            w = self.tab[t[0]]['wm'][key]
            worst = max(worst, abs(gamma(t) * sum(w[i] * self.phi(t)[i] for i in range(self.s)) - 1))
        return worst

    def row_defect(self):
        worst = mp.mpf(0)
        for t in self.tab.values():
            for i in range(self.s):
                row = [t['am'][i, j] for j in range(self.s)]
                worst = max(worst, abs(t['cm'][i] - sum(row)) / max(mp.mpf(1), sum(abs(x) for x in row)))
        return worst

    # -------------------------------------------------------------------------------- stage properties
    def tau(self, t, k, absolute=False):
        """tau^(k) = A c^(k-1) - c^k / k; absolute: the same with every term's modulus (the scale of the defect)."""
        a, c = t['am'], t['cm']
        if absolute:
            return [sum((abs(a[i, j] * c[j] ** (k - 1)) for j in range(self.s)), mp.mpf(0)) + abs(c[i] ** k) / k
                    for i in range(self.s)]
        return [sum((a[i, j] * c[j] ** (k - 1) for j in range(self.s)), mp.mpf(0)) - c[i] ** k / k
                for i in range(self.s)]

    def stage_order(self, t, tol, cap=8):
        """The largest q with C(k) for k <= q, each defect scaled as the order conditions are."""
        q = 0
        for k in range(1, cap + 1):
            if any(abs(x) > tol * max(mp.mpf(1), y) for x, y in zip(self.tau(t, k), self.tau(t, k, True))):
                break
            q = k
        return q

    def weak_stage_order(self, t, tol, cap=8):
        """The largest q with b^T A^j tau^(k) = 0 for j < s, k <= q, scaled by |b|^T |A|^j |tau^(k)|."""
        a, b = t['am'], mp.matrix(t['wm']['b'])
        aa = mp.matrix([[abs(a[i, j]) for j in range(self.s)] for i in range(self.s)])
        ab = mp.matrix([abs(x) for x in t['wm']['b']])
        q = 0
        for k in range(1, cap + 1):
            v, va = mp.matrix(self.tau(t, k)), mp.matrix(self.tau(t, k, True))
            ok = True
            for _ in range(self.s):
                if abs((b.T * v)[0]) > tol * max(mp.mpf(1), (ab.T * va)[0]):
                    ok = False
                    break
                v, va = a * v, aa * va
            if not ok:
                break
            q = k
        return q

    def R(self, zs: dict, key='b'):
        """The step's factor on y' = sum over the colours of lambda_colour y, z_colour = h lambda_colour."""
        n = self.s
        M = mp.eye(n)
        for col, z in zs.items():
            M -= z * self.tab[col]['am']
        y = mp.lu_solve(M, mp.matrix([1] * n))
        return 1 + sum(z * sum(self.tab[col]['wm'][key][i] * y[i] for i in range(n)) for col, z in zs.items()), y

    def poly_pq(self, t):
        """R = P/Q for one tableau: Q(z) = det(I - zA), P(z) = det(I - zA + z 1 b^T), coefficients low -> high."""
        n = self.s
        pts = [mp.mpf(k) / 7 for k in range(1, n + 2)]
        def detq(z):
            return mp.det(mp.eye(n) - z * t['am'])
        def detp(z):
            return mp.det(mp.eye(n) - z * t['am'] + z * mp.matrix([[t['wm']['b'][j] for j in range(n)]] * n))
        V = mp.matrix([[p ** k for k in range(n + 1)] for p in pts])
        qc = mp.lu_solve(V, mp.matrix([detq(p) for p in pts]))
        pc = mp.lu_solve(V, mp.matrix([detp(p) for p in pts]))
        return [pc[k] for k in range(n + 1)], [qc[k] for k in range(n + 1)]

    def a_stable(self, t, tol):
        """Poles 1/a_ii in the right half-plane (or at infinity) and E(y) = |Q(iy)|^2 - |P(iy)|^2 >= 0; for a fully
        implicit tableau the poles are 1/lambda for the eigenvalues lambda of A, so every Re lambda >= 0."""
        if self.data.get('fully_implicit'):
            if any(mp.re(x) < -tol for x in mp.eig(t['am'], left=False, right=False)):
                return False
        elif any(t['am'][i, i] < -tol for i in range(self.s)):
            return False
        p, q = self.poly_pq(t)
        def at(c, y):
            return sum(c[k] * (1j * y) ** k for k in range(len(c)))
        def e(w):
            y = mp.sqrt(w)
            return abs(at(q, y)) ** 2 - abs(at(p, y)) ** 2
        # E is a polynomial in w = y^2 of degree <= s: sample it densely on a log grid and at its scale ends
        grid = [mp.mpf(10) ** (mp.mpf(k) / 20) for k in range(-160, 241)]
        worst = min(e(w) / max(mp.mpf(1), abs(at(q, mp.sqrt(w))) ** 2) for w in grid)
        return worst >= -tol

    def internal(self, t):
        _, y = self.R({IMPLICIT: -BIG}) if not self.pair else self.R({IMPLICIT: -BIG})
        return [y[i] for i in range(self.s)]


# ------------------------------------------------------------------------------------------------ the check
def stiffly_accurate(sc: Scheme, t, tol) -> bool:
    """b is a row r of A and b_j = 0 for j > r: the step's result is the stage value Y_r (the last row in most
    tableaux; row S of an S+1-stage table whose last row carries the embedded method, as in Kvaerno's ESDIRKs)."""
    b = t['wm']['b']
    for r in range(sc.s - 1, -1, -1):
        if all(abs(t['am'][r, j] - b[j]) <= tol for j in range(sc.s)) and all(abs(x) <= tol for x in b[r + 1:]):
            return True
    return False


def tolerance(sc: Scheme):
    """1e-60 for exact coefficients; 10 * 10^-d when the source's numbers carry d digits ("digits" in the JSON), which
    also covers rationals that only approximate the designed coefficients (Kennedy and Carpenter print theirs as
    ratios of 13-digit integers, accurate to about 25 digits)."""
    if sc.data.get('digits'):
        return 10 * mp.mpf(10) ** -int(sc.data['digits'])
    return EXACT_TOL


# the SSP radius lives in notes/analysis.py (#14 1.1), shared with analysis-check.py
_spec = importlib.util.spec_from_file_location('analysis', HERE / 'analysis.py')
analysis = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(analysis)
ssp_radius = analysis.ssp_radius


def _ssp_selftest():
    bad = analysis.selftest()
    if bad:
        raise SystemExit('ssp_radius self-test: ' + '; '.join(bad))


def check(data: dict) -> tuple[bool, list[str]]:
    sc = Scheme(data)
    tol = tolerance(sc)
    name, lines, ok = sc.name, [], True
    stated = data.get('stated', {}) or {}
    rd = sc.row_defect()
    ok &= rd <= tol
    kind = 'pair (type ' + data.get('type', '?') + ')' if sc.pair else ('FIRK' if data.get('fully_implicit') else 'DIRK')
    lines.append(f'{name}: {kind}, {sc.s} stages, c = A 1 within {mp.nstr(rd, 3)}'
                 f'{"" if rd <= tol else "  FAIL"}')
    orders = {'b': int(data['order'])}
    if any('b_hat' in t['w'] for t in sc.tab.values()):
        orders['b_hat'] = int(data['embedded_order'])
    for key, p in orders.items():
        if any(key not in t['w'] for t in sc.tab.values()):
            lines.append(f'  {key}: missing in one tableau  FAIL')
            ok = False
            continue
        res = sc.defects(key, p)
        upto = max(res)
        nxt = sc.next_miss(key, p + 1)
        good = upto <= tol and nxt > NEXT_MISS
        ok &= good
        lines.append(f'  {key:6s} order {p}: largest scaled defect {mp.nstr(upto, 3):>10s} (tolerance '
                     f'{mp.nstr(tol, 3)}); order {p + 1} missed by {mp.nstr(nxt, 3)}  {"ok" if good else "FAIL"}')
        if not good:
            for k, r in enumerate(res, 1):
                if r > tol:
                    lines.append(f'      order {k}: {mp.nstr(r, 3)}')
    tim = sc.tab[IMPLICIT]
    ptol = max(tol, mp.mpf(10) ** -40)
    q = sc.stage_order(tim, ptol)
    qw = sc.weak_stage_order(tim, ptol)
    sa = stiffly_accurate(sc, tim, ptol)
    rinf = sc.R({IMPLICIT: -BIG})[0] if not sc.pair else sc.R({IMPLICIT: -BIG, EXPLICIT: mp.mpf(0)})[0]
    astab = sc.a_stable(tim, max(mp.mpf(10) ** -30, 100 * tol))
    lstab = astab and abs(rinf) <= max(mp.mpf(10) ** -30, 100 * tol)
    intl = sc.internal(tim)
    lines.append(f'  implicit: stage order {q}, weak stage order {qw}{"+" if qw == 8 else ""}, stiffly accurate '
                 f'{sa}, R(-inf) = {mp.nstr(rinf, 4)}, A-stable {astab}, L-stable {lstab}')
    lines.append(f'  internal stability at -inf: ({", ".join(mp.nstr(x, 3) for x in intl)})')
    if sc.pair:
        lims = [sc.R({EXPLICIT: ze, IMPLICIT: -BIG})[0] for ze in (mp.mpf(0), mp.mpf(-1), mp.mpf('-0.5'))]
        lines.append(f'  R(z_E, -inf) at z_E = 0, -1, -1/2: {", ".join(mp.nstr(x, 3) for x in lims)}')
        if abs(tim['am'][0, 0]) <= ptol:
            ah = mp.matrix([[tim['am'][i, j] for j in range(1, sc.s)] for i in range(1, sc.s)])
            av = mp.matrix([tim['am'][i, 0] for i in range(1, sc.s)])
            try:
                rii = (mp.lu_solve(ah, av))[sc.s - 2]
                lines.append(f'  type II limit R_inf = e^T A_hat^-1 a_hat = {mp.nstr(rii, 4)}')
            except ZeroDivisionError:
                lines.append('  type II limit: A_hat singular')
    # what the source states
    comp = {'stage_order': q, 'stiffly_accurate': sa, 'A_stable': astab, 'L_stable': lstab,
            'weak_stage_order': qw}
    if data.get('fully_implicit'):  # algebraic stability (notes/analysis.py, the same function analysis-check uses)
        bpos, lmin = analysis.algebraic_stability(tim['am'], tim['wm']['b'])
        comp['algebraically_stable'] = bpos and lmin >= -max(mp.mpf(10) ** -40, tol)
        lines.append(f"  algebraic stability: b >= 0 {bpos}, lambda_min(M) = {mp.nstr(lmin, 4)}")
    for key, val in comp.items():
        want = stated.get(key)
        if want is None:
            continue
        if want != val:
            ok = False
            lines.append(f'  stated {key} = {want}, computed {val}  FAIL')
    if stated.get('R_inf') is not None and abs(rinf - to_mp(parse(stated['R_inf'], {}))) > mp.mpf(10) ** -3:
        ok = False
        lines.append(f"  stated R(inf) = {stated['R_inf']}, computed {mp.nstr(rinf, 4)}  FAIL")
    if stated.get('R_int_minus_inf_stages'):
        want = [mp.mpf(x.replace('+', '')) for x in stated['R_int_minus_inf_stages']]
        diff = max(abs(w - x) for w, x in zip(want, intl))
        good = diff <= mp.mpf('0.0006')
        ok &= good
        lines.append(f'  stated internal stability (3 digits) reproduced within {mp.nstr(diff, 2)}  '
                     f'{"ok" if good else "FAIL"}')
    printed = [k[:-len('_printed')] for k in data if k.endswith('_printed') and k != 'digits_printed']
    if printed:  # a tableau published as decimals and polished: each polished entry within the printed digits
        pd = int(data.get('digits_printed', 10))

        def flat(v):
            return [x for r in v for x in r] if v and isinstance(v[0], list) else list(v)
        dif = max(abs(to_mp(parse(x, sc.symbols)) - to_mp(parse(y, sc.symbols))) /
                  max(mp.mpf(1), abs(to_mp(parse(y, sc.symbols))))
                  for key in printed for x, y in zip(flat(data[key]), flat(data[key + '_printed'])))
        good = dif <= 10 * mp.mpf(10) ** -pd
        ok &= good
        lines.append(f'  polished: {", ".join(printed)} within {mp.nstr(dif, 3)} of the printed {pd} digits  '
                     f'{"ok" if good else "FAIL"}')
    if sc.pair:  # the explicit tableau's SSP coefficient (Kraaijevanger's radius of absolute monotonicity)
        texp = sc.tab[EXPLICIT]
        cssp = ssp_radius(texp['am'], texp['wm']['b'])
        lines.append(f'  explicit tableau: SSP coefficient C = {mp.nstr(cssp, 6)}')
        if stated.get('ssp_order_ex') is not None:  # an IMEX-SSP pair: its explicit part must be SSP
            good = cssp > mp.mpf('0.5')
            ok &= good
            lines.append(f"  stated: the explicit part is SSP of order {stated['ssp_order_ex']}: C > 0  "
                         f"{'ok' if good else 'FAIL'}")
    if data.get('expect') == 'fail':
        lines.append(f'  expected to fail (a known misprint: {data.get("suspect", "")}): '
                     f'{"it fails, ok" if not ok else "IT PASSES: FAIL"}')
        return (not ok), lines
    return ok, lines


# ------------------------------------------------------------------------------------------------ polish
def polish_core(mp, s, a0, b0, sa, order, qw, trees, gamma):  # noqa: PLR0913
    """a0: s x s lower (incl. diag) mpf; b0: s mpf (ignored when sa); returns (a, b, largest change, final residual)."""
    idx = [(i, j) for i in range(s) for j in range(i + 1)]
    nb = 0 if sa else s

    def unpack(x):
        a = mp.matrix(s, s)
        for v, (i, j) in enumerate(idx):
            a[i, j] = x[v]
        b = [a[s - 1, j] for j in range(s)] if sa else [x[len(idx) + j] for j in range(s)]
        return a, b

    def conds(x):
        a, b = unpack(x)
        c = [sum(a[i, j] for j in range(s)) for i in range(s)]
        out = []
        cache = {}

        def phi(t):
            if t in cache:
                return cache[t]
            v = [mp.mpf(1)] * s
            for u in t:
                pu = phi(u)
                au = [sum(a[i, j] * pu[j] for j in range(s)) for i in range(s)]
                v = [v[i] * au[i] for i in range(s)]
            cache[t] = v
            return v
        for k in range(1, order + 1):
            for t in trees(k):
                out.append(sum(b[i] * phi(t)[i] for i in range(s)) - mp.mpf(1) / gamma(t))
        for k in range(2, qw + 1):
            tau = [sum(a[i, j] * c[j] ** (k - 1) for j in range(s)) - c[i] ** k / k for i in range(s)]
            v = tau
            for _ in range(s):
                out.append(sum(b[i] * v[i] for i in range(s)))
                v = [sum(a[i, j] * v[j] for j in range(s)) for i in range(s)]
        return out

    x0 = [a0[i][j] for (i, j) in idx] + ([] if sa else list(b0))
    x = list(x0)
    h = mp.mpf(10) ** -60
    for _ in range(8):
        f = conds(x)
        J = []
        for v in range(len(x)):
            xp = list(x); xp[v] += h
            fp = conds(xp)
            J.append([(fp[r] - f[r]) / h for r in range(len(f))])
        J = mp.matrix(J).T                                   # rows: conditions
        # independent rows: Gram-Schmidt in 100 digits, a row dropped when its remainder is below 1e-40
        keep, basis = [], []
        for r in range(J.rows):
            row = mp.matrix([J[r, k] for k in range(J.cols)])
            for q in basis:
                row -= (q.T * row)[0] * q
            nrm = mp.norm(row)
            if nrm > mp.mpf(10) ** -40:
                keep.append(r); basis.append(row / nrm)
        Jk = mp.matrix([[J[r, k] for k in range(J.cols)] for r in keep])
        fk = mp.matrix([f[r] for r in keep])
        dx = Jk.T * mp.lu_solve(Jk * Jk.T, fk)
        x = [x[v] - dx[v] for v in range(len(x))]
        if max(abs(y) for y in conds(x)) < mp.mpf(10) ** -80:
            break
    a, b = unpack(x)
    change = max(abs(x[v] - x0[v]) for v in range(len(x)))
    return a, b, change, max(abs(y) for y in conds(x))


def plain(t):
    """A one-colour tree as a plain rooted tree (sorted tuple of subtrees)."""
    return tuple(sorted(plain(u) for u in t[1]))


def plain_gamma(t) -> int:
    def size(u):
        return 1 + sum(size(v) for v in u)
    g = size(t)
    for u in t:
        g *= plain_gamma(u)
    return g


def polish(data: dict) -> dict:
    """A stiffly accurate DIRK published as decimals, projected onto its order and weak-stage-order conditions by the
    minimum-norm Gauss-Newton step (as #6 polished CF8): the change stays within the printed digits; the result is
    written with 40 digits, the printed values kept as a_printed."""
    sc = Scheme(data)
    t, s = sc.tab[IMPLICIT], sc.s
    a0 = [[t['am'][i, j] for j in range(s)] for i in range(s)]
    qw = (data.get('stated') or {}).get('weak_stage_order') or 1
    a, b, change, res = polish_core(mp, s, a0, t['wm']['b'], True, int(data['order']), int(qw),
                                    lambda k: [plain(u) for u in ctrees(k, (IMPLICIT,))], plain_gamma)
    out = dict(data)
    out['a_printed'], out['b_printed'], out['c_printed'] = data['a'], data['b'], data['c']
    out['a'] = [[mp.nstr(a[i, j], 40, strip_zeros=False) for j in range(i + 1)] for i in range(s)]
    out['b'] = [mp.nstr(x, 40, strip_zeros=False) for x in b]
    out['c'] = [mp.nstr(sum(a[i, j] for j in range(s)), 40, strip_zeros=False) for i in range(s)]
    out['digits'] = 38
    out['polished'] = (f'minimum-norm Gauss-Newton from the printed {data["digits"]} digits onto the order conditions '
                       f'up to {data["order"]} and the weak-stage-order conditions up to {qw}, stiff accuracy kept: '
                       f'largest change {mp.nstr(change, 3)}, conditions met to {mp.nstr(res, 3)}')
    return out


# ------------------------------------------------------------------------------------------------ Prothero-Robinson
def pr_errors(data: dict, lam, hs, T=mp.mpf(1)):
    """Global error at T of y' = lam (y - g) + g', g = sin(t + 1/2), y(0) = g(0): the stages solved exactly (a DIRK's
    one after the other, a fully implicit tableau's together)."""
    sc = Scheme(data)
    t = sc.tab[IMPLICIT]
    a, b, c = t['am'], t['wm']['b'], t['cm']
    g = lambda x: mp.sin(x + mp.mpf(1) / 2)          # noqa: E731
    dg = lambda x: mp.cos(x + mp.mpf(1) / 2)         # noqa: E731
    out = []
    for h in hs:
        n = int(mp.nint(T / h))
        y, tn = g(0), mp.mpf(0)
        for _ in range(n):
            if data.get('fully_implicit'):  # the coupled stages: (I - h lam A) K = lam (y - g(t_i)) + g'(t_i)
                ts = [tn + c[i] * h for i in range(sc.s)]
                m = mp.eye(sc.s) - h * lam * a
                K = mp.lu_solve(m, mp.matrix([lam * (y - g(x)) + dg(x) for x in ts]))
                y = y + h * sum(b[i] * K[i] for i in range(sc.s))
                tn += h
                continue
            K = []
            for i in range(sc.s):
                ti = tn + c[i] * h
                rhs = y + h * sum((a[i, j] * K[j] for j in range(i)), mp.mpf(0))
                # Y = rhs + h a_ii (lam (Y - g_i) + g'_i)
                Y = (rhs + h * a[i, i] * (-lam * g(ti) + dg(ti))) / (1 - h * a[i, i] * lam)
                K.append(lam * (Y - g(ti)) + dg(ti))
            y = y + h * sum(b[i] * K[i] for i in range(sc.s))
            tn += h
        out.append(abs(y - g(tn)))
    return out


PR_LAMBDA = -mp.mpf(10) ** 4     # the Prothero-Robinson setting step 2.3's test reproduces (selah_vv_dirk)
PR_STEPS = (5, 10, 20, 40, 80)


def pr_slope(data: dict):
    """The observed order of the last halving whose finer error is above 1e-12."""
    e = pr_errors(data, PR_LAMBDA, [mp.mpf(1) / n for n in PR_STEPS])
    i = max(k for k in range(len(e) - 1) if e[k + 1] > mp.mpf(10) ** -12)
    return mp.log(e[i] / e[i + 1]) / mp.log(2)


def pr_fortran(names: list[str]) -> str:
    """The predicted Prothero-Robinson errors (100 digits, rounded to 6) as a Fortran parameter for selah_vv_dirk."""
    rows = []
    by = {d['name']: d for d in load(names)}
    for d in [by[n] for n in names]:
        if 'a_im' in d or d.get('expect') == 'fail':
            continue
        e = pr_errors(d, PR_LAMBDA, [mp.mpf(1) / n for n in PR_STEPS])
        rows.append(', '.join(f'{mp.nstr(x, 6, min_fixed=0, max_fixed=0)}_R8P'.replace('e', 'e') for x in e))
    out = ['! generated by python3 -I notes/dirk-imex-check.py --pr-fortran (lambda = -1e4, 5 .. 80 steps): do not edit',
           f'real(R8P), parameter :: PR_PREDICTED({len(PR_STEPS)}, {len(rows)}) = reshape([ &']
    out += [f'   {r}, &' for r in rows[:-1]] + [f'   {rows[-1]}], [{len(PR_STEPS)}, {len(rows)}])']
    return '\n'.join(out) + '\n'


def summary(data: list[dict]) -> int:
    """One Markdown row per tableau: what the gates and the docs quote."""
    print('| scheme | kind | stages | order | q | q_w | stiffly accurate | A / L-stable | R(-inf) | PR slope | source |')
    print('|---|---|---|---|---|---|---|---|---|---|---|')
    bad = 0
    for d in data:
        good, lines = check(d)
        if d.get('expect') == 'fail':
            continue
        bad += not good
        sc = Scheme(d)
        tol = tolerance(sc)
        t = sc.tab[IMPLICIT]
        ptol = max(tol, mp.mpf(10) ** -40)
        q, qw = sc.stage_order(t, ptol), sc.weak_stage_order(t, ptol)
        sa = stiffly_accurate(sc, t, ptol)
        zs = {IMPLICIT: -BIG} if not sc.pair else {IMPLICIT: -BIG, EXPLICIT: mp.mpf(0)}
        rinf = sc.R(zs)[0]
        a_ok = sc.a_stable(t, max(mp.mpf(10) ** -30, 100 * tol))
        l_ok = a_ok and abs(rinf) <= max(mp.mpf(10) ** -30, 100 * tol)
        order = f"{d['order']}" + (f"({d['embedded_order']})" if int(d.get('embedded_order') or 0) else '')
        kind = f"IMEX {d.get('type', '')}" if sc.pair else 'FIRK' if d.get('fully_implicit') else ('ESDIRK' if abs(t['am'][0, 0]) <= ptol else
                                                          'SDIRK' if len({mp.nstr(t['am'][i, i], 20) for i in range(sc.s)}) == 1
                                                          else 'DIRK')
        slope = '' if sc.pair else mp.nstr(pr_slope(d), 3)
        rtxt = '0' if abs(rinf) <= max(mp.mpf(10) ** -30, 100 * tol) else mp.nstr(rinf, 4)
        print(f"| `{d['name']}` | {kind} | {sc.s} | {order} | {q} | {qw}{'+' if qw == 8 else ''} | "
              f"{'yes' if sa else 'no'} | {'yes' if a_ok else 'no'} / {'yes' if l_ok else 'no'} | {rtxt} | {slope} | "
              f"{d.get('cite', '')} |")
    return 1 if bad else 0


# ------------------------------------------------------------------------------------------------ Fortran
MAX_EXACT = 2 ** 24  # p._R_P/q._R_P only when p and q are exact in R4P too; 40 digits otherwise


def literal(x) -> str:
    """A Fortran R_P literal: p._R_P/q._R_P when both fit 2^24, otherwise 40 significant digits."""
    if isinstance(x, Fraction):
        if x == 0:
            return '0._R_P'
        if abs(x.numerator) < MAX_EXACT and x.denominator < MAX_EXACT:
            return f'{x.numerator}._R_P' if x.denominator == 1 else f'{x.numerator}._R_P/{x.denominator}._R_P'
        x = to_mp(x)
    txt = mp.nstr(mp.mpf(x), 40, min_fixed=-5, max_fixed=5, strip_zeros=True)
    if 'e' in txt:
        mant, ex = txt.split('e')
        return f"{mant if '.' in mant else mant + '.'}e{int(ex)}_R_P"
    return f"{txt if '.' in txt else txt + '.'}_R_P"


def wrap(text: str, width: int = 110) -> list[str]:
    words, lines, cur = text.split(), [], ''
    for w in words:
        if cur and len(cur) + 1 + len(w) > width:
            lines.append(cur)
            cur = w
        else:
            cur = f'{cur} {w}' if cur else w
    return lines + ([cur] if cur else [])


def fortran(data: dict) -> str:
    """The select-case block of one DIRK: the lower triangle of A with its diagonal, b, b_hat, c."""
    sc = Scheme(data)
    if sc.pair:
        raise SystemExit(f"{data['name']}: an IMEX pair, not a DIRK")
    t, s = sc.tab[IMPLICIT], sc.s
    out = [f"   case('{data['name']}')"]
    out += [f'      ! {line}' for line in wrap(data['source'])]
    out.append(f"      bt = zero_tableau({s}_I4P, {data['order']}_I4P)")
    if 'b_hat' in t['w']:
        out.append(f'      allocate(bt%b_hat({s})) ; bt%b_hat = 0._R_P')
        out.append(f"      bt%embedded_order = {data['embedded_order']}_I4P")
    for i in range(s):
        for j in range(s if data.get('fully_implicit') else i + 1):
            if t['a'][i][j] != 0:
                out.append(f'      bt%a({i + 1},{j + 1}) = {literal(t["a"][i][j])}')
    for key, w in t['w'].items():
        for i in range(s):
            if w[i] != 0:
                out.append(f'      bt%{key}({i + 1}) = {literal(w[i])}')
    for i in range(s):
        if t['c'][i] != 0:
            out.append(f'      bt%c({i + 1}) = {literal(t["c"][i])}')
    return '\n'.join(out)


def fortran_pair(data: dict) -> str:
    """The select-case block of one IMEX pair: the explicit tableau in a, b, c, b_hat, the implicit one in a_im, b_im,
    c_im, b_hat_im (the scheme's SELAH name is "scheme" when the file has one, else its "name")."""
    sc = Scheme(data)
    if not sc.pair:
        raise SystemExit(f"{data['name']}: a DIRK, not an IMEX pair")
    s = sc.s
    out = [f"   case('{data.get('scheme', data['name'])}')"]
    out += [f'      ! {line}' for line in wrap(data['source'])]
    out.append(f"      bt = zero_pair({s}_I4P, {data['order']}_I4P)")
    if int(data.get('embedded_order') or 0):
        out.append(f'      allocate(bt%b_hat({s}), bt%b_hat_im({s})) ; bt%b_hat = 0._R_P ; bt%b_hat_im = 0._R_P')
        out.append(f"      bt%embedded_order = {data['embedded_order']}_I4P")
    for colour, sfx in ((EXPLICIT, ''), (IMPLICIT, '_im')):
        t = sc.tab[colour]
        for i in range(s):
            for j in range(i + 1):
                if t['a'][i][j] != 0:
                    out.append(f'      bt%a{sfx}({i + 1},{j + 1}) = {literal(t["a"][i][j])}')
        for key, w in t['w'].items():
            for i in range(s):
                if w[i] != 0:
                    out.append(f'      bt%{key}{sfx}({i + 1}) = {literal(w[i])}')
        for i in range(s):
            if t['c'][i] != 0:
                out.append(f'      bt%c{sfx}({i + 1}) = {literal(t["c"][i])}')
    return '\n'.join(out)


def module_imex(names: list[str]) -> str:
    """The Fortran module selah_schemes_imex.F90, generated from the catalogue's IMEX files (each checked first)."""
    tables = [d for d in load(names) if 'a_im' in d and d.get('expect') != 'fail' and d.get('selah', True)]
    for d in tables:
        ok, lines = check(d)
        if not ok:
            raise SystemExit('\n'.join(lines))
    tables.sort(key=lambda d: d.get('scheme', d['name']))
    head = """!< SELAH, L0: the IMEX (additive) Runge–Kutta pairs of issue #13 (generated: do not edit).
module selah_schemes_imex
!< SELAH, L0: the IMEX (additive) Runge–Kutta pairs of issue #13 (generated: do not edit).
!<
!< Written by `python3 -I notes/dirk-imex-check.py --module-imex > src/lib/selah_schemes_imex.F90` from the published
!< coefficients in `notes/methods/imex/<name>.json`, after it has checked each pair against every order condition up to
!< its order (two-coloured trees: the coupling conditions included) in 100-digit arithmetic, and its stiff limits
!< against what its source states. The explicit tableau is a, b, c (b_hat), the implicit one a_im, b_im, c_im
!< (b_hat_im), lower triangular with its diagonal. Rationals whose numerator and denominator are exact in single
!< precision are typed p/q; every other coefficient as 40 significant digits, rounded once by the compiler. The scheme
!< names and IMEX_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_imex`.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_imex

contains
   pure function butcher_imex(scheme) result(bt)
   !< The two tableaux of one of these pairs (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableaux.

   select case(trim(adjustl(scheme)))
"""
    tail = """
   endselect
   endfunction butcher_imex

   pure function zero_pair(s, p) result(bt)
   !< A zero pair of s stages and declared order p.
   integer(I4P), intent(in) :: s  !< Stages.
   integer(I4P), intent(in) :: p  !< Order.
   type(butcher_tableau)    :: bt !< Tableaux.

   bt%stages = s
   bt%order = p
   allocate(bt%a(s,s), bt%b(s), bt%c(s), bt%a_im(s,s), bt%b_im(s), bt%c_im(s))
   bt%a = 0._R_P
   bt%b = 0._R_P
   bt%c = 0._R_P
   bt%a_im = 0._R_P
   bt%b_im = 0._R_P
   bt%c_im = 0._R_P
   endfunction zero_pair
endmodule selah_schemes_imex
"""
    return head + '\n'.join(fortran_pair(d) for d in tables) + tail


def module(names: list[str]) -> str:
    """The Fortran module selah_schemes_dirk.F90, generated from the catalogue's DIRK files (each checked first)."""
    tables = [d for d in load(names) if 'a_im' not in d and d.get('expect') != 'fail' and not d.get('fully_implicit')]
    for d in tables:
        ok, lines = check(d)
        if not ok:
            raise SystemExit('\n'.join(lines))
    head = """!< SELAH, L0: the diagonally implicit Runge–Kutta tableaux of issue #13 (generated: do not edit).
module selah_schemes_dirk
!< SELAH, L0: the diagonally implicit Runge–Kutta tableaux of issue #13 (generated: do not edit).
!<
!< Written by `python3 -I notes/dirk-imex-check.py --module > src/lib/selah_schemes_dirk.F90` from the published
!< coefficients in `notes/methods/dirk/<name>.json`, after it has checked each tableau against every order condition up
!< to its order in 100-digit arithmetic (and its stage order, stiff accuracy and stiff limits against what its source
!< states). Rationals whose numerator and denominator are exact in single precision are typed p/q; every other
!< coefficient as 40 significant digits, rounded once by the compiler. A is lower triangular, its diagonal included.
!< The scheme names, their constants and RK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_dirk`.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_dirk

contains
   pure function butcher_dirk(scheme) result(bt)
   !< Butcher tableau of one of these schemes (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau.

   select case(trim(adjustl(scheme)))
"""
    tail = """
   endselect
   endfunction butcher_dirk

   pure function zero_tableau(s, p) result(bt)
   !< A zero Butcher tableau of s stages and declared order p (as selah_schemes's).
   integer(I4P), intent(in) :: s  !< Stages.
   integer(I4P), intent(in) :: p  !< Order.
   type(butcher_tableau)    :: bt !< Tableau.

   bt%stages = s
   bt%order = p
   allocate(bt%a(s,s), bt%b(s), bt%c(s))
   bt%a = 0._R_P
   bt%b = 0._R_P
   bt%c = 0._R_P
   endfunction zero_tableau
endmodule selah_schemes_dirk
"""
    return head + '\n'.join(fortran(d) for d in tables) + tail


def module_firk(names: list[str]) -> str:
    """The Fortran module selah_schemes_firk.F90, generated from the fully implicit tableaux (each checked first)."""
    tables = [d for d in load(names) if d.get('fully_implicit')]
    for d in tables:
        ok, lines = check(d)
        if not ok:
            raise SystemExit('\n'.join(lines))
    head = """!< SELAH, L0: the fully implicit Runge–Kutta tableaux of issue #17 (generated: do not edit).
module selah_schemes_firk
!< SELAH, L0: the fully implicit Runge–Kutta tableaux of issue #17 (generated: do not edit).
!<
!< Written by `python3 -I notes/dirk-imex-check.py --module-firk > src/lib/selah_schemes_firk.F90` from the published
!< coefficients in `notes/methods/firk/<name>.json` (the four-stage tableaux of #19, which no source prints: A and b
!< built from the nodes by the family's defining conditions), after it has checked each tableau against every order
!< condition up to its order in 100-digit arithmetic (and its stage order, stiff accuracy, stiff limits and algebraic
!< stability against what its source states). Rationals whose numerator and denominator are exact in single precision
!< are typed p/q; every other coefficient as 40 significant digits, rounded once by the compiler. A is full: every stage
!< couples every other. The scheme names and FIRK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_firk`.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_firk

contains
   pure function butcher_firk(scheme) result(bt)
   !< Butcher tableau of one of these schemes (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau.

   select case(trim(adjustl(scheme)))
"""
    tail = """
   endselect
   endfunction butcher_firk

   pure function zero_tableau(s, p) result(bt)
   !< A zero Butcher tableau of s stages and declared order p (as selah_schemes's).
   integer(I4P), intent(in) :: s  !< Stages.
   integer(I4P), intent(in) :: p  !< Order.
   type(butcher_tableau)    :: bt !< Tableau.

   bt%stages = s
   bt%order = p
   allocate(bt%a(s,s), bt%b(s), bt%c(s))
   bt%a = 0._R_P
   bt%b = 0._R_P
   bt%c = 0._R_P
   endfunction zero_tableau
endmodule selah_schemes_firk
"""
    return head + '\n'.join(fortran(d) for d in tables) + tail


def load(names: list[str]) -> list[dict]:
    files = sorted(DATA.glob('dirk/*.json')) + sorted(DATA.glob('imex/*.json')) + sorted(DATA.glob('firk/*.json'))
    found = [json.loads(f.read_text()) for f in files]
    return [d for d in found if not names or d['name'] in names or d.get('scheme') in names]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('names', nargs='*')
    ap.add_argument('--trees', action='store_true')
    ap.add_argument('--pr')
    ap.add_argument('--summary', action='store_true')
    ap.add_argument('--pr-fortran', action='store_true', help='print the predicted Prothero-Robinson errors (Fortran)')
    ap.add_argument('--polish', help='print the polished JSON of a DIRK published as decimals')
    ap.add_argument('--fortran', help='print the Fortran block of one DIRK')
    ap.add_argument('--module', action='store_true', help='print selah_schemes_dirk.F90 (the DIRKs named, else all)')
    ap.add_argument('--module-imex', action='store_true',
                    help='print selah_schemes_imex.F90 (the IMEX pairs named, else all)')
    ap.add_argument('--module-firk', action='store_true',
                    help='print selah_schemes_firk.F90 (the fully implicit tableaux named, else all)')
    ap.add_argument('--data', type=Path, help='the directory holding dirk/, imex/ and firk/ (default notes/methods)')
    args = ap.parse_args()
    if args.data:
        global DATA
        DATA = args.data
    if args.summary:
        return summary(load(args.names))
    if args.pr_fortran:
        sys.stdout.write(pr_fortran(args.names))
        return 0
    if args.polish:
        print(json.dumps(polish(load([args.polish])[0]), indent=1, ensure_ascii=False))
        return 0
    if args.fortran:
        print(fortran(load([args.fortran])[0]))
        return 0
    if args.module:
        sys.stdout.write(module(args.names))
        return 0
    if args.module_imex:
        sys.stdout.write(module_imex(args.names))
        return 0
    if args.module_firk:
        sys.stdout.write(module_firk(args.names))
        return 0
    if args.trees:
        for k in range(1, 8):
            n = len(ctrees(k, (EXPLICIT, IMPLICIT)))
            print(f'order {k}: {len(ctrees(k, (IMPLICIT,)))} rooted trees, {n} two-coloured trees, '
                  f'{coupling_count(k)} coupling conditions with b and c shared')
        return 0
    if args.pr:
        data = load([args.pr])[0]
        errs = pr_errors(data, PR_LAMBDA, [mp.mpf(1) / n for n in PR_STEPS])
        slopes = [mp.log(errs[i] / errs[i + 1]) / mp.log(2) for i in range(len(errs) - 1)]
        print(f"{data['name']}: lambda = -1e4, 5 .. 80 steps, errors "
              f"{', '.join(mp.nstr(e, 3) for e in errs)}; slopes {', '.join(mp.nstr(x, 3) for x in slopes)}")
        return 0
    _ssp_selftest()
    data = load(args.names)
    if not data:
        print('no tableau found')
        return 1
    bad = 0
    built = construction_selftest()
    print('\n'.join(built) if built else 'construction: every printed fully implicit tableau rebuilt from its nodes '
          'within 1e-60')
    for d in data:
        good, lines = check(d)
        print('\n'.join(lines))
        bad += not good
    print(f'{len(data)} tableaux, {len(data) - bad} as expected, {bad} not')
    return 1 if bad or built else 0


if __name__ == '__main__':
    sys.exit(main())
