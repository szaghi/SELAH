#!/usr/bin/env python3
"""The explicit Runge-Kutta tableaux of SELAH issue #11 (phase 2), checked against their order conditions.

Why this script exists: every tableau #11 adds is typed from its paper. A transcription error, a misprint in the
paper or a coefficient published to too few digits changes the order of the scheme, and the observed order cannot
show it above order 6 (double precision). This script reads each tableau as published (notes/methods/<name>.json:
exact rationals and surds, or the paper's decimals with their digit count), checks it against every order condition
up to its order (each rooted tree) in 100-digit arithmetic, and prints the Fortran literals SELAH types.

Acceptance (#11, section 4 *Coefficients*):

- exact coefficients (rationals, surds): every condition up to the order within 1e-60;
- decimals published to d digits: every condition within 10 * 10^-d times max(1, the condition's absolute sum);
- some condition of the next order misses by more than 1e-6 relative to its target, |gamma(t) w.phi(t) - 1| (the order
  is exact; an absolute bound would reject the pairs tuned for a small error, verner-98e's order-10 residuals being
  6e-8 against targets 1/gamma(t) down to 1/10!), and c = A 1.

The embedded weights b_hat (and b_hat2, a second estimate) are checked the same way at their own order.

Usage:
    python3 -I notes/methods-check.py [names...]            check (default: every notes/methods/*.json)
    python3 -I notes/methods-check.py --fortran NAME         print the Fortran select-case block of one tableau
    python3 -I notes/methods-check.py --summary              one line per tableau, for the docs
    python3 -I notes/methods-check.py --module fixed|pairs   print the generated module selah_schemes_<kind>.F90

The JSON format: {"name", "title", "source", "provenance", "exact": bool, "digits": int|null, "stages", "order",
"embedded_order" (0 if none), "embedded_order2" (optional), "c": [s], "a": [[], [a21], [a31, a32], ...] (row i holds
a(i,1:i-1)), "b": [s], "b_hat": [s] (optional), "b_hat2": [s] (optional)}; every number is a string: "p/q", a decimal,
or an expression of sqrt (e.g. "(6-sqrt(6))/10").
"""

from __future__ import annotations

import argparse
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
NEXT_MISS = mp.mpf(10) ** -6  # relative: |gamma(t) w.phi(t) - 1| of some tree of the next order
RATIONAL = re.compile(r'^\s*([+-]?\d+)\s*(?:/\s*(\d+))?\s*$')
DECIMAL = re.compile(r'^\s*[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?\s*$')
MAX_EXACT = 2 ** 24  # p._R_P/q._R_P only when p and q are exact in R4P too; 40 digits otherwise
# The catalogue: the tableaux SELAH types from these files, by generated module (the SSP schemes, whose primary form
# is Shu-Osher, are typed by hand in selah_schemes.F90 and are only checked here).
FIXED = ['runge-2', 'heun-2', 'kutta-3', 'ralston-4', 'shanks-4', 'butcher-6', 'shanks-7', 'shanks-7b', 'shanks-8',
         'cooper-verner-8', 'tmy-7s', 'stepanov-10', 'zhang-10',
         # #14, phase 2 (step 2.1)
         'heun-3', 'ralston-2', 'wang-spiteri-21', 'wang-spiteri-32', 'wang-spiteri-33', 'wang-spiteri-53',
         # #14, phase 2 (step 2.4): the 3S* schemes without an estimate
         'pkd-53-3s', 'pkd-94-3s', 'pkd-105-3s',
         # #16, step 1.1: Ruuth & Spiteri's downwind-biased SSP schemes of order 5
         'ssp-downwind-75', 'ssp-downwind-85', 'ssp-downwind-95',
         # #18, step 1.1: integral deferred correction (notes/extrapolation-check.py)
         'idc-3', 'idc-4']
PAIRS = ['bs-32', 'fehlberg-45', 'tsitouras-54', 'stepanov-54', 'pp-54a', 'pp-54b', 'dopri-65', 'tsit-pap-64',
         'verner-65a', 'verner-65r', 'tsit-pap-75', 'verner-76e', 'verner-76r', 'sharp-smart-76', 'fehlberg-78',
         'verner-78a', 'tsit-pap-86', 'dopri-87', 'verner-87e', 'verner-87r', 'enright-ver-87',
         'fehlberg-89', 'verner-89', 'tsitouras-98', 'verner-98e', 'verner-98r', 'sharp-98', 'dopri-853', 'bs-54',
         # #14, phase 2 (step 2.1)
         'merson-43', 'zonneveld-43', 'fehlberg-34', 'higham-hall-54', 'higham-hall-54s',
         # #14, phase 2 (step 2.3): the Kennedy-Carpenter-Lewis low-storage pairs
         'kcl-32-2r', 'kcl-43-2r', 'kcl-54-2r', 'kcl-43-3r', 'kcl-54-3r',
         # #14, phase 2 (step 2.4): the 3S* pairs
         'ketcheson-43-3s', 'rdpk-32-3s', 'rdpk-43-3s', 'rdpk-54-3s',
         # #18, step 1.1: Euler and midpoint extrapolation, the lower chains' combination the estimate
         'euler-ex-3', 'euler-ex-4', 'euler-ex-5', 'euler-ex-6', 'midpoint-ex-4', 'midpoint-ex-6', 'midpoint-ex-8']


# ------------------------------------------------------------------------------------------------ numbers
def parse(text: str):
    """A coefficient: Fraction when rational, mpf otherwise."""
    text = str(text).strip()
    m = RATIONAL.match(text)
    if m:
        return Fraction(int(m.group(1)), int(m.group(2) or 1))
    if DECIMAL.match(text):
        return mp.mpf(text.replace('d', 'e').replace('D', 'e'))
    if not re.fullmatch(r'[0-9+\-*/(). sqrt]+', text):
        raise ValueError(f'coefficient {text!r}: only rationals, decimals and sqrt expressions')
    text = re.sub(r'(\d+\.?\d*)', r"M('\1')", text)  # every literal an mpf: p/q*sqrt(6) must not divide in floats
    return eval(text, {'__builtins__': {}}, {'sqrt': mp.sqrt, 'M': mp.mpf})  # noqa: S307 (checked above)


def to_mp(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, Fraction) else mp.mpf(x)


# ------------------------------------------------------------------------------------------------ rooted trees
@lru_cache(maxsize=None)
def trees(order: int) -> tuple:
    """Rooted trees of a given order, each a sorted tuple of its subtrees (canonical form)."""
    if order == 1:
        return ((),)
    out = set()
    for parts in partitions(order - 1):
        for combo in multiset_products(parts):
            out.add(tuple(sorted(combo)))
    return tuple(sorted(out))


def partitions(n: int, largest: int | None = None):
    largest = n if largest is None else largest
    if n == 0:
        yield ()
        return
    for k in range(min(n, largest), 0, -1):
        for rest in partitions(n - k, k):
            yield (k, *rest)


def multiset_products(parts):
    """Every multiset of subtrees with the given orders (orders non-increasing; equal orders non-decreasing trees)."""
    if not parts:
        yield ()
        return
    first, rest = parts[0], parts[1:]
    for t in trees(first):
        for tail in multiset_products(rest):
            if tail and rest[0] == first and tail[0] < t:
                continue
            yield (t, *tail)


def tree_order(t) -> int:
    return 1 + sum(tree_order(u) for u in t)


@lru_cache(maxsize=None)
def gamma(t) -> int:
    g = tree_order(t)
    for u in t:
        g *= gamma(u)
    return g


# ------------------------------------------------------------------------------------------------ conditions
class Tableau:
    def __init__(self, data: dict):
        self.data = data
        self.s = int(data['stages'])
        self.exact_flag = bool(data['exact'])
        self.c = [parse(x) for x in data['c']]
        rows = data['a']
        if len(rows) != self.s or any(len(rows[i]) != i for i in range(self.s)):
            raise ValueError(f"{data['name']}: a must have {self.s} rows, row i holding i-1 entries")
        self.a = [[parse(x) for x in row] for row in rows]
        self.weights = {'b': [parse(x) for x in data['b']]}
        for key in ('b_hat', 'b_hat2'):
            if data.get(key):
                self.weights[key] = [parse(x) for x in data[key]]
        for key, w in self.weights.items():
            if len(w) != self.s:
                raise ValueError(f"{data['name']}: {key} has {len(w)} entries, not {self.s}")
        if len(self.c) != self.s:
            raise ValueError(f"{data['name']}: c has {len(self.c)} entries, not {self.s}")
        self.exact = all(isinstance(x, Fraction) for x in self.all_numbers())
        self.am = [[to_mp(x) for x in row] for row in self.a]
        self.cache: dict = {}

    def all_numbers(self):
        yield from self.c
        for row in self.a:
            yield from row
        for w in self.weights.values():
            yield from w

    def num(self, x):
        return x if self.exact else to_mp(x)

    def phi(self, t, absolute: bool):
        """Stage vector of tree t: phi_i = prod_u (A phi(u))_i."""
        key = (t, absolute)
        if key in self.cache:
            return self.cache[key]
        one = Fraction(1) if self.exact else mp.mpf(1)
        v = [one] * self.s
        for u in t:
            pu = self.phi(u, absolute)
            au = []
            for i in range(self.s):
                acc = Fraction(0) if self.exact else mp.mpf(0)
                for j in range(i):
                    aij = self.a[i][j] if self.exact else self.am[i][j]
                    acc += (abs(aij) if absolute else aij) * pu[j]
                au.append(acc)
            v = [v[i] * au[i] for i in range(self.s)]
        self.cache[key] = v
        return v

    def residuals(self, key: str, order: int):
        """Per order k <= order: (largest |b^T phi(t) - 1/gamma(t)|, its scale max(1, |b|^T |phi(t)|))."""
        w = [self.num(x) for x in self.weights[key]]
        out = []
        for k in range(1, order + 1):
            worst, scale = mp.mpf(0), mp.mpf(1)
            for t in trees(k):
                p = self.phi(t, False)
                r = sum(w[i] * p[i] for i in range(self.s)) - Fraction(1, gamma(t))
                r = abs(to_mp(r)) if self.exact else abs(r)
                pa = self.phi(t, True)
                sc = max(mp.mpf(1), to_mp(sum(abs(w[i]) * pa[i] for i in range(self.s))))
                if r / sc > worst / scale:
                    worst, scale = r, sc
            out.append((worst, scale))
        return out

    def next_order_miss(self, key: str, order: int):
        """Largest relative defect |gamma(t) w^T phi(t) - 1| over the trees of the given order."""
        w = [self.num(x) for x in self.weights[key]]
        worst = mp.mpf(0)
        for t in trees(order):
            p = self.phi(t, False)
            r = to_mp(gamma(t) * sum(w[i] * p[i] for i in range(self.s)) - 1)
            worst = max(worst, abs(r))
        return worst

    def row_sum_defect(self):
        """Largest |c_i - sum_j a_ij| / max(1, sum_j |a_ij|): scaled as the conditions are (rows of large entries)."""
        return max(abs(to_mp(self.c[i]) - sum(self.am[i])) / max(mp.mpf(1), sum(abs(x) for x in self.am[i]))
                   for i in range(self.s))


def check(data: dict) -> tuple[bool, list[str]]:
    tb = Tableau(data)
    name = data['name']
    lines, ok = [], True
    digits = data.get('digits')
    if tb.exact_flag and not tb.exact and not any(isinstance(x, mp.mpf) for x in tb.all_numbers()):
        pass
    if tb.exact_flag:
        tol = EXACT_TOL
    else:
        if not digits:
            return False, [f'{name}: decimals need "digits"']
        tol = 10 * mp.mpf(10) ** -int(digits)
    d = tb.row_sum_defect()
    if d > tol:
        ok = False
    lines.append(f'{name}: {tb.s} stages, c = A 1 within {mp.nstr(d, 3)} (scaled)')
    orders = {'b': int(data['order'])}
    if 'b_hat' in tb.weights:
        orders['b_hat'] = int(data['embedded_order'])
    if 'b_hat2' in tb.weights:
        orders['b_hat2'] = int(data['embedded_order2'])
    for key, p in orders.items():
        res = tb.residuals(key, p)
        upto = max(r / s for r, s in res[:p])
        nxt = tb.next_order_miss(key, p + 1)
        good = upto <= tol and nxt > NEXT_MISS
        ok &= good
        lines.append(f'  {key:6s} order {p:2d}: largest scaled residual up to it {mp.nstr(upto, 3):>10s} '
                     f'(tolerance {mp.nstr(tol, 3)}); at order {p + 1}, relative: {mp.nstr(nxt, 3)}  '
                     f'{"ok" if good else "FAIL"}')
        if not good:
            for k, (r, s) in enumerate(res[:p], 1):
                if r / s > tol:
                    lines.append(f'      order {k}: {mp.nstr(r, 3)} (scale {mp.nstr(s, 3)})')
    return ok, lines


# ------------------------------------------------------------------------------------------------ Fortran
def literal(x) -> str:
    """A Fortran R_P literal: p._R_P/q._R_P when both fit 2^53, otherwise 40 significant digits."""
    if isinstance(x, Fraction):
        if x == 0:
            return '0._R_P'
        if abs(x.numerator) < MAX_EXACT and x.denominator < MAX_EXACT:
            if x.denominator == 1:
                return f'{x.numerator}._R_P'
            return f'{x.numerator}._R_P/{x.denominator}._R_P'
        x = to_mp(x)
    s = mp.nstr(mp.mpf(x), 40, min_fixed=-5, max_fixed=5, strip_zeros=True)
    if 'e' in s:
        mant, ex = s.split('e')
        if '.' not in mant:
            mant += '.'
        return f'{mant}e{int(ex)}_R_P'
    if '.' not in s:
        s += '.'
    return f'{s}_R_P'


def fortran(data: dict) -> str:
    tb = Tableau(data)
    s = tb.s
    out = [f"   case('{data['name']}')"]
    out += [f'      ! {line}' for line in wrap(data['source'] + ('; ' + data['remark'] if data.get('remark') else ''))]
    out.append(f"      bt = zero_tableau({s}_I4P, {data['order']}_I4P)")
    for key, order_key in (('b_hat', 'embedded_order'), ('b_hat2', 'embedded_order2')):
        if key in tb.weights:
            out.append(f'      allocate(bt%{key}({s})) ; bt%{key} = 0._R_P')
            out.append(f"      bt%{order_key} = {data[order_key]}_I4P")
    for i in range(s):
        for j in range(i):
            if tb.a[i][j] != 0:
                out.append(f'      bt%a({i + 1},{j + 1}) = {literal(tb.a[i][j])}')
    for key, w in tb.weights.items():
        for i in range(s):
            if w[i] != 0:
                out.append(f'      bt%{key}({i + 1}) = {literal(w[i])}')
    for i in range(s):
        if tb.c[i] != 0:
            out.append(f'      bt%c({i + 1}) = {literal(tb.c[i])}')
    if 'downwind' in data:  # #16: the stages with b_k < 0 evaluate the downwind residual
        out.append('      bt%downwind = .true.')
    return '\n'.join(out)


def wrap(text: str, width: int = 110) -> list[str]:
    words, lines, cur = text.split(), [], ''
    for w in words:
        if cur and len(cur) + 1 + len(w) > width:
            lines.append(cur)
            cur = w
        else:
            cur = f'{cur} {w}' if cur else w
    return lines + ([cur] if cur else [])


MODULE_DOC = {
    'fixed': 'the fixed-step explicit Runge–Kutta tableaux of issue #11',
    'pairs': 'the embedded explicit Runge–Kutta pairs of issue #11',
}


def module(kind: str) -> str:
    """The Fortran module selah_schemes_<kind>.F90, generated from the catalogue's files."""
    names = FIXED if kind == 'fixed' else PAIRS
    tables = load(names)
    for d in tables:
        ok, lines = check(d)
        if not ok:
            raise SystemExit('\n'.join(lines))
    head = f'''!< SELAH, L0: {MODULE_DOC[kind]} (generated: do not edit).
module selah_schemes_{kind}
!< SELAH, L0: {MODULE_DOC[kind]} (generated: do not edit).
!<
!< Written by `python3 -I notes/methods-check.py --module {kind} > src/lib/selah_schemes_{kind}.F90` from the published
!< coefficients in `notes/methods/<name>.json`, after it has checked each tableau against every order condition up to its
!< order in 100-digit arithmetic. Rationals whose numerator and denominator are exact in single precision are typed
!< p/q; every other coefficient as 40 significant digits, rounded once by the compiler. The scheme names, their
!< constants and RK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_{kind}` for these names.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_{kind}

contains
   pure function butcher_{kind}(scheme) result(bt)
   !< Butcher tableau of one of these schemes (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau.

   select case(trim(adjustl(scheme)))
'''
    body = '\n'.join(fortran(d) for d in tables)
    tail = f'''
   endselect
   endfunction butcher_{kind}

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
endmodule selah_schemes_{kind}
'''
    return head + body + tail


def load(names: list[str]) -> list[dict]:
    files = [DATA / f'{n}.json' for n in names] if names else sorted(DATA.glob('*.json'))
    return [json.loads(f.read_text()) | {'_file': f.name} for f in files]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('names', nargs='*')
    ap.add_argument('--fortran', action='store_true')
    ap.add_argument('--summary', action='store_true')
    ap.add_argument('--module', choices=('fixed', 'pairs'), help='print the generated module')
    args = ap.parse_args()
    if args.module:
        print(module(args.module), end='')
        return 0
    tables = load(args.names)
    if args.fortran:
        for d in tables:
            print(fortran(d))
        return 0
    failed = 0
    for d in tables:
        try:
            ok, lines = check(d)
        except (ValueError, KeyError) as exc:
            ok, lines = False, [f"{d.get('name', d['_file'])}: {exc}"]
        if args.summary:
            print(f"{d['name']:16s} {d['stages']:3d} {d['order']:3d} {d.get('embedded_order', 0):3d} "
                  f"{'exact' if d['exact'] else str(d['digits']) + ' digits':10s} {'ok' if ok else 'FAIL'}")
        else:
            print('\n'.join(lines))
        failed += not ok
    print(f'{len(tables) - failed} of {len(tables)} tableaux meet their order conditions')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
