#!/usr/bin/env python3
"""The linear multistep schemes of SELAH issue #14 (phase 2): Nystrom, Milne-Simpson, and the IMEX multistep schemes.

Why this script exists: the weights SELAH types (src/lib/selah_lmm.F90) must be the exact ones, and the properties the
docs state (order, the root condition, the parasitic root's growth) must be computed, not copied. This script solves
each scheme's weights in exact rationals from the polynomial-exactness conditions, prints the 40-digit literals SELAH
types and checks the typed ones against them, and computes in 60-digit arithmetic what the docs and the tests state.

- Nystrom (explicit, Hairer, Norsett & Wanner I, section III.1, eq. 1.13): u^{n+1} = u^{n-1} + dt sum_{j=1..k} b_j
  R^{n+1-j}, exact on t^q for q <= k: order k. k <= 2 is the leapfrog (b = 2, 0): `nystrom-<k>` for 3 <= k <= 16.
- Milne-Simpson (implicit, ibid., eq. 1.14): u^{n+1} = u^{n-1} + dt sum_{j=0..k} b_j R^{n+1-j}, exact for q <= k + 1:
  order k + 1, except k = 2 (Simpson's rule), of order 4, which k = 3 repeats with b_3 = 0; k = 1 is the leapfrog and
  k = 0 is of order 1. `milne-simpson-<k>` for k = 2 and 4 <= k <= 15.
- Both are weakly stable: rho(zeta) = zeta^2 - 1 has the roots 1 and -1 (k >= 2: rho = zeta^k - zeta^{k-2}, roots 0
  too). On u' = mu u the parasitic root zeta_2(z), zeta_2(0) = -1, leaves the unit circle for real z < 0: its modulus is
  printed per scheme at z = -1/10, the rate selah_test_lmm observes on u' = -u.

Usage:
    python3 -I notes/multistep-check.py                    check (rationals, orders, typed literals, roots)
    python3 -I notes/multistep-check.py --fortran nystrom|milne-simpson   print the select-case block of the weights
"""

from __future__ import annotations

import argparse
import re
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parent.parent
LMM = ROOT / 'src/lib/selah_lmm.F90'
mp.mp.dps = 60
NYSTROM = range(3, 17)
MILNE_SIMPSON = [2, *range(4, 16)]
Z_PARASITIC = mp.mpf(-1) / 10


def solve(m: list[list[Fraction]]) -> list[Fraction]:
    """The solution of the square system m (augmented: the last column is the right-hand side), exactly."""
    n = len(m)
    m = [row[:] for row in m]
    for c in range(n):
        p = next(i for i in range(c, n) if m[i][c] != 0)
        m[c], m[p] = m[p], m[c]
        for i in range(n):
            if i != c and m[i][c] != 0:
                f = m[i][c] / m[c][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[c], strict=True)]
    return [m[i][n] / m[i][i] for i in range(n)]


def power(x: Fraction, e: int) -> Fraction:
    """x^e with 0^0 = 1."""
    return Fraction(1) if e == 0 else x ** e


def two_step_weights(levels: range) -> list[Fraction]:
    """b_j, j in levels, of u^{n+1} = u^{n-1} + dt sum_j b_j R^{n+1-j}, exact on t^q for q <= len(levels).

    t^{n+1-j} = 1 - j: 1 - (-1)^q = q sum_j b_j (1 - j)^(q - 1)."""
    js = list(levels)
    m = [[q * power(Fraction(1 - j), q - 1) for j in js] + [1 - Fraction(-1) ** q] for q in range(1, len(js) + 1)]
    return solve(m)


def nystrom(k: int) -> tuple[list[Fraction], list[Fraction]]:
    """a(1:K), b(0:K) of `nystrom-<k>`, K = k levels (k >= 3)."""
    b = two_step_weights(range(1, k + 1))
    a = [Fraction(0)] * k
    a[1] = Fraction(1)
    return a, [Fraction(0), *b]


def milne_simpson(k: int) -> tuple[list[Fraction], list[Fraction]]:
    """a(1:K), b(0:K) of `milne-simpson-<k>`, K = max(k, 2) levels."""
    b = two_step_weights(range(0, k + 1))
    kk = max(k, 2)
    a = [Fraction(0)] * kk
    a[1] = Fraction(1)
    return a, b + [Fraction(0)] * (kk + 1 - len(b))


def order(a: list[Fraction], b: list[Fraction]) -> int:
    """The largest p with the scheme exact on t^q, q <= p (exact history)."""
    k = len(a)
    q = 0
    while q < 60:
        q += 1
        lhs = 1 - sum(a[j - 1] * power(Fraction(1 - j), q) for j in range(1, k + 1))
        rhs = q * sum(b[j] * power(Fraction(1 - j), q - 1) for j in range(k + 1))
        if lhs != rhs:
            return q - 1
    return q


def roots(a: list[Fraction], b: list[Fraction], z: mp.mpf) -> list[mp.mpc]:
    """The roots of rho(zeta) - z sigma(zeta)."""
    k = len(a)
    af = [mp.mpf(x.numerator) / x.denominator for x in a]
    bf = [mp.mpf(x.numerator) / x.denominator for x in b]
    coeff = [1 - z * bf[0]] + [-af[j - 1] - z * bf[j] for j in range(1, k + 1)]
    return mp.polyroots(coeff, maxsteps=400, extraprec=200)


def parasitic(a: list[Fraction], b: list[Fraction], z: mp.mpf) -> mp.mpf:
    """The largest |zeta| of the roots other than the principal one (the one nearest e^z): the growth per step of a
    parasitic mode (for small z, zeta_2 near -1; for large k another spurious root can be larger)."""
    rs = roots(a, b, z)
    principal = min(rs, key=lambda r: abs(r - mp.exp(z)))
    return max(abs(r) for r in rs if r is not principal)


def literal(x: Fraction) -> str:
    """The 40-digit R_P literal of x."""
    v = mp.mpf(x.numerator) / x.denominator
    return mp.nstr(v, 40, min_fixed=-mp.inf, max_fixed=mp.inf, strip_zeros=False) + '_R_P'


def fortran(family: str) -> str:
    """The select-case block of `<family>_beta(k)`: b(lo:hi) per k."""
    ks, f, lo = (NYSTROM, nystrom, 1) if family == 'nystrom' else (MILNE_SIMPSON, milne_simpson, 0)
    out = []
    for k in ks:
        b = f(k)[1]
        hi = k
        vals = [literal(x) for x in b[lo:hi + 1]]
        out.append(f'   case({k})')
        line = f'      b({lo}:{hi}) = ['
        body = []
        cur = line
        for i, v in enumerate(vals):
            piece = v + (', ' if i < len(vals) - 1 else ']')
            if len(cur) + len(piece) > 117:
                body.append(cur.rstrip() + ' &')
                cur = ' ' * len(line)
            cur += piece
        body.append(cur)
        out.extend(body)
    return '\n'.join(out)


def typed(family: str) -> dict[int, list[mp.mpf]]:
    """The literals of `<family>_beta` in selah_lmm.F90, per k (empty if not there)."""
    text = LMM.read_text()
    m = re.search(rf'function {family}_beta\(k\).*?endfunction {family}_beta', text, re.S)
    if not m:
        return {}
    out = {}
    for c in re.finditer(r'case\((\d+)\)\s*\n\s*b\(\d+:\d+\)\s*=\s*\[(.*?)\]', m.group(0), re.S):
        out[int(c.group(1))] = [mp.mpf(v) for v in re.findall(r'([-\d.eE+]+)_R_P', c.group(2).replace('&', ' '))]
    return out


def check() -> int:
    """Print every scheme's order, root condition and parasitic modulus, and compare the typed literals."""
    bad = 0
    print('scheme              levels order  max|zeta_par(-1/10)|  ln/0.1   typed literals')
    for family, ks, f, lo in (('nystrom', NYSTROM, nystrom, 1), ('milne_simpson', MILNE_SIMPSON, milne_simpson, 0)):
        lit = typed(family)
        for k in ks:
            a, b = f(k)
            p = order(a, b)
            want = k if family == 'nystrom' else (4 if k == 2 else k + 1)
            # rho(zeta) = zeta^(K-2) (zeta^2 - 1) by construction: the roots 1 and -1 on the unit circle, 0 inside
            units = 2 if a[1] == 1 and all(x == 0 for i, x in enumerate(a) if i != 1) else 0
            par = parasitic(a, b, Z_PARASITIC)
            state = 'absent'
            if k in lit:
                err = max(abs(v - mp.mpf(x.numerator) / x.denominator) for v, x in zip(lit[k], b[lo:k + 1], strict=True))
                state = f'max diff {mp.nstr(err, 3)}'
                if err > mp.mpf(10) ** -38:
                    bad += 1
                    state += ' FAIL'
            name = f"{family.replace('_', '-')}-{k}"
            ok = p == want and units == 2
            bad += not ok
            print(f'{name:20s}{len(a):5d}{p:6d}  {mp.nstr(par, 12):>16s}  {mp.nstr(mp.log(par) / -Z_PARASITIC, 8):>14s}'
                  f'   {state}{"" if ok else "  ORDER/ROOTS FAIL"}')
    print(f'{"ok" if bad == 0 else "FAIL"}: {bad} failure(s)')
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--fortran', choices=['nystrom', 'milne-simpson'])
    args = ap.parse_args()
    if args.fortran:
        print(fortran(args.fortran.replace('-', '_')))
        return 0
    return check()


if __name__ == '__main__':
    sys.exit(main())
