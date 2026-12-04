#!/usr/bin/env python3
"""The coefficients of SELAH's Stormer and Cowell schemes (#11, 6.2), in exact rationals.

For y'' = f(t, y) at a constant step h, the k-step schemes

    Stormer (explicit):  y_{n+1} - 2 y_n + y_{n-1} = h^2 sum_{j=0}^{k-1} s_j f_{n-j}
    Cowell (implicit):   y_{n+1} - 2 y_n + y_{n-1} = h^2 sum_{j=0}^{k}   s_j f_{n+1-j}

are fixed by exactness on y = t^m: the second difference is exact for m <= 1, and the k (Stormer) or k + 1 (Cowell)
weights make it exact for m = 2 .. k + 1 (Stormer: order k) or m = 2 .. k + 2 (Cowell: order k + 1; Cowell's k = 2 is
Numerov's, order 4 by symmetry). Here solved exactly (fractions), with the error constant (the residual on
t^(p+2)/(p+2)! at t_{n+1} = 0, h = 1, p the order) and a check that the next degree is not exact.

Usage: python3 -I notes/stormer-check.py              the table: weights, order, error constant
       python3 -I notes/stormer-check.py --fortran    the Fortran select-case blocks (40 digits, a weight a line)
"""

import sys
from fractions import Fraction as F
from math import factorial

KMAX = 16


def solve(a, b):
    """Exact Gaussian elimination."""
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c] / m[c][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [m[i][n] / m[i][i] for i in range(n)]


def residual(w, shift, m):
    """Residual on y = t^m (t_{n+1} = 0, h = 1): lhs - h^2 sum w_j f(t_{n+shift-j})."""
    y = lambda t: F(t) ** m
    f = lambda t: F(m * (m - 1)) * F(t) ** (m - 2) if m >= 2 else F(0)
    lhs = y(0) - 2 * y(-1) + y(-2)
    return lhs - sum(wj * f(shift - 1 - j) for j, wj in enumerate(w))


def weights(kind, k):
    nw = k if kind == 'stormer' else k + 1
    shift = 0 if kind == 'stormer' else 1                 # f_{n-j} (Stormer) or f_{n+1-j} (Cowell); t_{n+1} = 0
    a = [[F(m * (m - 1)) * F(shift - 1 - j) ** (m - 2) for j in range(nw)] for m in range(2, nw + 2)]
    b = [F(0) - 2 * F(-1) ** m + F(-2) ** m for m in range(2, nw + 2)]
    w = solve(a, b)
    assert all(residual(w, shift, m) == 0 for m in range(0, nw + 2))
    p = nw                                               # exact through degree p + 1: order p
    while residual(w, shift, p + 2) == 0:
        p += 1
    c = residual(w, shift, p + 2) / factorial(p + 2)
    return w, p, c


def main():
    fortran = '--fortran' in sys.argv
    for kind in ('stormer', 'cowell'):
        for k in range(1, KMAX + 1):
            w, p, c = weights(kind, k)
            if fortran:
                print(f"   case('{kind}-{k}')")
                print(f'      allocate(w(0:{len(w) - 1})) ; w = 0._R_P ; order = {p}')
                for j, x in enumerate(w):
                    if x != 0:
                        print(f'      w({j}) = {fmt(x)}')
            else:
                print(f'{kind:8s} k={k:2d} order {p:2d} error constant {float(c): .3e} weights ' +
                      ' '.join(str(x) for x in w[:4]) + (' ..' if len(w) > 4 else ''))


def fmt(x):
    from decimal import Decimal, getcontext
    getcontext().prec = 45
    d = Decimal(x.numerator) / Decimal(x.denominator)
    s = f'{d:.40e}'
    mant, exp = s.split('e')
    return f'{mant}e{int(exp)}_R_P'


if __name__ == '__main__':
    main()
