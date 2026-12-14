#!/usr/bin/env python3
"""The Pade degrees of SELAH's dense exponentials (#12 1.2): Higham's backward-error thresholds theta_m, m = 3, 5, 7, 9.

For the diagonal [m/m] Pade approximant r_m(X) = p_m(X) / p_m(-X) of exp, Higham (2005, SIAM J. Matrix Anal. Appl.
26(4), 1179-1193, sect. 3) writes r_m(X) = exp(X + dX) with dX = h_{2m+1}(X), where

    h_{2m+1}(x) = log(exp(-x) r_m(x)) = sum_{k >= 2m+1} c_k x^k,

so the relative backward error is ||dX|| / ||X|| <= f(||X||) / ||X||, f(x) = sum_k |c_k| x^k. theta_m is the largest
theta with f(theta) / theta <= u, the unit roundoff: below it the approximant is exp of a matrix within u (relative)
of X, as good as rounding X itself. The series is computed here in 100 digits to 400 terms (its radius is the
smallest |zero| of p_m(-x), larger than 2 theta_m for each m below), theta_m by bisection.

The cost of one approximant (n x n), after the scaling X / 2^s with s the least integer making ||X / 2^s||_1 <=
theta_m: the powers X^2, X^4, ... (m = 3: X^2; 5: X^2, X^4; 7: X^2, X^4, X^6; 9: X^2, X^4, X^6, X^8), the product
U = X W, the solve with n right-hand sides, and s squarings. Products per degree: 2, 3, 4, 5 (the solve counted
apart, 4/3 of a product). SELAH's fixed degree 8 with ||X / 2^s|| <= 1 costs 5 products (X^2, X^4, X^6, X^8, U).

Prints theta_m for u = 2^-53 (R8P) and u = 2^-24 (R4P), checks the R8P ones against Higham's table 2.3 (to 3
significant digits) and the degree-8 bound SELAH uses today; exits 1 on a mismatch.
"""

import sys
from fractions import Fraction
from math import factorial as ifact

from mpmath import mp, mpf, factorial, fabs

mp.dps = 100
TERMS = 400
HIGHAM_R8P = {3: 1.495585217958292e-2, 5: 2.539398330063230e-1, 7: 9.504178996162932e-1, 9: 2.097847961257068}


def pade_p(m):
    """Coefficients of p_m(x) = sum_j (2m - j)! m! / ((2m)! j! (m - j)!) x^j."""
    return [factorial(2 * m - j) * factorial(m) / (factorial(2 * m) * factorial(j) * factorial(m - j)) for j in range(m + 1)]


def series_mul(a, b):
    """Truncated product of two power series."""
    c = [mpf(0)] * TERMS
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j in range(TERMS - i):
            c[i + j] += ai * b[j]
    return c


def series_inv(a):
    """Reciprocal of a power series with a[0] != 0."""
    b = [mpf(0)] * TERMS
    b[0] = 1 / a[0]
    for k in range(1, TERMS):
        s = mpf(0)
        for j in range(1, min(k, len(a) - 1) + 1):
            s += a[j] * b[k - j]
        b[k] = -s / a[0]
    return b


def series_log(a):
    """log of a power series with a[0] = 1: (log a)' = a' / a."""
    da = [(k + 1) * a[k + 1] for k in range(TERMS - 1)] + [mpf(0)]
    q = series_mul(da, series_inv(a))
    return [mpf(0)] + [q[k - 1] / k for k in range(1, TERMS)]


def h_coefficients(m):
    """c_k of h_{2m+1}(x) = log(exp(-x) r_m(x)), k < TERMS."""
    p = pade_p(m)
    num = p + [mpf(0)] * (TERMS - len(p))
    den = [c * (-1) ** j for j, c in enumerate(p)] + [mpf(0)] * (TERMS - len(p))
    emx = [(-1) ** k / factorial(k) for k in range(TERMS)]
    return series_log(series_mul(emx, series_mul(num, series_inv(den))))


def theta(c, u):
    """Largest theta with sum |c_k| theta^(k-1) <= u, by bisection on (0, 10)."""

    def g(x):
        return sum(fabs(ck) * x ** (k - 1) for k, ck in enumerate(c) if k > 0)

    lo, hi = mpf(0), mpf(10)
    while g(hi) <= u:
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if g(mid) <= u:
            lo = mid
        else:
            hi = mid
    return lo


def main():
    """Print the thresholds and check them."""
    ok = True
    u8, u4 = mpf(2) ** -53, mpf(2) ** -24
    print("Pade [m/m] backward-error thresholds theta_m (Higham 2005), ||X/2^s||_1 <= theta_m")
    print(f"{'m':>3} {'products':>8} {'leading c_k':>14} {'theta_m (u=2^-53)':>22} {'Higham':>22} {'theta_m (u=2^-24)':>20}")
    for m in (3, 5, 7, 9):
        c = h_coefficients(m)
        lead = next(k for k, ck in enumerate(c) if fabs(ck) > mpf(10) ** -90)
        t8, t4 = theta(c, u8), theta(c, u4)
        ref = HIGHAM_R8P[m]
        match = abs(float(t8) / ref - 1) < 5e-4
        ok &= match and lead == 2 * m + 1
        print(f"{m:>3} {(m + 1) // 2:>8} {lead:>14} {float(t8):>22.15e} {ref:>22.15e} {float(t4):>20.12e}"
              + ("" if match else "   MISMATCH"))
    # SELAH's degree 8 at ||X|| <= 1 (selah_magnus_expm.INC): the relative backward error there
    c8 = h_coefficients(8)
    b8 = sum(fabs(ck) for k, ck in enumerate(c8) if k > 0)
    print(f"degree 8 at ||X||_1 = 1 (SELAH today): backward error bound {float(b8):.3e} (u = {float(u8):.3e})")
    ok &= b8 < u8
    t8_8 = theta(c8, u8)
    print(f"degree 8 threshold theta_8 = {float(t8_8):.6e}: ||X|| <= 1 is {'inside' if t8_8 >= 1 else 'outside'} it")
    for m in (3, 5, 7, 9):
        b = [Fraction(ifact(2 * m - j) * ifact(m), ifact(2 * m) * ifact(j) * ifact(m - j)) for j in range(m + 1)]
        print(f"b (m = {m}): " + ", ".join(str(x) for x in b))
    print("ok" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
