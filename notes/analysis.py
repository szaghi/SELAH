#!/usr/bin/env python3
"""The analyses of a Runge-Kutta tableau that SELAH publishes for every scheme (issue #14, phase 1).

Why this module exists: the check scripts of notes/ (methods-check.py, dirk-imex-check.py, the analysis tables of
analysis-check.py) need the same properties of a tableau, computed once, in many digits, from its Butcher arrays: not
from the storage form the library happens to keep. It depends on the standard library and mpmath only (#14 D1).

Contents:

- ``ssp_radius(a, b)``: Kraaijevanger's (1991) radius of absolute monotonicity, the SSP coefficient C of the method
  (explicit or implicit), whatever form it is written in.

The callers set the precision (mp.mp.dps); 100 digits keep the rounding of every test below 1e-70 for the radii met
here, far under the 1e-40 by which a coefficient counts as negative.
"""

from __future__ import annotations

import mpmath as mp

R_UNBOUNDED = mp.mpf(10) ** 30  # absolutely monotonic up to this r: reported as unbounded (">= 1e30")
NEGATIVE = mp.mpf(10) ** -40    # exact tableaux: a coefficient below -NEGATIVE is negative


def _k_matrix(a, b):
    """K = [[A, 0], [b^T, 0]], (s+1) x (s+1), as an mp.matrix (A: an mp.matrix or a list of rows)."""
    s = len(b)
    k = mp.matrix(s + 1, s + 1)
    for i in range(s):
        for j in range(s):
            k[i, j] = a[i, j] if isinstance(a, mp.matrix) else a[i][j]
    for j in range(s):
        k[s, j] = b[j]
    return k


def absolutely_monotonic(k, r, tol=NEGATIVE) -> bool:
    """Whether the method of K = [[A, 0], [b^T, 0]] is absolutely monotonic at -r: I + rK regular,
    P = K (I + rK)^-1 >= 0 and r P e <= e, componentwise (Kraaijevanger 1991; Gottlieb, Ketcheson & Shu 2011, ch. 3).

    ``tol`` is the precision of the coefficients, relative to the largest entry of P (and to 1 for r P e): an entry the
    exact method has at 0 comes out at -1e-17 from coefficients rounded to R8P, and an absolute 1e-40 reads it as a
    violation, which lowered ssp-54's radius by 4e-6 relative and ssp-53's by 8e-9 (#14 1.1)."""
    n = k.rows
    m = mp.eye(n) + r * k
    try:
        p = k * mp.inverse(m)
    except ZeroDivisionError:
        return False
    scale = max(mp.mpf(1), max(abs(p[i, j]) for i in range(n) for j in range(n)))
    if any(p[i, j] < -tol * scale for i in range(n) for j in range(n)):
        return False
    e = mp.matrix([1] * n)
    v = r * p * e
    return all(v[i] <= 1 + tol for i in range(n))


def ssp_radius(a, b, hi=1, tol=NEGATIVE):
    """The SSP coefficient C of the tableau (A, b): the largest r at which the method is absolutely monotonic.

    The set of such r is an interval [0, C] (Kraaijevanger 1991), so C is bracketed by doubling from ``hi`` (no cap:
    the old version stopped at 20) and then bisected to 1e-35 relative. Returns mp.inf when the method is absolutely
    monotonic at R_UNBOUNDED (1e30: backward Euler), 0 when it is not at r = max(1e-30, sqrt(tol)). ``tol``: the
    coefficients' precision (absolutely_monotonic); the default suits exact tableaux.
    """
    k = _k_matrix(a, b)
    # not SSP: monotonicity fails at once. Tested at sqrt(tol), not at 0+: a violation of size O(r) or O(r^2) (rk4's
    # -r/4) stays below the coefficients' precision until r ~ tol or sqrt(tol), and rk4 read C = 1e-13 from R8P digits
    floor = max(mp.mpf(10) ** -30, mp.sqrt(tol))
    if not absolutely_monotonic(k, floor, tol):
        return mp.mpf(0)
    lo, up = mp.mpf(0), mp.mpf(hi)
    while absolutely_monotonic(k, up, tol):
        lo, up = up, 2 * up
        if lo >= R_UNBOUNDED:
            return mp.inf
    while up - lo > mp.mpf(10) ** -35 * max(mp.mpf(1), up):
        mid = (lo + up) / 2
        if absolutely_monotonic(k, mid, tol):
            lo = mid
        else:
            up = mid
    return lo if lo > mp.mpf(10) ** -30 else mp.mpf(0)


def ssprk2(s: int):
    """SSPRK(s,2) of Ketcheson (2008): s Euler steps of dt/(s-1), averaged with u^n; C = s - 1. A[i][j] = 1/(s-1) for
    j < i, b_j = 1/s (the Butcher arrays of the Shu-Osher form)."""
    f = mp.mpf
    a = [[f(1) / (s - 1) if j < i else f(0) for j in range(s)] for i in range(s)]
    return a, [f(1) / s] * s


def selftest() -> list[str]:
    """Known radii, exact: returns the failures (empty when every one holds within 1e-30)."""
    f = mp.mpf
    cases = {
        'ssp-33': ([[0, 0, 0], [1, 0, 0], [f(1) / 4, f(1) / 4, 0]], [f(1) / 6, f(1) / 6, f(2) / 3], f(1)),
        'ssp(3,2)': ([[0, 0, 0], [f(1) / 2, 0, 0], [f(1) / 2, f(1) / 2, 0]], [f(1) / 3] * 3, f(2)),
        'rk4': ([[0, 0, 0, 0], [f(1) / 2, 0, 0, 0], [0, f(1) / 2, 0, 0], [0, 0, 1, 0]],
                [f(1) / 6, f(1) / 3, f(1) / 3, f(1) / 6], f(0)),
        'backward-euler': ([[1]], [f(1)], mp.inf),
        'trapezoid': ([[0, 0], [f(1) / 2, f(1) / 2]], [f(1) / 2, f(1) / 2], f(2)),
        'gauss-1': ([[f(1) / 2]], [f(1)], f(2)),
    }
    for s in range(2, 17):
        a, b = ssprk2(s)
        cases[f'ssprk({s},2)'] = (a, b, f(s - 1))
    bad = []
    for name, (a, b, want) in cases.items():
        got = ssp_radius(a, b)
        ok = got == want if mp.isinf(want) else abs(got - want) <= mp.mpf(10) ** -30
        if not ok:
            bad.append(f'{name}: C = {mp.nstr(got, 20)}, not {want}')
    return bad
