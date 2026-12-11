#!/usr/bin/env python3
"""The Runge-Kutta-Chebyshev schemes of SELAH issue #14 (phase 3): their coefficients, checked, and typed as constants.

Why this script exists: RKC's stages follow a three-term recurrence whose coefficients come from Chebyshev polynomials
evaluated at w0 > 1. A GPU step must not run that recurrence (decision D2 of #14): the coefficients of every s are
computed here, in 50 digits, and typed into SELAH as constants (--fortran). The script also checks what the docs
state: the order (the recurrence converted to Butcher arrays, every rooted-tree condition up to the order), the
real-axis stability limit beta(s) (bisection of |P_s(z)| = 1, P_s evaluated by the stage recurrence itself, never in
the power basis, which loses every digit at large |z|) against its closed form, and the internal amplification.

The schemes (van der Houwen & Sommeijer 1980; Verwer, Hundsdorfer & Sommeijer 1990; Sommeijer, Shampine & Verwer 1997),
with T_j the Chebyshev polynomials and w0 = 1 + eps/s^2:
- RKC1, first order, eps = 0.05: w1 = T_s(w0)/T_s'(w0), b_j = 1/T_j(w0); P_s(z) = T_s(w0 + w1 z)/T_s(w0).
- RKC2, second order, eps = 2/13: w1 = T_s'(w0)/T_s''(w0), b_j = T_j''(w0)/T_j'(w0)^2 (j >= 2), b_0 = b_1 = b_2,
  a_j = 1 - b_j T_j(w0); P_s(z) = a_s + b_s T_s(w0 + w1 z).
Both: Y_0 = u^n, Y_1 = Y_0 + mut_1 dt F(Y_0), and for j = 2..s
  Y_j = (1 - mu_j - nu_j) Y_0 + mu_j Y_{j-1} + nu_j Y_{j-2} + mut_j dt F(Y_{j-1}) + gamt_j dt F(Y_0),
mu_j = 2 w0 b_j / b_{j-1}, nu_j = -b_j / b_{j-2}, mut_j = 2 w1 b_j / b_{j-1}, mut_1 = b_1 w1, gamt_j = -a_{j-1} mut_j
(RKC1: a_j = 0, gamt_j = 0); u^{n+1} = Y_s.
The closed forms of beta(s): RKC1, |T_s(x)| <= T_s(w0) on [-w0, w0]: beta = 2 w0 / w1 (2 s^2 undamped). RKC2: even s,
P = +1 where T_s(x) = T_s(w0), x = -w0: beta = 2 w0 / w1; odd s, P = -1 where T_s(x) = -(1 + a_s)/b_s, x_b =
-cosh(acosh((1 + a_s)/b_s)/s): beta = (w0 - x_b)/w1.

Usage:
    python3 -I notes/rkc-check.py                 the table and the checks (exit 1 if any fails)
    python3 -I notes/rkc-check.py --fortran       the select-case block of the coefficients (selah_schemes rkc_form)
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
mp.mp.dps = 50
S_RANGE = range(2, 17)
EPS = {1: mp.mpf('0.05'), 2: mp.mpf(2) / 13}


def _module(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cheb(n: int, x: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """T_n(x), T_n'(x), T_n''(x) by the three-term recurrences."""
    t, dt, d2 = [mp.mpf(1), x], [mp.mpf(0), mp.mpf(1)], [mp.mpf(0), mp.mpf(0)]
    for j in range(2, n + 1):
        t.append(2 * x * t[j - 1] - t[j - 2])
        dt.append(2 * t[j - 1] + 2 * x * dt[j - 1] - dt[j - 2])
        d2.append(4 * dt[j - 1] + 2 * x * d2[j - 1] - d2[j - 2])
    return t[n], dt[n], d2[n]


def coefficients(kind: int, s: int) -> dict:
    """w0, w1, b_j, a_j and the recurrence's mu, nu, mut, gamt (index j = 1..s; mu, nu from j = 2)."""
    w0 = 1 + EPS[kind] / s ** 2
    ts, dts, d2s = cheb(s, w0)
    w1 = ts / dts if kind == 1 else dts / d2s
    b, a = [mp.mpf(0)] * (s + 1), [mp.mpf(0)] * (s + 1)
    for j in range(s + 1):
        tj, dtj, d2j = cheb(j, w0)
        if kind == 1:
            b[j] = 1 / tj
        else:
            b[j] = d2j / dtj ** 2 if j >= 2 else mp.mpf(0)
    if kind == 2:
        b[0] = b[1] = b[2]
        for j in range(s + 1):
            a[j] = 1 - b[j] * cheb(j, w0)[0]
    mu, nu, mut, gamt = [mp.mpf(0)] * (s + 1), [mp.mpf(0)] * (s + 1), [mp.mpf(0)] * (s + 1), [mp.mpf(0)] * (s + 1)
    mut[1] = b[1] * w1
    for j in range(2, s + 1):
        mu[j] = 2 * w0 * b[j] / b[j - 1]
        nu[j] = -b[j] / b[j - 2]
        mut[j] = 2 * w1 * b[j] / b[j - 1]
        gamt[j] = -a[j - 1] * mut[j]
    return {'w0': w0, 'w1': w1, 'b': b, 'a': a, 'mu': mu, 'nu': nu, 'mut': mut, 'gamt': gamt}


def butcher(c: dict, s: int) -> tuple[list, list]:
    """The Butcher arrays: each Y_j as u^n + dt sum_k A[j][k] F(Y_k), from the recurrence."""
    rows = [[mp.mpf(0)] * s for _ in range(s + 1)]  # rows[j]: Y_j's coefficients of F(Y_0..Y_{s-1})
    rows[1][0] = c['mut'][1]
    for j in range(2, s + 1):
        r = [c['mu'][j] * x + c['nu'][j] * y for x, y in zip(rows[j - 1], rows[j - 2], strict=True)]
        r[j - 1] += c['mut'][j]
        r[0] += c['gamt'][j]
        rows[j] = r
    return [rows[j][:j] for j in range(s)], rows[s]


def weight(a: list, b: list, t) -> mp.mpf:
    """b . phi(t), phi_i = prod over the children u of (A phi(u))_i (methods-check.py's trees)."""
    s = len(b)
    full = [list(r) + [mp.mpf(0)] * (s - len(r)) for r in a]

    def phi(tt):
        v = [mp.mpf(1)] * s
        for u in tt:
            pu = phi(u)
            v = [v[i] * sum(full[i][j] * pu[j] for j in range(s)) for i in range(s)]
        return v
    return sum(bi * x for bi, x in zip(b, phi(t), strict=True))


def stability(c: dict, s: int, z: mp.mpf) -> mp.mpf:
    """P_s(z) by the stage recurrence on u' = lambda u (dt lambda = z)."""
    y = [mp.mpf(1), 1 + c['mut'][1] * z]
    for j in range(2, s + 1):
        y.append((1 - c['mu'][j] - c['nu'][j]) + c['mu'][j] * y[j - 1] + c['nu'][j] * y[j - 2]
                 + c['mut'][j] * z * y[j - 1] + c['gamt'][j] * z)
    return y[s]


def beta_numeric(c: dict, s: int) -> mp.mpf:
    """The real-axis limit: the first z < 0 with |P_s(z)| > 1, by a scan then bisection to 1e-30."""
    hi = mp.mpf(0)
    step = mp.mpf(s) ** 2 / 2000
    while abs(stability(c, s, -(hi + step))) <= 1 + mp.mpf(10) ** -40:
        hi += step
    lo, up = hi, hi + step
    for _ in range(200):
        mid = (lo + up) / 2
        if abs(stability(c, s, -mid)) <= 1 + mp.mpf(10) ** -40:
            lo = mid
        else:
            up = mid
    return lo


def beta_closed(kind: int, c: dict, s: int) -> mp.mpf:
    """The closed form of the limit (module docstring)."""
    if kind == 1 or s % 2 == 0:
        return 2 * c['w0'] / c['w1']
    xb = -mp.cosh(mp.acosh((1 + c['a'][s]) / c['b'][s]) / s)
    return (c['w0'] - xb) / c['w1']


def fortran_module() -> str:
    """The module selah_schemes_chebyshev: every coefficient set, typed as 40-digit constants."""
    out = ['!< SELAH, L0: the Runge-Kutta-Chebyshev coefficients of issue #14 (generated: do not edit).',
           'module selah_schemes_chebyshev',
           '!< SELAH, L0: the Runge-Kutta-Chebyshev coefficients of issue #14 (generated: do not edit).',
           '!<',
           '!< Written by `python3 -I notes/rkc-check.py --fortran > src/lib/selah_schemes_chebyshev.F90`, which computes them in',
           '!< 50 digits from the Chebyshev polynomials at w0 = 1 + eps/s^2 and checks their order and real-axis limit',
           '!< (notes/rkc.md): RKC1 (van der Houwen & Sommeijer 1980, eps = 0.05), RKC2 (Sommeijer, Shampine & Verwer 1997,',
           '!< eps = 2/13), 2 <= s <= 16. No recurrence at run time (decision D2 of #14). The stage j >= 2 is',
           '!< Y_j = (1 - mu_j - nu_j) Y_0 + mu_j Y_{j-1} + nu_j Y_{j-2} + mut_j dt F(Y_{j-1}) + gamt_j dt F(Y_0), and',
           '!< Y_1 = Y_0 + mut_1 dt F(Y_0); beta is the real-axis limit of the stability polynomial.',
           '!< (Not selah_schemes_rkc: nvfortran mangles that module and selah_schemes\'s function rkc to one symbol.)',
           'use penf, only : I4P',
           'use selah_kind_parameters, only : R_P',
           'use selah_tableaux, only : rkc_form',
           'implicit none',
           'private',
           'public :: rkc_coefficients',
           '',
           'contains',
           '   pure function rkc_coefficients(kind, s) result(f)',
           '   !< The coefficients of `RKC<kind>` (1 or 2) with s stages (0 stages if out of range).',
           '   integer(I4P), intent(in) :: kind     !< 1 (RKC1) or 2 (RKC2).',
           '   integer(I4P), intent(in) :: s        !< Stages, 2..16.',
           '   type(rkc_form)           :: f        !< Coefficients.',
           '   real(R_P)                :: mu(16), nu(16), mut(16), gamt(16) !< The stage coefficients (index j).',
           '   real(R_P)                :: beta     !< Real-axis limit.',
           '',
           '   mu = 0._R_P ; nu = 0._R_P ; mut = 0._R_P ; gamt = 0._R_P ; beta = 0._R_P',
           '   select case(100_I4P * kind + s)']
    for kind in (1, 2):
        for s in S_RANGE:
            c = coefficients(kind, s)
            out.append(f'   case({100 * kind + s}_I4P) ! rkc{kind}-{s}')
            for key in ('mu', 'nu', 'mut', 'gamt'):
                for j in range(1, s + 1):
                    v = c[key][j]
                    if v != 0:
                        out.append(f'      {key}({j}) = {mp.nstr(v, 40, min_fixed=-mp.inf, max_fixed=mp.inf)}_R_P')
            out.append(f'      beta = {mp.nstr(beta_closed(kind, c, s), 40, min_fixed=-mp.inf, max_fixed=mp.inf)}_R_P')
    out += ['   case default',
            '      return',
            '   endselect',
            '   f = rkc_form(stages=s, kind=kind, mu=mu(1:s), nu=nu(1:s), mut=mut(1:s), gamt=gamt(1:s), beta=beta)',
            '   endfunction rkc_coefficients',
            'endmodule selah_schemes_chebyshev']
    return '\n'.join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--fortran', action='store_true')
    args = ap.parse_args()
    if args.fortran:
        print(fortran_module())
        return 0
    methods = _module('methods_check', 'methods-check.py')
    analysis = _module('analysis', 'analysis.py')
    mp.mp.dps = 50
    bad = 0
    print('scheme      s   w0                  beta (bisection)       beta (closed form)  rel. diff  beta/s^2  order  '
          'internal amp.')
    for kind in (1, 2):
        for s in S_RANGE:
            c = coefficients(kind, s)
            a, b = butcher(c, s)
            bn, bc = beta_numeric(c, s), beta_closed(kind, c, s)
            rel = abs(bn - bc) / bc
            # the order: every rooted-tree condition up to the declared order, within 1e-40
            p = 0
            for q in range(1, 4):
                if all(abs(methods.gamma(t) * weight(a, b, t) - 1) < mp.mpf(10) ** -40
                       for t in methods.trees(q)):
                    p = q
                else:
                    break
            af = [[float(x) for x in r] + [0.0] * (s - len(r)) for r in a]
            bf = [float(x) for x in b]
            g = analysis.stability_coefficients(af, bf)
            amp = analysis.internal_amplification(g, lambda z, af=af, bf=bf: analysis.writes_butcher(af, bf, z))
            ok = rel <= mp.mpf(10) ** -6 and p == kind and (kind == 2 or s > 1)
            bad += not ok
            print(f'rkc{kind}-{s:<4d}{s:3d}  {mp.nstr(c["w0"], 16):18s}  {mp.nstr(bn, 16):>20s}  {mp.nstr(bc, 16):>18s}  '
                  f'{mp.nstr(rel, 2):>9s}  {mp.nstr(bn / s ** 2, 6):>8s}  {p:5d}  {amp[0]:10.3f}{"" if ok else "  FAIL"}')
    print(f'{"all checks ok" if bad == 0 else str(bad) + " failures"}')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
