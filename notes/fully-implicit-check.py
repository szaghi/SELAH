#!/usr/bin/env python3
"""The transformations of SELAH's fully implicit Runge-Kutta schemes (#17, step 2.1), checked and typed.

Usage:
    python3 -I notes/fully-implicit-check.py [NAMES]           check every tableau of notes/methods/firk (or those named)
    python3 -I notes/fully-implicit-check.py --module [NAMES]  print selah_schemes_firk_transform.F90

For each fully implicit tableau A (s = 2 or 3, D1 of #17; s = 4, #19) the simplified Newton iteration of the coupled
stages,
(dt^-1 A^-1 x I - I x J) dZ = F - dt^-1 (A^-1 x I) Z, splits per cell once A^-1 is brought to block-diagonal form
(Butcher 1976; Hairer & Wanner II, IV.8): T^-1 A^-1 T = Lambda with

    s = 4:  Lambda = diag([alpha_1 beta_1; -beta_1 alpha_1], [alpha_2 beta_2; -beta_2 alpha_2])   (two pairs)
    s = 3:  Lambda = [gamma 0 0; 0 alpha beta; 0 -beta alpha]      (one real eigenvalue, one complex pair)
    s = 2:  Lambda = [alpha beta; -beta alpha]                    (one complex pair)

T's columns: the eigenvector of gamma (an odd s; its last entry 1), then Re v_k and Im v_k for the eigenvector v_k
of alpha_k + i beta_k (beta_k > 0, ordered by beta decreasing, v_k's last entry 1). With W = (T^-1 x I) Z and
G = (T^-1 x I) F the system is (gamma/dt - J) dW_1 = G_1 - gamma/dt W_1 (real) and, X = dW_a + i dW_b,
((alpha - i beta)/dt - J) X = (G_a + i G_b) - Lambda_ab W / dt (complex); dZ = (T x I) dW.

Everything is computed in 100-digit arithmetic from the tableau's exact coefficients (dirk-imex-check.py's parser):
the characteristic polynomial of A^-1, its roots by mpmath's polyroots, the eigenvectors as null vectors (the first
s - 1 rows of A^-1 - lambda I solved with the last entry 1). Checks, per tableau:

  - ||T^-1 A^-1 T - Lambda||_max < 1e-30 and ||T T^-1 - I||_max < 1e-30 (in 100 digits);
  - the typed values (T, T^-1 and A rounded to binary64, A^-1 computed from the rounded A in binary64-like 53-bit
    arithmetic): ||T^-1 A^-1 T - Lambda||_max / max|Lambda| < 1e-15;
  - every eigenvalue again by mpmath's eig (QR, not the polynomial) within 1e-30;
  - Radau IIA(3): gamma, alpha, beta equal the prototype's (notes/fully-implicit-proto.F90, those of Hairer's radau5)
    3.637834, 2.681083, 3.050430 to the printed digits; the four-stage schemes: the pairs #19's plan prints, to their
    10 digits.

Exit status 0 when every check passes.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
DATA = HERE / 'methods' / 'firk'
_spec = importlib.util.spec_from_file_location('dirk_imex_check', HERE / 'dirk-imex-check.py')
dic = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dic)
mp.mp.dps = 100
TOL_MP = mp.mpf(10) ** -30
TOL_TYPED = mp.mpf(10) ** -15
PROTOTYPE = {'radau-iia-3': ('3.637834', '2.681083', '3.050430')}  # gamma, alpha, beta as the prototype prints them
# the eigenvalues of A^-1 of the four-stage schemes, (alpha, beta) per pair, as #19's plan prints them (10 digits,
# from A built by the defining conditions with mp.eig: an independent route to the generator's Faddeev-LeVerrier)
PLAN_19 = {'gauss-4': (('4.207578794', '5.314836084'), ('5.792421206', '1.734468258')),
           'radau-iia-4': (('3.212806897', '4.773087433'), ('4.787193103', '1.567476417')),
           'lobatto-iiic-4': (('2.220980033', '4.160391446'), ('3.779019967', '1.380176524'))}


def tableau(d: dict) -> mp.matrix:
    """A in 100 digits, as notes/dirk-imex-check.py reads it (printed, or built from the nodes: #19)."""
    return dic.Scheme(d).tab[dic.IMPLICIT]['am']


def null_vector(m: mp.matrix, lam) -> list:
    """A null vector of m - lam I (complex lam allowed), its last entry 1: the first s - 1 rows solved for the other
    entries (#19 2.1: any s; the eigenvalues of these A^-1 are simple, so that minor is regular)."""
    s = m.rows
    r = mp.matrix([[m[i, j] - (lam if i == j else 0) for j in range(s - 1)] for i in range(s - 1)])
    rhs = mp.matrix([-m[i, s - 1] for i in range(s - 1)])
    x = mp.lu_solve(r, rhs)
    return [x[i] for i in range(s - 1)] + [mp.mpf(1)]


def transformation(a: mp.matrix) -> dict:
    """T, T^-1, Lambda, gamma (the real eigenvalue of A^-1, None for an even s) and the complex pairs alpha_k +- i beta_k
    (beta_k > 0, ordered by beta decreasing; #19 2.1: any number of pairs, at most one real eigenvalue)."""
    s = a.rows
    ainv = a ** -1
    # characteristic polynomial of A^-1 by Faddeev-LeVerrier: x^s + c_1 x^(s-1) + ... + c_s
    mk = mp.zeros(s, s)
    poly = [mp.mpf(1)]
    for k in range(1, s + 1):
        mk = ainv * mk + poly[-1] * mp.eye(s)
        am = ainv * mk
        poly.append(-sum(am[i, i] for i in range(s)) / k)
    roots = mp.polyroots(poly, maxsteps=400, extraprec=400)
    reals = [mp.re(x) for x in roots if abs(mp.im(x)) < mp.mpf(10) ** -50]
    cplx = sorted([x for x in roots if mp.im(x) > mp.mpf(10) ** -50], key=lambda x: -mp.im(x))
    if len(reals) != s % 2 or len(cplx) != s // 2:
        raise SystemExit(f'A^-1 of {s} stages: expected {s % 2} real eigenvalue(s) and {s // 2} complex pair(s), '
                         f'got {roots}')
    cols = []
    gamma = None
    if reals:
        gamma = reals[0]
        cols.append([mp.re(x) for x in null_vector(ainv, gamma)])
    for lam in cplx:
        v = null_vector(ainv, lam)
        cols.append([mp.re(x) for x in v])
        cols.append([mp.im(x) for x in v])
    t = chop(mp.matrix([[cols[j][i] for j in range(s)] for i in range(s)]))
    ti = chop(t ** -1)
    lm = mp.zeros(s, s)
    o = s % 2
    if gamma is not None:
        lm[0, 0] = gamma
    for k, lam in enumerate(cplx):
        i = o + 2 * k
        lm[i, i] = lm[i + 1, i + 1] = mp.re(lam)
        lm[i, i + 1] = mp.im(lam)
        lm[i + 1, i] = -mp.im(lam)
    return {'s': s, 'a': a, 'ainv': ainv, 't': t, 'ti': ti, 'lam': lm, 'gamma': gamma,
            'alpha': [mp.re(x) for x in cplx], 'beta': [mp.im(x) for x in cplx]}


def chop(m: mp.matrix) -> mp.matrix:
    """Entries below 1e-80 (the 100-digit rounding of an exact zero) set to zero."""
    return mp.matrix([[x if abs(x) > mp.mpf(10) ** -80 else mp.mpf(0) for x in m.tolist()[i]] for i in range(m.rows)])


def maxabs(m: mp.matrix):
    return max(abs(m[i, j]) for i in range(m.rows) for j in range(m.cols))


def to_double(m: mp.matrix) -> mp.matrix:
    """Each entry rounded to binary64 (the typed literal, rounded once by the compiler)."""
    return mp.matrix([[mp.mpf(float(m[i, j])) for j in range(m.cols)] for i in range(m.rows)])


def typed_residual(tr: dict):
    """||T^-1 A^-1 T - Lambda||_max / max|Lambda| with every factor rounded to binary64 and 53-bit products."""
    t, ti, a, lm = to_double(tr['t']), to_double(tr['ti']), to_double(tr['a']), to_double(tr['lam'])
    with mp.workprec(53):
        ainv = a ** -1
        r = ti * ainv * t - lm
    return maxabs(r) / maxabs(tr['lam'])


def check(d: dict) -> tuple[bool, list[str]]:
    tr = transformation(tableau(d))
    s = tr['s']
    res = maxabs(tr['ti'] * tr['ainv'] * tr['t'] - tr['lam'])
    ide = maxabs(tr['t'] * tr['ti'] - mp.eye(s))
    typ = typed_residual(tr)
    cond = maxabs(tr['t']) * maxabs(tr['ti']) * s
    ok = res < TOL_MP and ide < TOL_MP and typ < TOL_TYPED and all(b > 0 for b in tr['beta'])
    eig = (f"gamma = {mp.nstr(tr['gamma'], 16)}, " if tr['gamma'] is not None else '') + \
          ', '.join(f"alpha_{k + 1} = {mp.nstr(al, 16)}, beta_{k + 1} = {mp.nstr(be, 16)}"
                    for k, (al, be) in enumerate(zip(tr['alpha'], tr['beta'])))
    # the eigenvalues again by mpmath's eig (QR), not the characteristic polynomial: every one within 1e-30
    ev = mp.eig(tr['ainv'], left=False, right=False)
    ours = ([tr['gamma']] if tr['gamma'] is not None else []) + \
        [mp.mpc(al, sg * be) for al, be in zip(tr['alpha'], tr['beta']) for sg in (1, -1)]
    gap = max(min(abs(x - y) for y in ev) for x in ours)
    ok = ok and gap < TOL_MP
    lines = [f"{d['name']}: s = {s}, {eig}",
             f"  ||T^-1 A^-1 T - Lambda|| = {mp.nstr(res, 3)}, ||T T^-1 - I|| = {mp.nstr(ide, 3)} (100 digits); "
             f"typed {mp.nstr(typ, 3)} relative; cond_max(T) ~ {mp.nstr(cond, 3)}; the eigenvalues by QR within "
             f"{mp.nstr(gap, 3)}"]
    if d['name'] in PROTOTYPE:
        got = (tr['gamma'], tr['alpha'][0], tr['beta'][0])
        same = all(mp.nstr(g, 7, min_fixed=-5, max_fixed=5) == p or f'{float(g):.6f}' == p
                   for g, p in zip(got, PROTOTYPE[d['name']]))
        lines.append(f"  the prototype's {', '.join(PROTOTYPE[d['name']])}: "
                     f"{', '.join(f'{float(g):.6f}' for g in got)} {'equal' if same else 'DIFFERENT'}")
        ok = ok and same
    if d['name'] in PLAN_19:
        got = [(f'{float(al):.9f}', f'{float(be):.9f}') for al, be in zip(tr['alpha'], tr['beta'])]
        same = tuple(tuple(g) for g in got) == PLAN_19[d['name']]
        lines.append(f"  #19's plan: {PLAN_19[d['name']]}: {'equal' if same else 'DIFFERENT ' + str(got)}")
        ok = ok and same
    lines[0] += '' if ok else '  FAILED'
    return ok, lines


def literal(x) -> str:
    return dic.literal(mp.mpf(x)) if x != 0 else '0._R_P'


def fortran(d: dict) -> str:
    tr = transformation(tableau(d))
    s = tr['s']
    out = [f"   case('{d['name']}')", f"      ! T^-1 A^-1 T = Lambda in 100 digits ({d['source']})", f'      ok = .true.',
           f"      gam = {literal(tr['gamma']) if tr['gamma'] is not None else '0._R_P'}",
           *[f"      alp({k + 1}) = {literal(al)}" for k, al in enumerate(tr['alpha'])],
           *[f"      bet({k + 1}) = {literal(be)}" for k, be in enumerate(tr['beta'])]]
    for name, m in (('t', tr['t']), ('ti', tr['ti'])):
        for i in range(s):
            for j in range(s):
                out.append(f'      {name}({i + 1},{j + 1}) = {literal(m[i, j])}')
    return '\n'.join(out)


def module(names: list[str]) -> str:
    tables = load(names)
    for d in tables:
        ok, lines = check(d)
        if not ok:
            raise SystemExit('\n'.join(lines))
    head = """!< SELAH, L0: the transformations of the fully implicit Runge–Kutta schemes of issue #17 (generated: do not edit).
module selah_schemes_firk_transform
!< SELAH, L0: the transformations of the fully implicit Runge–Kutta schemes of issue #17 (generated: do not edit).
!<
!< Written by `python3 -I notes/fully-implicit-check.py --module > src/lib/selah_schemes_firk_transform.F90` from the
!< tableaux of `notes/methods/firk/<name>.json`, after it has checked each in 100-digit arithmetic: T^-1 A^-1 T = Lambda
!< to 1e-30, with Lambda = [gam 0 0; 0 alp bet; 0 -bet alp] for 3 stages (one real eigenvalue and a complex pair of
!< A^-1), [alp bet; -bet alp] for 2 (a pair) and the two pairs' blocks for 4 (#19), bet(k) > 0 and decreasing; the
!< typed values to 1e-15 relative. T's columns are the eigenvector of gam (3 stages) and the real and imaginary parts of
!< the eigenvector of each alp(k) + i bet(k), each with last entry 1. With them, SELAH's per-cell solve of the coupled
!< stages (selah_newton, #17's 2.2, #19's 2.2) is one real m x m system per real eigenvalue, (gam/dt - J), and one
!< complex one per pair, ((alp(k) - i bet(k))/dt - J). Every value as 40 significant digits,
!< rounded once by the compiler (D2 of #14: no eigen-decomposition at run time). The arrays are sized by
!< FIRK_MAX_STAGES (#19, 0.1): T and T^-1 FIRK_MAX_STAGES x FIRK_MAX_STAGES, the pairs' alp(k) and bet(k)
!< FIRK_MAX_STAGES/2, so that a caller declaring its arrays with it is unchanged when more stages enter.
use penf, only : I4P
use selah_kind_parameters, only : R_P
implicit none
private
public :: FIRK_MAX_STAGES
public :: firk_transformation

integer(I4P), parameter :: FIRK_MAX_STAGES = 4_I4P !< The most stages of a scheme with a typed transformation.

contains
   pure subroutine firk_transformation(scheme, t, ti, gam, alp, bet, ok)
   !< T, T^-1 (the leading s x s part, zero elsewhere), Lambda's real eigenvalue gam (0 for an even s) and its complex
   !< pairs alp(k) +- i bet(k) (the first s/2, zero elsewhere) of one of these schemes; ok false (and every value zero)
   !< if the name is not one of them.
   character(*), intent(in)  :: scheme                                 !< Scheme name.
   real(R_P),    intent(out) :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES)    !< T.
   real(R_P),    intent(out) :: ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES)   !< T^-1.
   real(R_P),    intent(out) :: gam                                    !< The real eigenvalue of A^-1 (odd s; else 0).
   real(R_P),    intent(out) :: alp(FIRK_MAX_STAGES/2)                 !< Real parts of the complex pairs.
   real(R_P),    intent(out) :: bet(FIRK_MAX_STAGES/2)                 !< Imaginary parts of the pairs, > 0.
   logical,      intent(out) :: ok                                     !< The scheme is one of these.

   t = 0._R_P
   ti = 0._R_P
   gam = 0._R_P
   alp = 0._R_P
   bet = 0._R_P
   ok = .false.
   select case(trim(adjustl(scheme)))
"""
    tail = """
   endselect
   endsubroutine firk_transformation
endmodule selah_schemes_firk_transform
"""
    return head + '\n'.join(fortran(d) for d in tables) + tail


def load(names: list[str]) -> list[dict]:
    found = [json.loads(f.read_text()) for f in sorted(DATA.glob('*.json'))]
    return [d for d in found if d.get('fully_implicit') and (not names or d['name'] in names)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('names', nargs='*')
    ap.add_argument('--module', action='store_true', help='print selah_schemes_firk_transform.F90')
    args = ap.parse_args()
    if args.module:
        sys.stdout.write(module(args.names))
        return 0
    data = load(args.names)
    if not data:
        print('no tableau found')
        return 1
    bad = 0
    for d in data:
        good, lines = check(d)
        print('\n'.join(lines))
        bad += not good
    print(f'{len(data)} transformations, {len(data) - bad} as expected, {bad} not')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
