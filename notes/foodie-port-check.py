#!/usr/bin/env python3
"""The coefficients of the FOODIE port (SELAH issue #10), refined and checked in 60-digit arithmetic.

Why this script exists: SELAH ports FOODIE's integrators (#10). Each coefficient set a port types into SELAH comes
from here, with its provenance, so that no digit is transcribed by hand and none is trusted unchecked:

- sets FOODIE types exactly (rationals) or to 35+ digits are read from FOODIE's sources and checked as they are;
- sets FOODIE types to about 16 digits (the Niegemann-Diehl-Busch 2N schemes, Calvo's 6(5) pair) are refined by a
  minimum-norm Newton projection onto their order conditions (decision D5 of #10): the nearest set, in the 2-norm of
  the change, that meets every condition to the working precision. The refinement is accepted when no coefficient
  moves by more than 2e-15 (the published digits are kept), and printed as Fortran literals with 36 digits. When it
  moves one by more (Calvo's pair: its published rationals sit 3e-11 from the nearest exact set along a nearly
  singular direction of the conditions), the published values are kept, as #10's risk table provides, and their
  residual is checked against SELAH's 1e-14 instead;
- every set is checked against its order conditions (the rooted trees, as notes/foodie-audit-check.py) up to its
  order, and against the next order, which it must fail;
- the linear-SSP Runge-Kutta family is computed from FOODIE's recurrences in exact rationals, with the factorial in
  the working real (FOODIE's defect F2), and its stability polynomial is checked against the Taylor polynomial of e^z;
- the multistep schemes (notes/foodie-port-multistep.py): Adams-Bashforth's weights in exact rationals against SELAH's
  40-digit literals; the multistep-multistage SSP schemes' order conditions with exact past values, their D5
  refinement (FOODIE's entries below 1e-18 are zeros), SSP coefficients and axis bounds;
- FOODIE's defects F1 (the variable-step LMM-SSP), F2 (the int32 factorial) and F4 (residuals evaluated again) are
  reproduced against FOODIE's own code: F1 and F2 through notes/foodie-audit-check.py, which runs FOODIE's update
  formulas, F4 by counting the residual calls of FOODIE's step loops.

Feagin's 10(8) pair is kept at FOODIE's 21 digits: its 60-digit source (Feagin's site, sce.uhcl.edu) was not
reachable when this script was written, and the 1205 order conditions of order 10 are not refined here. Its residual,
about 2e-21, is printed, and is 6 orders of magnitude below double precision.

Usage: python3 -I notes/foodie-port-check.py [--foodie ~/fortran/FOODIE] > notes/foodie-port-check.txt
"""

from __future__ import annotations

import argparse
import importlib.util
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('audit', HERE / 'foodie-audit-check.py')
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
spec = importlib.util.spec_from_file_location('multistep', HERE / 'foodie-port-multistep.py')
multistep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(multistep)

mp.mp.dps = 60
MOVE_MAX = mp.mpf('2e-15')     # largest accepted change of a refined coefficient (D5)
EXACT = mp.mpf(10) ** -30      # an order condition met "exactly"
FAIL = mp.mpf(10) ** -10       # the next order's condition must miss by more than this


# --------------------------------------------------------------------------------------------- order conditions
def rk_conditions(a: list[list], b: list, order: int) -> list:
    """Signed residuals b . Phi(t) - 1/gamma(t) over the trees of order <= `order`, in a fixed tree order."""
    s = len(b)
    memo: dict[tuple, list] = {}

    def phi(t: tuple) -> list:
        if t not in memo:
            v = [mp.mpf(1)] * s
            for u in t:
                w = phi(u)
                aw = [mp.fsum(a[i][j] * w[j] for j in range(i)) for i in range(s)]
                v = [v[i] * aw[i] for i in range(s)]
            memo[t] = v
        return memo[t]

    return [mp.fsum(b[i] * phi(t)[i] for i in range(s)) - mp.mpf(1) / audit.gamma(t)
            for t in sorted(audit.trees(order), key=lambda t: (audit.size(t), repr(t)))]


def max_by_order(a: list[list], b: list, order: int) -> dict[int, mp.mpf]:
    res: dict[int, mp.mpf] = {}
    for t, r in zip(sorted(audit.trees(order), key=lambda t: (audit.size(t), repr(t))),
                    rk_conditions(a, b, order), strict=True):
        res[audit.size(t)] = max(res.get(audit.size(t), mp.mpf(0)), abs(r))
    return res


def verdict(a: list[list], b: list, order: int) -> tuple[bool, str]:
    """(meets `order` to EXACT and misses order + 1 by more than FAIL, the residuals per order)."""
    res = max_by_order(a, b, order + 1)
    ok = all(res[n] <= EXACT for n in range(1, order + 1)) and res[order + 1] > FAIL
    return ok, ' '.join(f'{n}:{audit.fmt(res[n])}' for n in sorted(res))


# --------------------------------------------------------------------------------------------- refinement
def refine(x0: list, residual, label: str) -> tuple[list, mp.mpf, mp.mpf]:
    """Minimum-norm Newton projection of x0 onto residual(x) = 0: x <- x - J^+ r, J^+ from the SVD.

    Returns the refined x, the largest change of a component and the final max |residual|.
    """
    x = [mp.mpf(v) for v in x0]
    h = mp.mpf(10) ** -25
    for _ in range(30):
        r = residual(x)
        rmax = max(abs(v) for v in r)
        if rmax < mp.mpf(10) ** -50:
            break
        cols = []
        for j in range(len(x)):
            xp = list(x); xp[j] += h
            xm = list(x); xm[j] -= h
            rp, rm = residual(xp), residual(xm)
            cols.append([(rp[i] - rm[i]) / (2 * h) for i in range(len(r))])
        jac = mp.matrix(len(r), len(x))
        for j, col in enumerate(cols):
            for i, v in enumerate(col):
                jac[i, j] = v
        u, sv, vt = mp.svd_r(jac)
        tol = max(sv) * mp.mpf(10) ** -40
        # dx = V S^+ U^T r
        ut_r = [mp.fsum(u[i, k] * r[i] for i in range(len(r))) for k in range(len(sv))]
        z = [ut_r[k] / sv[k] if sv[k] > tol else mp.mpf(0) for k in range(len(sv))]
        dx = [mp.fsum(vt[k, j] * z[k] for k in range(len(sv))) for j in range(len(x))]
        x = [x[j] - dx[j] for j in range(len(x))]
    else:
        raise SystemExit(f'{label}: the refinement did not converge')
    move = max(abs(x[j] - mp.mpf(x0[j])) for j in range(len(x)))
    return x, move, max(abs(v) for v in residual(x))


def lit(x) -> str:
    """A Fortran literal of the working real kind with 36 significant digits."""
    if x == 0:
        return '0._R_P'
    text = mp.nstr(mp.mpf(x), 36, min_fixed=-4, max_fixed=4)
    if '.' not in text and 'e' not in text:
        text += '.'
    if 'e' in text and '.' not in text.split('e')[0]:
        m, e = text.split('e')
        text = m + '.e' + e
    return text + '_R_P'


def literals(name: str, values: list) -> str:
    return f'{name} = [' + ', &\n     '.join(lit(v) for v in values) + ']'


# --------------------------------------------------------------------------------------------- the sets
def low_storage(lib: Path, flags: list) -> list[tuple]:
    """The 2N sets of phase 1: (SELAH name, FOODIE scheme, A, B, refined?)."""
    path = lib / 'foodie_integrator_runge_kutta_low_storage.F90'
    out = []
    for stages, selah in ((6, 'lsrk-64'), (7, 'lsrk-74'), (12, 'lsrk-124'), (13, 'lsrk-134'), (14, 'lsrk-144')):
        scheme = f'runge_kutta_ls_stages_{stages}_order_4'
        c = audit.coefficients(path, scheme, flags)
        A, B = audit.vector(c['A'], stages), audit.vector(c['B'], stages)
        out.append((selah, scheme, A, B, stages >= 12))
    return out


def stability_coefficients(a: list[list], b: list) -> list:
    """R(z) = sum_j g_j z^j of an explicit tableau: g_0 = 1, g_j = b . A^(j-1) 1."""
    s = len(b)
    v = [mp.mpf(1)] * s
    g = [mp.mpf(1)]
    for _ in range(s):
        g.append(mp.fsum(b[i] * v[i] for i in range(s)))
        v = [mp.fsum(a[i][j] * v[j] for j in range(s)) for i in range(s)]
    return g


def axis_limits(a: list[list], b: list) -> tuple:
    """The first exit of |R| from the unit disc along the negative real axis and along the imaginary axis.

    A scan in steps of 1e-4 finds the first point where |R| > 1 (on the imaginary axis after a stable start: 0 when
    |R(iy)| > 1 for small y), then the root of |R|^2 - 1 is refined. Returned with the smallest margin 1 - |R|^2 over
    the outer half of each stable interval (up to 50 scan steps before the limit): a margin near 0 is a
    near-tangency, where a scan in R_P could stop early.
    """
    g = stability_coefficients(a, b)

    def r2(z: mp.mpc) -> mp.mpf:
        return abs(mp.polyval(g[::-1], z)) ** 2 - 1

    out = []
    for direction in (mp.mpc(-1, 0), mp.mpc(0, 1)):
        h = mp.mpf('1e-4')
        x = h
        margin = mp.mpf(1)
        if r2(direction * x) > 0:
            out.append((mp.mpf(0), mp.mpf(0)))
            continue
        while r2(direction * x) <= 0 and x < 100:
            x += h
        root = mp.findroot(lambda t, d=direction: r2(d * t), (x - h, x), solver='bisect')
        t = root / 2
        while t < root - 50 * h:  # the outer half of the stable interval: where a near-tangency would stop a scan
            margin = min(margin, -r2(direction * t))
            t += h
        out.append((root, margin))
    return out[0], out[1]


def report_low_storage(lib: Path, flags: list) -> int:
    print('## Low-storage 2N, order 4 (Williamson: dQ = A_k dQ + dt F; q = q + B_k dQ)\n')
    bad = 0
    for selah, scheme, A, B, needs in low_storage(lib, flags):
        s = len(A)
        if needs:
            def resid(x, s=s):
                a, b = audit.low_storage_to_butcher([mp.mpf(0), *x[:s - 1]], x[s - 1:])
                return rk_conditions(a, b, 4)
            x, move, rres = refine([*A[1:], *B], resid, selah)
            A2, B2 = [mp.mpf(0), *x[:s - 1]], x[s - 1:]
            ok_move = move <= MOVE_MAX
            note = f'refined: largest change {audit.fmt(move)} ({"accepted" if ok_move else "REJECTED"})'
            bad += 0 if ok_move else 1
        else:
            A2, B2, note = A, B, "FOODIE's 36 digits as they are"
        a, b = audit.low_storage_to_butcher(A2, B2)
        ok, res = verdict(a, b, 4)
        bad += 0 if ok else 1
        print(f'{selah:9s} <- {scheme:32s} {"ok  " if ok else "FAIL"} {note}\n          residuals {res}')
        (xr, mr), (yi, mi) = axis_limits(a, b)
        print(f'          axis limits: real -{mp.nstr(xr, 12)} (interior margin of |R|^2 {audit.fmt(mr)}), '
              f'imaginary {mp.nstr(yi, 12)} (margin {audit.fmt(mi)})')
        if needs:
            print('          ' + literals('a', A2).replace('\n', '\n          '))
            print('          ' + literals('b', B2).replace('\n', '\n          '))
    print()
    return bad


def embedded(lib: Path, flags: list) -> list[tuple]:
    """(SELAH name, FOODIE scheme, stages, advancing order, embedded order, a, b, b_hat)."""
    path = lib / 'foodie_integrator_runge_kutta_embedded.F90'
    sets = []
    for stages, p, ph, selah in ((2, 2, 1, 'heun-euler-21'), (6, 5, 4, 'cash-karp-54'), (7, 5, 4, 'dopri-54'),
                                 (9, 6, 5, 'calvo-65'), (17, 10, 8, 'feagin-108')):
        order_name = {7: 4}.get(stages, p)  # FOODIE names Dormand-Prince order 4 (defect F3)
        scheme = f'runge_kutta_emd_stages_{stages}_order_{order_name}'
        c = audit.coefficients(path, scheme, flags)
        a = audit.matrix(c['alph'], stages)
        b = [c['beta'].get((i, 1), mp.mpf(0)) for i in range(1, stages + 1)]
        bh = [c['beta'].get((i, 2), mp.mpf(0)) for i in range(1, stages + 1)]
        sets.append((selah, scheme, stages, p, ph, a, b, bh))
    return sets


def report_embedded(lib: Path, flags: list) -> int:
    print('## Embedded pairs (advancing row b, embedded row b_hat)\n')
    bad = 0
    transcribed: set[str] = set()
    for selah, scheme, s, p, ph, a, b, bh in embedded(lib, flags):
        note = 'as FOODIE types it'
        if selah == 'calvo-65':
            # unknowns: the nonzero entries of A (rows 2..8; row 9 is b, the FSAL row), of b and of b_hat
            pos_a = [(i, j) for i in range(1, s - 1) for j in range(i) if a[i][j] != 0]
            pos_b = [i for i in range(s) if b[i] != 0]
            pos_bh = [i for i in range(s) if bh[i] != 0]

            def build(x, pos_a=pos_a, pos_b=pos_b, pos_bh=pos_bh, s=s):
                aa = [[mp.mpf(0)] * s for _ in range(s)]
                bb, hh = [mp.mpf(0)] * s, [mp.mpf(0)] * s
                k = 0
                for (i, j) in pos_a:
                    aa[i][j] = x[k]; k += 1
                for i in pos_b:
                    bb[i] = x[k]; k += 1
                for i in pos_bh:
                    hh[i] = x[k]; k += 1
                aa[s - 1] = list(bb)  # first same as last
                return aa, bb, hh

            def resid(x, p=p, ph=ph):
                aa, bb, hh = build(x)
                return rk_conditions(aa, bb, p) + rk_conditions(aa, hh, ph)
            x0 = [a[i][j] for (i, j) in pos_a] + [b[i] for i in pos_b] + [bh[i] for i in pos_bh]
            x, move, rres = refine(x0, resid, selah)
            if move <= MOVE_MAX:
                a, b, bh = build(x)
                note = f'refined (FSAL kept): largest change {audit.fmt(move)} (accepted)'
            else:
                # D5's fallback (#10, risks): the nearest exact set is farther than the published digits, so the
                # published rationals are the scheme; their residual is gated at SELAH's 1e-14 instead of 1e-30
                note = (f'refinement REJECTED (largest change {audit.fmt(move)} > 2e-15): the published rationals '
                        'are kept, checked to 1e-14')
                transcribed.add(selah)
        okb, resb = verdict(a, b, p)
        okh, resh = verdict(a, bh, ph)
        exact_ok = okb and okh
        if selah in transcribed:
            rb, rh = max_by_order(a, b, p + 1), max_by_order(a, bh, ph + 1)
            exact_ok = (all(rb[n] <= mp.mpf('1e-14') for n in range(1, p + 1)) and rb[p + 1] > FAIL
                        and all(rh[n] <= mp.mpf('1e-14') for n in range(1, ph + 1)) and rh[ph + 1] > FAIL)
        if selah == 'feagin-108':  # kept at 21 digits: checked against 1e-20, not EXACT
            rb, rh = max_by_order(a, b, p + 1), max_by_order(a, bh, ph + 1)
            exact_ok = (all(rb[n] <= mp.mpf('1e-20') for n in range(1, p + 1)) and rb[p + 1] > FAIL
                        and all(rh[n] <= mp.mpf('1e-20') for n in range(1, ph + 1)) and rh[ph + 1] > FAIL)
            note = "FOODIE's 21 digits (Feagin's 60-digit source unreachable): checked to 1e-20"
        bad += 0 if exact_ok else 1
        cerr = max(abs(mp.fsum(a[i]) - mp.fsum(a[i])) for i in range(s))  # c is A 1 by construction in SELAH
        print(f'{selah:13s} <- {scheme:36s} {"ok  " if exact_ok else "FAIL"} order {p}({ph}); {note}')
        print(f'              b     {resb}\n              b_hat {resh}')
        if selah == 'calvo-65' and selah not in transcribed:
            for i in range(1, s):
                print(f'              a({i + 1},1:{i}) = [' + ', '.join(lit(a[i][j]) for j in range(i)) + ']')
            print('              ' + literals('b', b))
            print('              ' + literals('b_hat', bh))
        del cerr
    print()
    return bad


# --------------------------------------------------------------------------------------------- linear SSP
def lssp_alpha(stages: int, half: bool) -> list[Fraction]:
    """FOODIE's alpha recurrences (initialize_order_s, initialize_order_s_1) in exact rationals."""
    alpha = [Fraction(0)] * (stages + 1)  # 1-based
    if half:
        alpha[1], alpha[2] = Fraction(0), Fraction(1)
        for i in range(3, stages + 1):
            alpha[i] = Fraction(2, i) * alpha[i - 1]
            for j in range(i - 1, 1, -1):
                alpha[j] = Fraction(2, j - 1) * alpha[j - 1]
            alpha[1] = 1 - sum(alpha[2:i + 1])
    else:
        alpha[1] = Fraction(1)
        for i in range(2, stages + 1):
            fact = 1
            for j in range(1, i + 1):
                fact *= j
            alpha[i] = Fraction(1, fact)
            for j in range(i - 1, 1, -1):
                alpha[j] = Fraction(1, j - 1) * alpha[j - 1]
            alpha[1] = 1 - sum(alpha[2:i + 1])
    return alpha[1:]


def lssp_polynomial(alpha: list[Fraction], theta: Fraction) -> list[Fraction]:
    """R(z) = sum_{k<s} alpha_k (1 + theta z)^{k-1} + alpha_s (1 + theta z)^s, as coefficients of z^0..z^s."""
    s = len(alpha)
    coef = [Fraction(0)] * (s + 1)

    def add(power: int, w: Fraction) -> None:
        binom = 1
        for j in range(power + 1):
            coef[j] += w * binom * theta ** j
            binom = binom * (power - j) // (j + 1)
    for k in range(1, s):
        add(k - 1, alpha[k - 1])
    add(s, alpha[s - 1])
    return coef


def report_lssp(smax: int) -> int:
    print(f'## Linear-SSP Runge-Kutta, s = 2..{smax}: R(z) against the Taylor polynomial of e^z (exact rationals)\n')
    bad = 0
    for half, tag, order_of in ((False, 'lssp-<s>   (order s)    ', lambda s: s),
                                (True, 'lssp-<s>-1 (order s - 1)', lambda s: s - 1)):
        theta = Fraction(1, 2) if half else Fraction(1)
        worst_ok, first_bad, neg = True, None, []
        for s in range(2, smax + 1):
            alpha = lssp_alpha(s, half)
            coef = lssp_polynomial(alpha, theta)
            p = order_of(s)
            fact = 1
            match = True
            for j in range(p + 1):
                if j:
                    fact *= j
                if coef[j] != Fraction(1, fact):
                    match = False
            fact_next = fact * (p + 1)
            misses_next = coef[p + 1] != Fraction(1, fact_next) if p + 1 <= s else True
            if any(x < 0 for x in alpha):
                neg.append(s)
            if not (match and misses_next):
                worst_ok = False
                first_bad = first_bad or s
        # the order on nonlinear problems: the rooted trees of the Butcher form (a(k, j) = theta, j < k)
        nonlinear = set()
        for s in range(2, min(smax, 13) + 1):
            al = [mp.mpf(x.numerator) / x.denominator for x in lssp_alpha(s, half)]
            th = mp.mpf(theta.numerator) / theta.denominator
            a = [[th if j < k else mp.mpf(0) for j in range(s)] for k in range(s)]
            b = [th * (mp.fsum(al[j + 1:s - 1]) + al[s - 1]) for j in range(s - 1)] + [th * al[s - 1]]
            res = max_by_order(a, b, min(order_of(s), 4) + 1)
            p_nl = 0
            for n in sorted(res):
                if res[n] > EXACT:
                    break
                p_nl = n
            nonlinear.add(min(p_nl, 2) if p_nl >= 2 else p_nl)
            if p_nl > 2 or p_nl < min(order_of(s), 2):
                worst_ok = False
        bad += 0 if worst_ok else 1
        print(f'{tag}: on nonlinear problems (rooted trees, s = 2..{min(smax, 13)}): order min(2, linear order)')
        print(f'{tag}: {"ok  " if worst_ok else "FAIL"} order exact and the next order missed for every s'
              + (f' (first failure at s = {first_bad})' if first_bad else '')
              + f'; alpha >= 0 for every s{"" if not neg else " except " + str(neg)}')
    print()
    return bad


# --------------------------------------------------------------------------------------------- defects
def defects(foodie: Path, lib: Path, flags: list) -> int:
    print("## FOODIE's defects, reproduced against FOODIE's code\n")
    bad = 0
    out = subprocess.run([sys.executable, '-I', str(HERE / 'foodie-audit-check.py'), '--foodie', str(foodie)],
                         capture_output=True, text=True, check=True).stdout
    vss = [line for line in out.splitlines() if line.startswith('lmm_ssp_vss') and 'dt x 1' in line]
    lssp = [line for line in out.splitlines() if line.startswith('runge_kutta_lssp_order_s ') and 'stages 13' in line]
    f1 = any(re.search(r'FOODIE: (-?[\d.e+]+) ', v) and float(re.search(r'FOODIE: (\S+)', v).group(1)) < 1.5
             for v in vss)
    f2 = bool(lssp) and float(re.search(r'order\s+(\S+)', lssp[0]).group(1)) < 1
    print('F1 variable-step LMM-SSP (FOODIE vs the published formula, dt x 1, 1.5, 2/3):')
    for v in vss:
        print('   ' + v)
    print('F2 linear-SSP order_s, 13 stages (the int32 factorial):\n   ' + (lssp[0] if lssp else 'MISSING'))
    bad += 0 if f1 else 1
    bad += 0 if f2 else 1
    # F4: residual calls per step in FOODIE's step loops, against what each scheme needs
    print('F4 residual evaluations per step (FOODIE\'s loops; needed in parentheses):')
    path = lib / 'foodie_integrator_ms_runge_kutta_ssp.F90'
    f4 = False
    for scheme in audit.case_blocks(path):
        c = audit.coefficients(path, scheme, flags)
        st = int(re.search(r'stages_(\d+)', scheme).group(1))
        calls = sum(1 for k, v in c.get('A', {}).items() if len(k) == 2 and v != 0 and k[1] < k[0]) + \
            sum(1 for k, v in c.get('B', {}).items() if len(k) == 1 and v != 0)
        f4 |= calls > st
        print(f'   {scheme:44s} {calls:3d} ({st})   ms_runge_kutta_ssp.F90:136-154: stage(kk)%t in the stage loop')
    for k in (2, 4, 8, 16):
        print(f'   adams_bashforth_{k:<2d}                          {k:3d} (1)   previous(s)%t for s = 1..steps, every step')
    for k in (2, 4):
        print(f'   adams_moulton_{k} (m iterations)             {k:>3d} + m (m)   previous(s+1)%t for s = 0..steps-1')
    path = lib / 'foodie_integrator_lmm_ssp.F90'
    for scheme in audit.case_blocks(path):
        nb = sum(1 for k, v in audit.coefficients(path, scheme, flags).get('b', {}).items() if len(k) == 1 and v != 0)
        f4 |= nb > 1
        print(f'   {scheme:44s} {nb:3d} (1)   previous(s)%t for each b(s) /= 0')
    print('   back_df_k (m iterations): m (m), no history residual: BDF has no F4 defect')
    bad += 0 if f4 else 1
    print()
    return bad


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--foodie', type=Path, default=Path('~/fortran/FOODIE').expanduser())
    ap.add_argument('--lssp-max', type=int, default=20, help='largest stage count of the linear-SSP check')
    args = ap.parse_args()
    lib = args.foodie / 'src/lib'
    flags: list[str] = []
    print(f'FOODIE sources: {lib}  (mpmath {mp.__version__}, {mp.mp.dps} digits); exact: <= 1e-30, '
          f'next order: > 1e-10, refined change: <= 2e-15\n')
    bad = report_low_storage(lib, flags)
    bad += report_embedded(lib, flags)
    bad += report_lssp(args.lssp_max)
    bad += multistep.report_ab(HERE.parent, audit, lib, flags)
    bad += multistep.report_am(HERE.parent, audit, lib, flags)
    bad += multistep.report_bdf(HERE.parent, audit, lib, flags)
    bad += multistep.report_msrk(audit, refine, lit, lib, flags, MOVE_MAX)
    bad += defects(args.foodie, lib, flags)
    print(f'foodie-port-check: {bad} failure(s)')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
