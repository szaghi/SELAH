"""The multistep schemes of the FOODIE port (SELAH issue #10, phase 3), for notes/foodie-port-check.py.

- Adams-Bashforth 1..16: the weights solved in exact rationals from the exactness conditions, against FOODIE's and
  against the 40-digit literals of src/lib/selah_lmm.F90 (ab_beta).
- Adams-Moulton 0..15 (phase 4): the same, b_0..b_k (am_beta); the converged real-axis bounds of am-2..am-6 from the
  roots of rho(zeta) - z sigma(zeta) in mpmath, against which selah_test_lmm checks SELAH's.
- BDF 1..6 (phase 4): a_1..a_k and beta in exact rationals (bdf_weights), FOODIE's (oldest first, negated); on the
  imaginary axis at 80 digits: bdf-3 and bdf-4 leave the unit circle from the origin, bdf-5 and bdf-6 at their bounds.
- Multistep-multistage SSP Runge-Kutta (Bresten, Gottlieb, Grant, Higgs, Ketcheson & Nemeth 2017): the order
  conditions with exact past values (each past level U^{n-j} the B-series (-j)^|t|/gamma(t), so the stages and the
  update are B-series; order p when the update's coefficient is 1/gamma(t) for every rooted tree of at most p nodes),
  each residual also scaled by the sum of its terms' magnitudes; the D5 refinement (Newton along the well-determined
  directions, a truncated pseudo-inverse; accepted when no coefficient moves by more than 2e-15), FOODIE's entries below 1e-18 taken as the zeros they are; the SSP
  coefficient by Spijker's criterion on the scheme as a general linear method; the real- and imaginary-axis bounds
  from the roots of its recurrence on u' = mu u.
"""

from __future__ import annotations

import re
from fractions import Fraction
from pathlib import Path

import mpmath as mp

ZERO = mp.mpf('1e-18')  # FOODIE's optimiser residues of zeros


# ----------------------------------------------------------------------------------------------- Adams-Bashforth
def ab_rationals(k: int) -> list[Fraction]:
    """b_1..b_k of the k-step Adams-Bashforth scheme: 1 = q sum_j b_j (1 - j)^(q-1), q = 1..k."""
    m = [[Fraction(q) * (Fraction(1 - j) ** (q - 1) if q > 1 else 1) for j in range(1, k + 1)] + [Fraction(1)]
         for q in range(1, k + 1)]
    for c in range(k):
        p = next(i for i in range(c, k) if m[i][c] != 0)
        m[c], m[p] = m[p], m[c]
        for i in range(k):
            if i != c and m[i][c] != 0:
                f = m[i][c] / m[c][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[c], strict=True)]
    return [m[i][k] / m[i][i] for i in range(k)]


def selah_ab_literals(root: Path) -> dict[int, list[mp.mpf]]:
    """The literals of ab_beta in src/lib/selah_lmm.F90, per k."""
    text = (root / 'src/lib/selah_lmm.F90').read_text()
    out = {}
    for m in re.finditer(r'case\((\d+)\)\s*\n\s*b\(1:\d+\)\s*=\s*\[(.*?)\]', text, re.S):
        vals = re.findall(r'([-\d.eE+]+)_R_P', m.group(2).replace('&', ' '))
        out[int(m.group(1))] = [mp.mpf(v) for v in vals]
    return out


def report_ab(root: Path, audit, lib: Path, flags: list) -> int:
    print('## Adams-Bashforth 1..16: exact rationals, FOODIE, SELAH\n')
    bad = 0
    sel = selah_ab_literals(root)
    path = lib / 'foodie_integrator_adams_bashforth.F90'
    worst_f, worst_s = mp.mpf(0), mp.mpf(0)
    for scheme in audit.case_blocks(path):
        k = int(scheme.rsplit('_', 1)[1])
        exact = [mp.mpf(f.numerator) / f.denominator for f in ab_rationals(k)]
        foodie = audit.vector(audit.coefficients(path, scheme, flags).get('b', {}), k)[::-1]  # FOODIE: oldest first
        df = max(abs(a - b) / max(1, abs(a)) for a, b in zip(exact, foodie, strict=True))
        ds = max(abs(a - b) / max(1, abs(a)) for a, b in zip(exact, sel.get(k, []), strict=True)) \
            if len(sel.get(k, [])) == k else mp.inf
        worst_f, worst_s = max(worst_f, df), max(worst_s, ds)
        bad += 0 if ds <= mp.mpf(10) ** -38 else 1
    print(f'ab-1 .. ab-16: SELAH literals against the rationals, largest relative difference {audit.fmt(worst_s)} '
          f'(<= 1e-38: {"ok" if worst_s <= mp.mpf(10) ** -38 else "FAIL"}); FOODIE {audit.fmt(worst_f)}\n')
    return bad


# ------------------------------------------------------------------------------------- multistep-multistage RK
def trees(n: int) -> list[tuple]:
    """The rooted trees of n nodes as level sequences (Beyer & Hedetniemi)."""
    lev, out = list(range(n)), []
    while True:
        out.append(tuple(lev))
        p = next((i for i in range(n - 1, -1, -1) if lev[i] > 1), None)
        if p is None:
            return out
        q = next(i for i in range(p - 1, -1, -1) if lev[i] == lev[p] - 1)
        for i in range(p, n):
            lev[i] = lev[i - (p - q)]


def conditions(c: dict, steps: int, s: int, pmax: int, absolute: bool = False) -> list:
    """The residuals (absolute: the sums of the terms' magnitudes) of the empty tree and of every tree up to pmax.
    c: FOODIE's arrays, level index 0 the oldest (U^{n-steps+1}), steps - 1 = U^n."""
    f = abs if absolute else (lambda x: x)
    D, Ah, A = ([[f(v) for v in r] for r in c[k]] for k in ('D', 'Ahat', 'A'))
    Q, Bh, B = ([f(v) for v in c[k]] for k in ('Q', 'Bhat', 'B'))
    th = [f(mp.mpf(j + 1 - steps)) for j in range(steps)]

    def pw(x, k):
        return mp.mpf(1) if k == 0 else x ** k
    sign = 1 if absolute else -1
    res = [mp.fsum(Q) + sign] + [mp.fsum(D[k]) + sign for k in range(1, s)]
    for n in range(1, pmax + 1):
        for lev in trees(n):
            par = [None] + [next(j for j in range(i - 1, -1, -1) if lev[j] == lev[i] - 1) for i in range(1, n)]
            prod = [[mp.mpf(1)] * s for _ in range(n)]
            gp, sz = [mp.mpf(1)] * n, [1] * n
            for i in range(n - 1, 0, -1):
                m, g = sz[i], sz[i] * gp[i]
                v = [mp.fsum([D[k][j] * pw(th[j], m) / g for j in range(steps)])
                     + mp.fsum([Ah[k][j] * pw(th[j], m - 1) * m / g for j in range(steps - 1)])
                     + mp.fsum([A[k][l] * prod[i][l] for l in range(k)]) for k in range(s)]
                for l in range(s):
                    prod[par[i]][l] *= v[l]
                gp[par[i]] *= g
                sz[par[i]] += sz[i]
            m, g = sz[0], sz[0] * gp[0]
            psi = (mp.fsum([Q[j] * pw(th[j], m) / g for j in range(steps)])
                   + mp.fsum([Bh[j] * pw(th[j], m - 1) * m / g for j in range(steps - 1)])
                   + mp.fsum([B[l] * prod[0][l] for l in range(s)]))
            res.append(psi + sign / g)
    return res


def scaled(c, st, sg, p) -> mp.mpf:
    r, a = conditions(c, st, sg, p), conditions(c, st, sg, p, absolute=True)
    return max(abs(x) / y for x, y in zip(r, a, strict=True))


def ssp_coefficient(c, st, sg) -> mp.mpf:
    """Spijker's criterion on y = T x + h S f(y), y = (U^{n-st+1} .. U^{n-1}, Y_1 .. Y_sg, U^{n+1}): the largest r with
    (I + r S)^-1 T >= 0 and r (I + r S)^-1 S >= 0, by bisection."""
    npast, n = st - 1, st - 1 + sg + 1
    T, S = mp.zeros(n, st), mp.zeros(n, n)
    for i in range(npast):
        T[i, i] = 1
    for k in range(sg):
        for j in range(st):
            T[npast + k, j] = c['D'][k][j]
        for j in range(st - 1):
            S[npast + k, j] = c['Ahat'][k][j]
        for l in range(k):
            S[npast + k, npast + l] = c['A'][k][l]
    for j in range(st):
        T[n - 1, j] = c['Q'][j]
    for j in range(st - 1):
        S[n - 1, j] = c['Bhat'][j]
    for l in range(sg):
        S[n - 1, npast + l] = c['B'][l]

    def ok(r):
        mi = (mp.eye(n) + r * S) ** -1
        P, R = mi * T, r * (mi * S)
        return all(P[i, j] >= -mp.mpf(10) ** -40 for i in range(n) for j in range(st)) and \
            all(R[i, j] >= -mp.mpf(10) ** -40 for i in range(n) for j in range(n))
    lo, hi = mp.mpf(0), mp.mpf(1)
    while ok(hi):
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return lo


def axis_bound(c, st, sg, imag: bool) -> mp.mpf:
    """The largest bound with every root of zeta^st - sum_j P_j(z) zeta^j on or in the unit circle, z on the axis."""
    def maxroot(z):
        Y = []
        for k in range(sg):
            y = [mp.mpc(0)] * (st - 1) + [mp.mpc(1)] if k == 0 else \
                [c['D'][k][j] + (z * c['Ahat'][k][j] if j < st - 1 else 0) for j in range(st)]
            for l in range(k if k else 0):
                y = [y[j] + z * c['A'][k][l] * Y[l][j] for j in range(st)]
            Y.append(y)
        P = [c['Q'][j] + (z * c['Bhat'][j] if j < st - 1 else 0) for j in range(st)]
        for l in range(sg):
            P = [P[j] + z * c['B'][l] * Y[l][j] for j in range(st)]
        if st == 1:
            return abs(P[0])
        return max(abs(x) for x in mp.polyroots([mp.mpc(1)] + [-P[st - 1 - i] for i in range(st)], maxsteps=200,
                                                extraprec=200))
    def ok(t):
        return maxroot(mp.mpc(0, t) if imag else mp.mpc(-t, 0)) <= 1 + mp.mpf(10) ** -40
    x, dx = mp.mpf(0), mp.mpf('1e-3')
    while x < 20 and ok(x + dx):
        x += dx
    lo, hi = x, x + dx
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return lo


def load(audit, path: Path, name: str, flags: list) -> tuple[dict, int, int, int]:
    co = audit.coefficients(path, name, flags)
    st, sg = (int(x) for x in re.findall(r'steps_(\d+)_stages_(\d+)', name)[0])
    p = int(re.search(r'order_(\d+)', name).group(1))

    def mat(key, r, cc):
        return [[co.get(key, {}).get((i + 1, j + 1), mp.mpf(0)) for j in range(cc)] for i in range(r)]

    def vec(key, r):
        return [co.get(key, {}).get((i + 1,), mp.mpf(0)) for i in range(r)]
    c = {'A': mat('A', sg, sg), 'Ahat': mat('Ahat', sg, st), 'D': mat('D', sg, st), 'B': vec('B', sg),
         'Bhat': vec('Bhat', st), 'Q': vec('Q', st)}
    c['D'][0] = [mp.mpf(0)] * (st - 1) + [mp.mpf(1)]  # stage 1 = U^n (FOODIE leaves the row unset)
    return c, st, sg, p


def refine_truncated(x0: list, residual, label: str, rel=mp.mpf(10) ** -12) -> tuple[list, mp.mpf]:
    """Newton onto residual(x) = 0 along the well-determined directions only: the pseudo-inverse of the Jacobian with
    its singular values below rel times the largest dropped (msrk-ssp-458's conditions have 16 singular values below
    5e-15: an untruncated step follows them far away). Returns x and the largest change of a component."""
    x, h = [mp.mpf(v) for v in x0], mp.mpf(10) ** -25
    for _ in range(12):
        r = residual(x)
        jac = mp.matrix(len(r), len(x))
        for j in range(len(x)):
            xp, xm = list(x), list(x)
            xp[j] += h
            xm[j] -= h
            rp, rm = residual(xp), residual(xm)
            for i in range(len(r)):
                jac[i, j] = (rp[i] - rm[i]) / (2 * h)
        u, sv, vt = mp.svd_r(jac)
        tol = max(sv) * rel
        ut_r = [mp.fsum(u[i, k] * r[i] for i in range(len(r))) for k in range(len(sv))]
        z = [ut_r[k] / sv[k] if sv[k] > tol else mp.mpf(0) for k in range(len(sv))]
        dx = [mp.fsum(vt[k, j] * z[k] for k in range(len(sv))) for j in range(len(x))]
        x = [x[j] - dx[j] for j in range(len(x))]
        if max(abs(v) for v in dx) < mp.mpf(10) ** -45:
            break
    else:
        raise SystemExit(f'{label}: the truncated refinement did not converge')
    return x, max(abs(x[j] - mp.mpf(x0[j])) for j in range(len(x)))


def report_msrk(audit, refine, lit, lib: Path, flags: list, move_max) -> int:
    print('## Multistep-multistage SSP Runge-Kutta: order conditions with exact past values, D5, SSP, axis bounds\n')
    bad = 0
    path = lib / 'foodie_integrator_ms_runge_kutta_ssp.F90'
    names = {'ms_runge_kutta_ssp_steps_2_stages_2_order_3': 'msrk-ssp-223',
             'ms_runge_kutta_ssp_steps_3_stages_2_order_3': 'msrk-ssp-323',
             'ms_runge_kutta_ssp_steps_4_stages_5_order_8': 'msrk-ssp-458'}
    for scheme in audit.case_blocks(path):
        c, st, sg, p = load(audit, path, scheme, flags)
        zeros = sum(1 for k in ('D', 'Ahat', 'A') for r in c[k] for v in r if v != 0 and abs(v) < ZERO) + \
            sum(1 for k in ('Q', 'Bhat', 'B') for v in c[k] if v != 0 and abs(v) < ZERO)
        for k in ('D', 'Ahat', 'A'):
            c[k] = [[mp.mpf(0) if abs(v) < ZERO else v for v in r] for r in c[k]]
        for k in ('Q', 'Bhat', 'B'):
            c[k] = [mp.mpf(0) if abs(v) < ZERO else v for v in c[k]]
        keys = [(k, i, j) for k in ('D', 'Ahat', 'A') for i, r in enumerate(c[k]) for j, v in enumerate(r)
                if v != 0 and not (k == 'D' and i == 0)]
        keys += [(k, i, None) for k in ('Q', 'Bhat', 'B') for i, v in enumerate(c[k]) if v != 0]

        def setx(x, c=c, keys=keys):
            cc = {k: [list(r) if isinstance(r, list) else r for r in v] for k, v in c.items()}
            for (k, i, j), v in zip(keys, x, strict=True):
                if j is None:
                    cc[k][i] = v
                else:
                    cc[k][i][j] = v
            return cc
        x0 = [c[k][i][j] if j is not None else c[k][i] for k, i, j in keys]
        x, move = refine_truncated(x0, lambda x, setx=setx: conditions(setx(x), st, sg, p), scheme)
        if move <= move_max:
            c, note = setx(x), f'refined: largest change {audit.fmt(move)} (accepted)'
        else:
            note = f"FOODIE's digits kept: the refinement moves {audit.fmt(move)} > 2e-15 (D5)"
        r, rn = scaled(c, st, sg, p), scaled(c, st, sg, p + 1)
        ok = r <= mp.mpf(10) ** -14 and rn > mp.mpf(10) ** -8
        bad += 0 if ok else 1
        cs, br, bi = ssp_coefficient(c, st, sg), axis_bound(c, st, sg, False), axis_bound(c, st, sg, True)
        print(f'{names[scheme]:12s} <- {scheme:44s} {"ok  " if ok else "FAIL"} {note}; {zeros} residue(s) < 1e-18 '
              f'zeroed\n             scaled residual to order {p}: {audit.fmt(r)}, order {p + 1}: {audit.fmt(rn)}; '
              f'SSP coefficient {mp.nstr(cs, 20)}; axis bounds real -{mp.nstr(br, 10)}, imaginary {mp.nstr(bi, 10)}')
        if move <= move_max:
            for k in ('D', 'Ahat', 'A'):
                vals = [(i, j, v) for i, row in enumerate(c[k]) for j, v in enumerate(row) if v != 0 and
                        not (k == 'D' and i == 0)]
                if vals:
                    print('             ' + ', '.join(f'{k}({i + 1},{j + 1}) = {lit(v)}' for i, j, v in vals))
            for k in ('Q', 'Bhat', 'B'):
                vals = [(i, v) for i, v in enumerate(c[k]) if v != 0]
                if vals:
                    print('             ' + ', '.join(f'{k}({i + 1}) = {lit(v)}' for i, v in vals))
    print()
    return bad


# ------------------------------------------------------------------------------------------------- Adams-Moulton
def am_rationals(k: int) -> list[Fraction]:
    """b_0..b_k of the k-step Adams-Moulton scheme: 1 = q sum_j b_j (1 - j)^(q-1), q = 1..k+1 (b_0 the implicit)."""
    n = k + 1
    m = [[Fraction(q) * (Fraction(1 - j) ** (q - 1) if q > 1 else 1) for j in range(n)] + [Fraction(1)]
         for q in range(1, n + 1)]
    return solve_rational(m)


def solve_rational(m: list[list[Fraction]]) -> list[Fraction]:
    """Gauss-Jordan in exact rationals on the augmented matrix m."""
    n = len(m)
    for c in range(n):
        p = next(i for i in range(c, n) if m[i][c] != 0)
        m[c], m[p] = m[p], m[c]
        for i in range(n):
            if i != c and m[i][c] != 0:
                f = m[i][c] / m[c][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[c], strict=True)]
    return [m[i][n] / m[i][i] for i in range(n)]


def selah_literals(root: Path, func: str, lo: str) -> dict[int, list[mp.mpf]]:
    """The literals of the select case of `func` in src/lib/selah_lmm.F90, per case: `<lo>(i:j) = [...]`."""
    text = (root / 'src/lib/selah_lmm.F90').read_text()
    body = text[text.index(f'pure function {func}('):text.index(f'endfunction {func}')]
    out = {}
    for m in re.finditer(r'case\((\d+)\)\s*\n\s*' + lo + r'\(\d+:\d+\)\s*=\s*\[(.*?)\]', body, re.S):
        vals = re.findall(r'([-\d.eE+]+)_R_P', m.group(2).replace('&', ' '))
        out[int(m.group(1))] = [mp.mpf(v) for v in vals]
    return out


def lmm_bound(a: list, b: list, imag: bool, top=mp.mpf(10)) -> mp.mpf:
    """The first crossing of max |zeta| = 1 along the axis, rho(zeta) - z sigma(zeta) (a: a_1..a_k, b: b_0..b_k): a
    scan by 1e-2 from 1e-2, then bisection; `top` if none before it (the scan's end)."""
    k = len(a)

    def maxroot(t):
        z = mp.mpc(0, t) if imag else mp.mpc(-t, 0)
        c = [1 - z * b[0]] + [-a[j - 1] - z * b[j] for j in range(1, k + 1)]
        return max(abs(r) for r in mp.polyroots(c, maxsteps=400, extraprec=120)) if k > 1 else abs(-c[1] / c[0])

    t = mp.mpf('0.01')
    while t <= top and maxroot(t) <= 1 + mp.mpf(10) ** -20:
        t += mp.mpf('0.01')
    if t > top:
        return top
    lo, hi = t - mp.mpf('0.01'), t
    for _ in range(50):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if maxroot(mid) <= 1 + mp.mpf(10) ** -20 else (lo, mid)
    return lo


def report_am(root: Path, audit, lib: Path, flags: list) -> int:
    print('## Adams-Moulton 0..15: exact rationals, FOODIE, SELAH; the converged real-axis bounds\n')
    bad = 0
    sel = selah_literals(root, 'am_beta', 'b')
    path = lib / 'foodie_integrator_adams_moulton.F90'
    worst_f, worst_s = mp.mpf(0), mp.mpf(0)
    for scheme in audit.case_blocks(path):
        k = int(scheme.rsplit('_', 1)[1])
        exact = [mp.mpf(f.numerator) / f.denominator for f in am_rationals(k)]
        foodie = audit.vector(audit.coefficients(path, scheme, flags).get('b', {}), k + 1, base=0)[::-1]
        df = max(abs(x - y) / max(1, abs(x)) for x, y in zip(exact, foodie, strict=True))
        ds = max(abs(x - y) / max(1, abs(x)) for x, y in zip(exact, sel.get(k, []), strict=True)) \
            if len(sel.get(k, [])) == k + 1 else mp.inf
        worst_f, worst_s = max(worst_f, df), max(worst_s, ds)
        bad += 0 if ds <= mp.mpf(10) ** -38 else 1
    print(f'am-0 .. am-15: SELAH literals against the rationals, largest relative difference {audit.fmt(worst_s)} '
          f'(<= 1e-38: {"ok" if worst_s <= mp.mpf(10) ** -38 else "FAIL"}); FOODIE {audit.fmt(worst_f)}')
    for k in range(2, 7):
        b = [mp.mpf(f.numerator) / f.denominator for f in am_rationals(k)]
        a = [mp.mpf(1)] + [mp.mpf(0)] * (k - 1)
        print(f'am-{k}: real-axis bound {mp.nstr(lmm_bound(a, b, False), 10)}')
    print()
    return bad


# ------------------------------------------------------------------------------------------------------------ BDF
def bdf_rationals(k: int) -> list[Fraction]:
    """a_1..a_k, beta of the k-step BDF: 1 = sum_j a_j (1 - j)^q + beta q, q = 0..k."""
    m = [[Fraction(1 - j) ** q if q > 0 or (1 - j) != 0 else Fraction(1) for j in range(1, k + 1)] + [Fraction(q)] +
         [Fraction(1)] for q in range(k + 1)]
    return solve_rational(m)


def selah_bdf_literals(root: Path) -> dict[int, list[mp.mpf]]:
    """The literals of bdf_weights in src/lib/selah_lmm.F90, per k: a_1..a_k, then beta."""
    text = (root / 'src/lib/selah_lmm.F90').read_text()
    body = text[text.index('pure subroutine bdf_weights('):text.index('endsubroutine bdf_weights')]
    out = {}
    for m in re.finditer(r'case\((\d+)\)\s*\n\s*a\(\d+:\d+\)\s*=\s*\[(.*?)\]\s*\n\s*beta\s*=\s*([-\d.eE+]+)_R_P', body,
                         re.S):
        vals = re.findall(r'([-\d.eE+]+)_R_P', m.group(2).replace('&', ' '))
        out[int(m.group(1))] = [mp.mpf(v) for v in vals] + [mp.mpf(m.group(3))]
    return out


def report_bdf(root: Path, audit, lib: Path, flags: list) -> int:
    print('## BDF 1..6: exact rationals, FOODIE, SELAH; the imaginary axis (80 digits)\n')
    bad = 0
    sel = selah_bdf_literals(root)
    path = lib / 'foodie_integrator_backward_differentiation_formula.F90'
    worst_f, worst_s = mp.mpf(0), mp.mpf(0)
    for scheme in audit.case_blocks(path):
        k = int(scheme.rsplit('_', 1)[1])
        exact = [mp.mpf(f.numerator) / f.denominator for f in bdf_rationals(k)]
        co = audit.coefficients(path, scheme, flags)
        foodie = [-x for x in audit.vector(co.get('a', {}), k)[::-1]] + [co.get('b', {}).get((), mp.nan)]
        df = max(abs(x - y) / max(1, abs(x)) for x, y in zip(exact, foodie, strict=True))
        ds = max(abs(x - y) / max(1, abs(x)) for x, y in zip(exact, sel.get(k, []), strict=True)) \
            if len(sel.get(k, [])) == k + 1 else mp.inf
        worst_f, worst_s = max(worst_f, df), max(worst_s, ds)
        bad += 0 if ds <= mp.mpf(10) ** -38 else 1
    print(f'bdf-1 .. bdf-6: SELAH literals against the rationals, largest relative difference {audit.fmt(worst_s)} '
          f'(<= 1e-38: {"ok" if worst_s <= mp.mpf(10) ** -38 else "FAIL"}); FOODIE {audit.fmt(worst_f)}')
    with mp.workdps(80):
        for k in range(3, 7):
            r = [mp.mpf(f.numerator) / f.denominator for f in bdf_rationals(k)]
            a, beta = r[:k], r[k]

            def maxroot(y, a=a, beta=beta, k=k):
                z = mp.mpc(0, y)
                c = [1 - z * beta] + [-a[j] for j in range(k)]
                return max(abs(t) for t in mp.polyroots(c, maxsteps=800, extraprec=300))

            if k <= 4:
                print(f'bdf-{k}: max |zeta| - 1 at z = 0.01i: {mp.nstr(maxroot(mp.mpf("0.01")) - 1, 5)} '
                      '(unstable on the imaginary axis from the origin: bound 0)')
            else:
                lo, hi = mp.mpf('0.5'), mp.mpf(1)
                for _ in range(40):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if maxroot(mid) <= 1 else (lo, mid)
                print(f'bdf-{k}: imaginary-axis bound {mp.nstr(lo, 10)}')
    print()
    return bad
