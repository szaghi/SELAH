#!/usr/bin/env python3
"""Check the integrators SELAH takes over from ADAM (issue #3), in multiple-precision arithmetic.

Why this script exists: notes/integrators-adam-move.md states, for each scheme ADAM deleted, what SELAH implements and
why it is right. The numbers in that note come from here, computed independently of SELAH's Fortran tests:

- Blanes-Moan S6 and S10: the coefficients parsed from src/lib/selah_splittings.F90 (no transcription by hand), and the
  same digits in ADAM's blanes_moan_object at ba801226 (read with git, if the ADAM repository is found); the composition
  applied to e^{hA}, e^{hB} of two non-commuting matrices in 80-digit arithmetic, against e^{h(A+B)}: the local error
  E(h) = C h^(p+1) of an exact order-p method, plus delta h^(q+1) where the printed digits miss a lower-order condition
  q < p. E(h)/h^(q+1) at h -> 0 gives delta, the residual the printed digits leave in the order conditions;
- ADAM's Blanes-Moan loop (the first half of the palindrome, b first, b_nc = 0): its sums and its local error;
- the leapfrog with the Robert-Asselin-Williams filter as SELAH runs it in place (h = filtered U^{n-1}, q = U^n):
  new = h + 2 dt R(q), d = nu/2 (h - 2q + new), h <- q + alpha d, q <- new + (alpha - 1) d. Its transfer matrix on
  y' = mu y against Williams (2009) eq. (11); the amplitude and phase orders; the imaginary- and real-axis bounds; the
  computational mode's factor; ADAM's filter on a constant and a linear sequence; the ssp-22 start-up's error.

Usage: python3 notes/integrators-adam-move-check.py [--adam ~/fortran/adam] > notes/integrators-adam-move-check.txt
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

import mpmath as mp

mp.mp.dps = 80
ROOT = Path(__file__).resolve().parent.parent
ADAM_COMMIT = 'ba801226'
ADAM_BM = 'src/lib/common/adam_blanes_moan_object.F90'


def parse_bm(text: str, case: str) -> tuple[list[mp.mpf], list[mp.mpf]]:
    """The literal a(i), b(i) of one `case(...)` block (SELAH) or `if (... SCHEME ...)` block (ADAM), as mpf."""
    a: dict[int, mp.mpf] = {}
    b: dict[int, mp.mpf] = {}
    for name, idx, lit in re.findall(r'\b(?:self%)?([ab])\((\d)\)\s*=\s*([-+]?\d\.\d+)_R\w*P\s*$', text_block(text, case), re.M):
        (a if name == 'a' else b)[int(idx)] = mp.mpf(lit)
    return [a[k] for k in sorted(a)], [b[k] for k in sorted(b)]


def text_block(text: str, key: str) -> str:
    """The lines from the first one containing `key` to the next `case(` / `elseif` / `else` / `endif` line."""
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if key in line)
    out = []
    for line in lines[start + 1:]:
        if re.match(r'\s*(case\s*\(|elseif|else\b|endif|endselect)', line, re.IGNORECASE):
            break
        out.append(line)
    return '\n'.join(out)


def close_bm(a: list[mp.mpf], b: list[mp.mpf]) -> tuple[list[mp.mpf], list[mp.mpf]]:
    """The closures SELAH and ADAM compute: a_m = 1 - 2 sum(a_1..a_{m-1}), b_last = 1/2 - sum(b_1..)."""
    return a + [1 - 2 * mp.fsum(a)], b + [mp.mpf(1) / 2 - mp.fsum(b)]


def palindrome(a: list[mp.mpf], b: list[mp.mpf]) -> list[tuple[str, mp.mpf]]:
    """The flows a1 b1 a2 ... a_m ... b1 a1 (A first), as (operator, fraction), applied left to right."""
    half: list[tuple[str, mp.mpf]] = []
    for i, ai in enumerate(a):
        half.append(('A', ai))
        if i < len(b):
            half.append(('B', b[i]))
    return half + half[-2::-1]


def adam_loop(a: list[mp.mpf], b: list[mp.mpf]) -> list[tuple[str, mp.mpf]]:
    """ADAM's integrate_blanesmoan: nc pairs (B += b_s dt R_B, then D += a_s dt R_D), b_nc = 0."""
    nc = len(a)
    bb = b + [mp.mpf(0)] * (nc - len(b))
    flows: list[tuple[str, mp.mpf]] = []
    for s in range(nc):
        flows += [('B', bb[s]), ('A', a[s])]
    return flows


MAT_A = mp.matrix([[0, 1, 0], [-1, 0, mp.mpf(1) / 3], [mp.mpf(1) / 5, 0, 0]])
MAT_B = mp.matrix([[0, 0, mp.mpf(1) / 2], [0, mp.mpf(-1) / 7, 0], [1, mp.mpf(1) / 4, 0]])


def local_error(flows: list[tuple[str, mp.mpf]], h: mp.mpf) -> mp.mpf:
    """|| product of exact sub-flows - e^{h(A+B)} ||_F; the first flow acts first."""
    psi = mp.eye(3)
    for op, c in flows:
        psi = mp.expm((MAT_A if op == 'A' else MAT_B) * (c * h)) * psi
    return mp.mnorm(psi - mp.expm((MAT_A + MAT_B) * h), 'F')


def slopes(flows: list[tuple[str, mp.mpf]], hs: list[mp.mpf]) -> list[mp.mpf]:
    """Log-log slopes of E(h) between consecutive h."""
    e = [local_error(flows, h) for h in hs]
    return [mp.log(e[i + 1] / e[i]) / mp.log(hs[i + 1] / hs[i]) for i in range(len(hs) - 1)], e


def report_bm(name: str, order: int, a: list[mp.mpf], b: list[mp.mpf]) -> None:
    """Sums, the slope of E(h) at moderate h (the declared order + 1) and the residual delta of the printed digits."""
    flows = palindrome(a, b)
    sa = mp.fsum(c for op, c in flows if op == 'A')
    sb = mp.fsum(c for op, c in flows if op == 'B')
    hs = [mp.mpf(2) ** -k for k in range(3, 8)]
    sl, _ = slopes(flows, hs)
    print(f'{name}: {len(flows)} flows, declared order {order}')
    print(f'  sum a - 1 = {mp.nstr(sa - 1, 3)}, sum b - 1 = {mp.nstr(sb - 1, 3)} (closures: zero by construction)')
    print('  slopes of E(h), h = 2^-3..2^-7: ' + ' '.join(mp.nstr(s, 5) for s in sl) + f'  (exact order {order}: {order + 1})')
    # the residual: E(h) = delta h^(q+1) + C h^(p+1); at h = 1e-20 the C term is below 1e-100, so E/h^(q+1) -> delta
    for q in range(1, order):
        h = mp.mpf(10) ** -20
        print(f'  E(h)/h^{q + 1} at h = 1e-20: {mp.nstr(local_error(flows, h) / h ** (q + 1), 3)}')
    h = mp.mpf(2) ** -7
    big_c = local_error(flows, h) / h ** (order + 1)
    delta = local_error(flows, mp.mpf(10) ** -20) / mp.mpf(10) ** -60
    cross = (delta / big_c) ** (mp.mpf(1) / (order - 2))
    print(f'  C = E(2^-7)/2^-{7 * (order + 1)} = {mp.nstr(big_c, 3)}; delta h^3 overtakes C h^{order + 1} below '
          f'h = {mp.nstr(cross, 3)}, where E = {mp.nstr(big_c * cross ** (order + 1), 2)}')
    print()


def lf_matrix(mu_dt: mp.mpc, nu: mp.mpf, alpha: mp.mpf) -> mp.matrix:
    """One in-place step of SELAH's leapfrog + RAW on y' = mu y: (h, q) -> (h', q'), as a 2x2 matrix."""
    # new = h + 2 mu_dt q; d = nu/2 (h - 2q + new) = nu (h + (mu_dt - 1) q)
    return mp.matrix([[alpha * nu, 1 + alpha * nu * (mu_dt - 1)],
                      [1 + (alpha - 1) * nu, 2 * mu_dt + (alpha - 1) * nu * (mu_dt - 1)]])


def lf_roots(mu_dt: mp.mpc, nu: mp.mpf, alpha: mp.mpf) -> tuple[mp.mpc, mp.mpc]:
    """Williams (2009) eq. (11): A^2 - (nu + 2 (1 - nu (1 - alpha)/2) mu dt) A + (nu - 1 + alpha nu mu dt) = 0.
    Returns (physical, computational): the root nearer 1 first."""
    t = nu + 2 * (1 - nu * (1 - alpha) / 2) * mu_dt
    d = nu - 1 + alpha * nu * mu_dt
    r = mp.sqrt(t * t - 4 * d)
    a1, a2 = (t + r) / 2, (t - r) / 2
    return (a1, a2) if abs(a1 - 1) <= abs(a2 - 1) else (a2, a1)


def lf_bound(nu: mp.mpf, alpha: mp.mpf, axis: str) -> mp.mpf:
    """Largest beta with max |A| <= 1 + 1e-40 on mu dt in [0, i beta] (axis 'imag') or [-beta, 0] ('real'), by a
    scan of step 1e-3 up to 3 and a bisection of the first crossing to 1e-12."""
    def stable(x: mp.mpf) -> bool:
        mu_dt = mp.mpc(0, x) if axis == 'imag' else mp.mpc(-x, 0)
        return max(abs(a) for a in lf_roots(mu_dt, nu, alpha)) <= 1 + mp.mpf(10) ** -40
    x, step = mp.mpf(0), mp.mpf(10) ** -3
    if not stable(step / 1000):
        return mp.mpf(0)
    while x < 3 and stable(x + step):
        x += step
    if x >= 3:
        return mp.mpf(3)
    lo, hi = x, x + step
    while hi - lo > mp.mpf(10) ** -12:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if stable(mid) else (lo, mid)
    return lo


def lf_orders(nu: mp.mpf, alpha: mp.mpf) -> tuple[list[mp.mpf], list[mp.mpf]]:
    """Amplitude and phase errors at t = 1 of the physical mode (omega = 1, dt = 2^-k, k = 4..9), and their slopes."""
    amp, pha = [], []
    for k in range(4, 10):
        dt = mp.mpf(2) ** -k
        a1, _ = lf_roots(mp.mpc(0, dt), nu, alpha)
        n = 2 ** k
        amp.append(abs(abs(a1) ** n - 1))
        pha.append(abs(n * mp.arg(a1) - 1))
    sl = lambda e: [mp.log(e[i] / e[i + 1], 2) if e[i + 1] > 0 else mp.nan for i in range(len(e) - 1)]
    return sl(amp), sl(pha)


def report_leapfrog() -> None:
    """The numbers of notes/integrators-adam-move.md section 2."""
    print('## Leapfrog + RAW, as SELAH runs it in place\n')
    worst = mp.mpf(0)
    for nu, alpha in [(0, 1), ('0.2', 1), ('0.2', '0.5'), ('0.2', '0.53'), ('0.01', 1), ('0.1', '0.53')]:
        nu, alpha = mp.mpf(nu), mp.mpf(alpha)
        for mu_dt in [mp.mpc(0, '0.3'), mp.mpc(0, '0.9'), mp.mpc('-0.2', '0.5'), mp.mpc('-0.1', 0)]:
            ev = mp.eig(lf_matrix(mu_dt, nu, alpha))[0]
            ro = lf_roots(mu_dt, nu, alpha)
            worst = max(worst, min(abs(ev[0] - ro[0]) + abs(ev[1] - ro[1]), abs(ev[0] - ro[1]) + abs(ev[1] - ro[0])))
    print(f'eigenvalues of the in-place transfer matrix vs Williams (2009) eq. (11): max difference {mp.nstr(worst, 3)}')
    print('  (the in-place kernel is Williams\'s scheme: leapfrog on the singly filtered value, filter (8)-(9))\n')
    print('| scheme | nu | alpha | amplitude slopes | phase slopes | imag bound | real bound | |A_comp| at mu dt -> 0 |')
    print('|---|---|---|---|---|---|---|---|')
    for name, nu, alpha in [('leapfrog', 0, 1), ('RA', '0.2', 1), ('RA (ADAM nu)', '0.01', 1),
                            ('RAW, mean-conserving', '0.2', '0.5'), ('leapfrog-raw (default)', '0.2', '0.53'),
                            ('RAW', '0.1', '0.53')]:
        nu, alpha = mp.mpf(nu), mp.mpf(alpha)
        sa, sp = lf_orders(nu, alpha)
        ai = lf_bound(nu, alpha, 'imag')
        ar = lf_bound(nu, alpha, 'real')
        comp = abs(lf_roots(mp.mpc(0, mp.mpf(10) ** -30), nu, alpha)[1])
        amp = ' '.join(mp.nstr(x, 3) for x in sa[-3:]) if nu > 0 else '(|A| = 1)'
        print(f'| {name} | {mp.nstr(nu, 3)} | {mp.nstr(alpha, 3)} | {amp} | ' +
              ' '.join(mp.nstr(x, 3) for x in sp[-3:]) + f' | {mp.nstr(ai, 10)} | {mp.nstr(ar, 10)} | {mp.nstr(comp, 6)} |')
    print()
    nu, alpha = mp.mpf('0.2'), mp.mpf('0.53')
    est = mp.sqrt(8 * (alpha - mp.mpf(1) / 2) * (1 - nu / 2))
    print(f'Williams (2009) eq. (21), the estimate of the stable range for alpha = 0.53, nu = 0.2: {mp.nstr(est, 6)}')
    # the filtered imaginary-axis bound as a table in nu, alpha (the stepper computes it the same way)
    print('\nimaginary-axis bound, rows nu, columns alpha:')
    alphas = ['0.5', '0.51', '0.53', '0.55', '0.6', '0.75', '1']
    print('| nu \\ alpha | ' + ' | '.join(alphas) + ' |')
    print('|---|' + '---|' * len(alphas))
    for nu in ['0.01', '0.05', '0.1', '0.2', '0.3']:
        row = [mp.nstr(lf_bound(mp.mpf(nu), mp.mpf(a), 'imag'), 4) for a in alphas]
        print(f'| {nu} | ' + ' | '.join(row) + ' |')
    print()
    # the filter on sequences: SELAH's d and ADAM's (q_old(:,1) = U^n, q_old(:,2) = q = U^{n+1})
    for label, seq in [('constant 3, 3, 3', [3, 3, 3]), ('linear 1, 2, 3', [1, 2, 3])]:
        u0, u1, u2 = (mp.mpf(x) for x in seq)
        nu = mp.mpf('0.2')
        print(f'filter d on the {label} sequence: SELAH nu/2 (U0 - 2 U1 + U2) = {mp.nstr(nu / 2 * (u0 - 2 * u1 + u2), 3)}, '
              f'ADAM nu/2 (U1 - 2 U2 + U2) = {mp.nstr(nu / 2 * (u1 - 2 * u2 + u2), 3)}')
    print()
    # the start-up: one ssp-22 step from U0 gives U1 with local error dt^3/6 (omega = 1); the computational mode it
    # excites is the component of (U0, U1) along the computational eigenvector
    print('start-up (y\' = i y, unfiltered): one ssp-22 step, then leapfrog; computational-mode amplitude after start:')
    for k in [3, 4, 5, 6]:
        dt = mp.mpf(2) ** -k
        z = mp.mpc(0, dt)
        u0, u1 = mp.mpc(1), 1 + z + z * z / 2  # ssp-22 on y' = i y: the degree-2 Taylor polynomial
        a1, a2 = lf_roots(z, mp.mpf(0), mp.mpf(1))
        # (h, q) = (U0, U1) = c1 (1, a1) + c2 (1, a2)
        c2 = (u1 - a1 * u0) / (a2 - a1)
        print(f'  dt = 2^-{k}: |c_comp| = {mp.nstr(abs(c2), 4)}, |c_comp|/dt^3 = {mp.nstr(abs(c2) / dt ** 3, 4)}')
    print()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--adam', type=Path, default=Path.home() / 'fortran' / 'adam')
    args = parser.parse_args()
    selah = (ROOT / 'src/lib/selah_splittings.F90').read_text()
    print(f'SELAH sources: {ROOT / "src/lib/selah_splittings.F90"} (mpmath {mp.__version__}, {mp.mp.dps} digits)')
    print('Test matrices: A, B 3x3 rational, [A, B] != 0 (see MAT_A, MAT_B)\n')

    print('## Blanes-Moan (2002) S6 and S10, the digits SELAH holds\n')
    bm = {}
    for name, key, order in [('blanes-moan-s6', 'case(SCHEME_BLANES_MOAN_S6)', 4),
                             ('blanes-moan-s10', 'case(SCHEME_BLANES_MOAN_S10)', 6)]:
        a, b = parse_bm(selah, key)
        print(f'{name}: free a = ' + ', '.join(mp.nstr(x, 17) for x in a) + '; free b = ' +
              ', '.join(mp.nstr(x, 17) for x in b))
        a, b = close_bm(a, b)
        bm[name] = (a, b)
        report_bm(name, order, a, b)

    print('## ADAM ba801226: the same digits?\n')
    try:
        adam = subprocess.run(['git', '-C', str(args.adam), 'show', f'{ADAM_COMMIT}:{ADAM_BM}'], check=True,
                              capture_output=True, text=True).stdout
        for name, key in [('blanes-moan-s6', 'BM_SCHEME4)'), ('blanes-moan-s10', 'BM_SCHEME6)')]:
            a, b = parse_bm(adam, key)
            sa, sb = bm[name]
            nonzero_b = [x for x in b if x != 0]  # ADAM's b(nc) = 0.0, the defect below
            same = a == sa[:-1] and nonzero_b == sb[:-1]
            print(f'{name}: ADAM free a, b equal to SELAH\'s digit for digit: {same} (ADAM b(nc) = 0: {b[-1] == 0})')
    except (subprocess.CalledProcessError, FileNotFoundError, StopIteration) as err:
        print(f'ADAM repository not readable ({err}): skipped')
    print()

    print('## ADAM\'s integrate_blanesmoan: the first half of the palindrome, b first, b_nc = 0\n')
    for name in bm:
        a, b = bm[name]
        flows = adam_loop(a, b)
        sa = mp.fsum(c for op, c in flows if op == 'A')
        sb = mp.fsum(c for op, c in flows if op == 'B')
        sl, e = slopes(flows, [mp.mpf(2) ** -k for k in range(3, 8)])
        print(f'{name} as ADAM runs it: {len(flows)} flows, sum a = {mp.nstr(sa, 6)}, sum b = {mp.nstr(sb, 6)}')
        print('  slopes of E(h), h = 2^-3..2^-7: ' + ' '.join(mp.nstr(s, 4) for s in sl) +
              '  (1: no order; the step is not consistent)')
    print()
    report_leapfrog()
    return 0


if __name__ == '__main__':
    sys.exit(main())
