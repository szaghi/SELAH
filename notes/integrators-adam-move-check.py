#!/usr/bin/env python3
"""Check the integrators SELAH takes over from ADAM (issue #3), in multiple-precision arithmetic.

Why this script exists: notes/integrators-adam-move.md states, for each scheme ADAM deleted, what SELAH implements and
why it is right. The numbers in that note come from here, computed independently of SELAH's Fortran tests:

- Blanes-Moan S6 and S10: the coefficients parsed from src/lib/selah_splittings.F90 (no transcription by hand), and the
  same digits in ADAM's blanes_moan_object at ba801226 (read with git, if the ADAM repository is found); the composition
  applied to e^{hA}, e^{hB} of two non-commuting matrices in 80-digit arithmetic, against e^{h(A+B)}: the local error
  E(h) = C h^(p+1) of an exact order-p method, plus delta h^(q+1) where the printed digits miss a lower-order condition
  q < p. E(h)/h^(q+1) at h -> 0 gives delta, the residual the printed digits leave in the order conditions;
- ADAM's Blanes-Moan loop (the first half of the palindrome, b first, b_nc = 0): its sums and its local error.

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
    return 0


if __name__ == '__main__':
    sys.exit(main())
