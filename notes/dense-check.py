#!/usr/bin/env python3
"""The continuous extensions of SELAH issue #11 (3.1), as polynomials b_i(theta), checked in exact arithmetic.

Why this script exists: a continuous extension (dense output) of a Runge-Kutta step gives u(theta) = q^n + dt sum_i
b_i(theta) R_i from the stage residuals the step already has. SELAH stores b_i(theta) = sum_j d_ij theta^j (j = 1..m):
this script builds the d_ij from each source's published formula, checks that b_i(1) = b_i, and that the extension
has its order: sum_i b_i(theta) Phi_i(t) = theta^|t| / gamma(t) for every rooted tree t up to that order and every
theta (as polynomials in theta), the next order failing. Then it prints the Fortran literals.

dopri-54: Dormand & Prince's continuous extension of order 4 (Dormand & Prince 1986, J. Comput. Appl. Math. 15, 203;
"Runge-Kutta triples"), in the form of Hairer's DOPRI5 code (Hairer, Norsett & Wanner, Solving ODEs I, II.6):
y(theta) = y0 + theta (r2 + (1 - theta) (r3 + theta (r4 + (1 - theta) r5))), r2 = y1 - y0 = h sum b_i k_i,
r3 = h k1 - r2, r4 = r2 - h k7 - r3, r5 = h sum d_i k_i, with k7 = f(y1) the first-same-as-last stage.

Usage: python3 -I notes/dense-check.py [--fortran]
"""
from __future__ import annotations

import importlib.util
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('mc', HERE / 'methods-check.py')
mc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mc)

DOPRI54 = {
    'c': ['0', '1/5', '3/10', '4/5', '8/9', '1', '1'],
    'a': [[], ['1/5'], ['3/40', '9/40'], ['44/45', '-56/15', '32/9'],
          ['19372/6561', '-25360/2187', '64448/6561', '-212/729'],
          ['9017/3168', '-355/33', '46732/5247', '49/176', '-5103/18656'],
          ['35/384', '0', '500/1113', '125/192', '-2187/6784', '11/84']],
    'b': ['35/384', '0', '500/1113', '125/192', '-2187/6784', '11/84', '0'],
    # Hairer's DOPRI5, d1 .. d7
    'd': ['-12715105075/11282082432', '0', '87487479700/32700410799', '-10690763975/1880347072',
          '701980252875/199316789632', '-1453857185/822651844', '69997945/29380423'],
}


def poly_mul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def poly_add(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else F(0)) + (q[i] if i < len(q) else F(0)) for i in range(n)]


def dopri54_dense():
    """b_i(theta) as coefficient lists [theta^0, theta^1, ...] from DOPRI5's formula."""
    s = 7
    b = [F(x) for x in DOPRI54['b']]
    d = [F(x) for x in DOPRI54['d']]
    e = lambda i: [F(1) if k == i else F(0) for k in range(s)]  # noqa: E731 (unit vector)
    r2 = b                                   # coefficients of h k_i
    r3 = [e(0)[i] - r2[i] for i in range(s)]
    r4 = [r2[i] - e(6)[i] - r3[i] for i in range(s)]
    r5 = d
    th, om = [F(0), F(1)], [F(1), F(-1)]    # theta, 1 - theta
    out = []
    for i in range(s):
        inner = poly_add([r4[i]], poly_mul(om, [r5[i]]))      # r4 + (1 - theta) r5
        inner = poly_add([r3[i]], poly_mul(th, inner))         # r3 + theta (...)
        inner = poly_add([r2[i]], poly_mul(om, inner))         # r2 + (1 - theta) (...)
        out.append(poly_mul(th, inner))                        # theta (...)
    return out


def check(name, data, dense, order):
    tb = mc.Tableau({'name': name, 'stages': len(data['c']), 'exact': True, 'digits': None, 'order': 5,
                     'embedded_order': 0, 'c': data['c'], 'a': data['a'], 'b': data['b']})
    s = tb.s
    ok = all(sum(p) == F(x) for p, x in zip(dense, data['b'])) and all(p[0] == 0 for p in dense)
    worst_next = F(0)
    for k in range(1, order + 2):
        for t in mc.trees(k):
            phi = tb.phi(t, False)
            poly = [F(0)] * (max(len(p) for p in dense))
            for i in range(s):
                poly = poly_add(poly, [c * phi[i] for c in dense[i]])
            target = [F(0)] * len(poly)
            if k < len(target):
                target[k] = F(1, mc.gamma(t))
            diff = [poly[j] - target[j] for j in range(len(poly))]
            if k <= order:
                ok &= all(x == 0 for x in diff)
            else:
                worst_next = max(worst_next, max(abs(x) for x in diff))
    print(f'{name}: b_i(1) = b_i, b_i(0) = 0, the conditions to order {order} exactly: {ok}; '
          f'order {order + 1} misses by up to {float(worst_next):.3g}')
    return ok and worst_next > 0


def fortran(name, dense):
    m = max(len(p) for p in dense) - 1
    lines = [f'   case(\'{name}\') ! b_i(theta) = sum_j d(i,j) theta^j, j = 1..{m} (notes/dense-check.py)',
             f'      allocate(bt%b_dense({len(dense)},{m})) ; bt%b_dense = 0._R_P']
    for i, p in enumerate(dense):
        for j in range(1, len(p)):
            if p[j] != 0:
                lines.append(f'      bt%b_dense({i + 1},{j}) = {mc.literal(p[j])}')
    return '\n'.join(lines)


def main() -> int:
    dense = dopri54_dense()
    ok = check('dopri-54', DOPRI54, dense, 4)
    if '--fortran' in sys.argv:
        print(fortran('dopri-54', dense))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
