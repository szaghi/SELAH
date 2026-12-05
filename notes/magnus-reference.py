#!/usr/bin/env python3
"""The dense reference of selah_test_magnus's Krylov action (#6, 2.3): CF4:2 on a 1-D advection, the whole operator.

u_t = -c(t) u_x on [0, 1], periodic, 64 cells (x_i = (i - 1/2) / 64), the centred difference of GIDEON's
gideon_fd_d1_c2, (D u)_i = (u_{i+1} - u_{i-1}) / (2 dx): A(t) = -c(t) D, skew-symmetric, c(t) = 1 + sin(2 pi t) / 2.
CF4:2 (notes/methods/magnus/cf4-2.json, through notes/magnus-check.py: its Gauss-node form) advances
u^{n+1} = exp(B_2) exp(B_1) u^n, B_j = h sum_k a_jk A(t^n + c_k h), 100 steps of h = 0.01 from the Gaussian
u^0 = exp(-100 (x - 1/2)^2). Every exponential is the dense 64 x 64 one, exp(s (-D)) = V diag(exp(-s lambda)) V^-1
from mpmath's eigen-decomposition of D at 30 digits, so the result has no Krylov error and no Pade error: it is the
scheme's exact discrete solution. The eigenvalues are checked against D's analytic ones, i sin(2 pi k / 64) / dx.

Usage: python3 -I notes/magnus-reference.py > notes/magnus-reference.txt
"""

import importlib.util
import json
from pathlib import Path

import mpmath as mp

mp.mp.dps = 30
HERE = Path(__file__).parent
N, STEPS = 64, 100
H = mp.mpf(1) / 100


def cf42():
    spec = importlib.util.spec_from_file_location('magnus_check', HERE / 'magnus-check.py')
    mc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mc)
    s = json.loads((HERE / 'methods' / 'magnus' / 'cf4-2.json').read_text())
    a, c, _, _ = mc.scheme_data(s)
    return [[mp.mpf(x) for x in row] for row in a], [mp.mpf(x) for x in c]


def main():
    a, c = cf42()
    dx = mp.mpf(1) / N
    d = mp.matrix(N, N)
    for i in range(N):
        d[i, (i + 1) % N] = 1 / (2 * dx)
        d[i, (i - 1) % N] = -1 / (2 * dx)
    lam, v = mp.eig(d)
    exact = sorted([mp.mpc(0, mp.sin(2 * mp.pi * k / N) / dx) for k in range(N)], key=lambda z: (mp.im(z), mp.re(z)))
    got = sorted(lam, key=lambda z: (mp.im(z), mp.re(z)))
    err = max(abs(x - y) for x, y in zip(got, exact))
    assert err < mp.mpf('1e-20'), err
    vinv = mp.inverse(v)
    u = mp.matrix([mp.exp(-100 * ((i + mp.mpf(1) / 2) * dx - mp.mpf(1) / 2) ** 2) for i in range(N)])
    speed = lambda t: 1 + mp.sin(2 * mp.pi * t) / 2
    w = vinv * u
    for n in range(STEPS):
        t = n * H
        for row in a:                                   # B_1 first
            s = H * sum(row[k] * speed(t + c[k] * H) for k in range(len(c)))
            for i in range(N):
                w[i] = mp.exp(-s * lam[i]) * w[i]
    u = v * w
    print(f'# notes/magnus-reference.py: CF4:2, {STEPS} steps of h = 0.01, 64 cells; eigenvalues within {mp.nstr(err, 3)}')
    print(f'# imaginary part of the result (round-off of the complex basis): {mp.nstr(max(abs(mp.im(x)) for x in u), 3)}')
    for i in range(N):
        print(f'{i + 1:3d} {mp.nstr(mp.re(u[i]), 20, min_fixed=-30, max_fixed=30)}')
    print(f'norm {mp.nstr(mp.sqrt(sum(mp.re(x) ** 2 for x in u)), 20)}')


if __name__ == '__main__':
    main()
