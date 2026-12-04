#!/usr/bin/env python3
"""The reference of selah_test_newton_krylov: bdf-2 on the 2-D heat equation, each step by a dense direct solve.

The discrete problem (the test's, value for value): N = 64 interior points per direction on the unit square, h =
1/(N + 1), x_i = i h; u = 0 on the boundary (the ghost cells); R(u) = the 5-point Laplacian of u plus the source 1;
u^0 = 16 x(1 - x) y(1 - y) exp(x - y) + sin(5 pi x) sin(3 pi y) / 10, and the history level U^{-1} = u^0; bdf-2,
U^{n+1} = 4/3 U^n - 1/3 U^{n-1} + 2/3 dt R(U^{n+1}), dt = 25 h^2 (100 times forward Euler's bound h^2/4); 5 steps.
Each step solves (I - 2/3 dt A) U^{n+1} = 4/3 U^n - 1/3 U^{n-1} + 2/3 dt (the source) with numpy's dense LU
(4096 x 4096). Prints the values of U^5 at the 16 points (i, j), i, j in {8, 24, 40, 56}, and ||U^5||_2, as the
Fortran literals the test holds.

Usage: python3 notes/heat-bdf2-reference.py
"""

import numpy as np

N = 64
h = 1.0 / (N + 1)
x = np.arange(1, N + 1) * h
X, Y = np.meshgrid(x, x, indexing='ij')                 # X[i, j] = x_i, Y[i, j] = y_j
u0 = 16 * X * (1 - X) * Y * (1 - Y) * np.exp(X - Y) + np.sin(5 * np.pi * X) * np.sin(3 * np.pi * Y) / 10

d = np.diag(-2.0 * np.ones(N)) + np.diag(np.ones(N - 1), 1) + np.diag(np.ones(N - 1), -1)
I = np.eye(N)
A = (np.kron(d, I) + np.kron(I, d)) / h**2               # acting on u.ravel() (C order: index i N + j)
dt = 25 * h**2
gam = 2.0 / 3.0 * dt
M = np.eye(N * N) - gam * A

un, unm1 = u0.ravel().copy(), u0.ravel().copy()
for _ in range(5):
    rhs = 4.0 / 3.0 * un - 1.0 / 3.0 * unm1 + gam * 1.0
    unp1 = np.linalg.solve(M, rhs)
    unm1, un = un, unp1
u = un.reshape(N, N)
pts = [8, 24, 40, 56]
print('! U^5 at (i, j), i, j = 8, 24, 40, 56 (the first index fastest), and ||U^5||_2')
vals = [u[i - 1, j - 1] for j in pts for i in pts]
for k in range(0, 16, 4):
    print('   ' + ', '.join(f'{v:.17e}_R_P' for v in vals[k:k + 4]) + ', &')
print(f'   norm = {np.sqrt(np.sum(u**2)):.17e}_R_P')
print(f'! residual of the last solve: {np.max(np.abs(M @ unp1 - rhs)):.2e}')
