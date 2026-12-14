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


def one_sign_columns(a, b) -> bool:
    """Every column k of the explicit tableau, a[i][k] for i > k and b[k], has one sign (zeros allowed), and a zero
    b[k] has a zero column: the tableaux of a downwind scheme (Ruuth & Spiteri 2004, Eq. (2.3); SELAH's
    selah_tableaux one_sign_columns)."""
    s = len(b)
    for k in range(s):
        col = [a[i][k] for i in range(k + 1, s)]
        if b[k] == 0:
            if any(x != 0 for x in col):
                return False
        elif any(x * b[k] < 0 for x in col):
            return False
    return True


def downwind_ssp_radius(a, b, tol=NEGATIVE):
    """The SSP coefficient with the downwind residual F~ on the stages of negative weight (#16): Kraaijevanger's
    radius of |K|, the tableau of absolute values (Ruuth & Spiteri 2004; notes/downwind-check.py's monotonicity()).
    With one sign per column, K = K+ - K- and |K| = K+ + K-, and the stages are a convex combination of forward Euler
    steps with F and backward ones with F~ exactly where the method of |K| is absolutely monotonic. 0 for a tableau
    with a column of both signs."""
    if not one_sign_columns(a, b):
        return mp.mpf(0)
    s = len(b)
    return ssp_radius([[abs(a[i][j]) for j in range(s)] for i in range(s)], [abs(x) for x in b], tol=tol)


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


# ------------------------------------------------------------------------------------------------ internal stability
# The internal amplification of a scheme in a storage form (Ketcheson, Loczi & Parsani 2014): a rounding error delta
# made when the form writes a register (a stage state, a Williamson increment, the new solution) reaches the step's
# result multiplied by theta(z), z = lambda dt, on u' = lambda u. Each form is a linear recurrence in the registers, so
# theta is evaluated by propagating a unit perturbation from the write to the end of the step. The theta are
# polynomials in z (explicit schemes): their maximum over the absolute stability region S is taken on its boundary,
# and every point of the curve |R(z)| = 1 lies in S and the boundary of S lies on it, so the maximum over S is the
# maximum over the roots of R(z) = e^{i phi}, phi in [0, 2 pi). Floating point (numpy): the amplification is needed
# to a few digits, and the roots of R(z) - e^{i phi} of degree <= 17 at |z| <= 25 are well conditioned.

def stability_coefficients(a, b):
    """g_0..g_s of R(z) = sum g_k z^k, g_k = b^T A^{k-1} 1 (an explicit tableau), floats."""
    import numpy as np
    a, b = np.array(a, dtype=float), np.array(b, dtype=float)
    g, v = [1.0], np.ones(len(b))
    for _ in range(len(b)):
        g.append(float(b @ v))
        v = a @ v
    return g


def writes_butcher(a, b, z):
    """(theta, w) of the Butcher form at z: one write per stage state Y_i = u + z sum_j a_ij Y_j, i >= 2 (stage 1 is a
    copy of u, exact: SELAH's stage-state kernel), then the result. theta_i = z b^T (I - zA)^{-1} e_i, theta_result = 1;
    w the sum of the absolute values of the terms each write adds, for u = 1."""
    import numpy as np
    a, b = np.array(a, dtype=complex), np.array(b, dtype=complex)
    s = len(b)
    m = np.eye(s) - z * a
    y = np.linalg.solve(m, np.ones(s))                  # the stage states
    theta = z * np.linalg.solve(m.T, b)                  # z b^T (I - zA)^{-1}, as a row
    terms = 1 + np.abs(a) @ np.abs(z * y)                # |u| + sum_j |a_ij z Y_j|: what the write's sum rounds
    res = 1 + np.abs(b) @ np.abs(z * y)
    return np.append(theta[1:], 1.0), np.append(terms[1:], res)


def writes_shu_osher(alpha, beta, z):
    """(theta, w) of a Shu-Osher form: Y_1 = u, Y_i = v_i u + sum_k (alpha_ik + z beta_ik) Y_k for i = 2..s+1,
    v_i = 1 - sum_k alpha_ik; one write per Y_i, i >= 2 (Y_{s+1} the result)."""
    import numpy as np
    al, be = np.array(alpha, dtype=complex), np.array(beta, dtype=complex)  # (s+1) x s
    s = al.shape[1]
    n = s + 1
    m = np.eye(n, dtype=complex)
    m[:, :s] -= al + z * be
    m[0, :] = 0
    m[0, 0] = 1
    rhs = np.append(1.0, 1 - al[1:].sum(axis=1)).astype(complex)
    y = np.linalg.solve(m, rhs)
    e_last = np.zeros(n, dtype=complex)
    e_last[-1] = 1
    theta = np.linalg.solve(m.T, e_last)                 # d Y_{s+1} / d delta_i
    terms = np.abs(rhs) + (np.abs(al) + np.abs(z * be)) @ np.abs(y[:s])
    return theta[1:], terms[1:]


def writes_williamson_2n(a2n, b2n, z):
    """(theta, w) of the Williamson 2N form: per stage dq_i = A_i dq_{i-1} + z q_{i-1}, q_i = q_{i-1} + B_i dq_i, two
    writes (dq_i, q_i); q_s the result."""
    import numpy as np
    s = len(a2n)

    def run(start, pert):
        q, dq = (1.0 + 0j, 0j) if start is None else start
        for i in range(s):
            dq = a2n[i] * dq + z * q + (pert == (i, 0))
            q = q + b2n[i] * dq + (pert == (i, 1))
        return q
    w = []
    q, dq = 1.0 + 0j, 0j
    for i in range(s):
        w.append(abs(a2n[i] * dq) + abs(z * q))
        dq = a2n[i] * dq + z * q
        w.append(abs(q) + abs(b2n[i] * dq))
        q = q + b2n[i] * dq
    base = run(None, None)
    theta = [run(None, (i, k)) - base for i in range(s) for k in (0, 1)]
    return np.array(theta), np.array(w)


def stability_component(g, n_phi=2048):
    """The outer boundary of the component of S = {|R| <= 1} whose closure holds the origin: R(0) = 1 puts 0 on the
    curve |R| = 1, and along a closed boundary arg R grows by 2 pi per zero of R inside, so the root branch of
    R(z) = e^{i phi} that starts at z = 0 is followed in phi until it returns to 0. Returns (curve points, phi)."""
    import numpy as np
    coeffs = np.array(g[::-1], dtype=complex)
    zs, phis = [0j], [0.0]
    z, phi, dphi = 0j, 0.0, 2 * np.pi / n_phi
    for _ in range(n_phi * (len(g) + 1)):
        phi += dphi
        c = coeffs.copy()
        c[-1] -= np.exp(1j * phi)
        r = np.roots(c)
        z = r[int(np.argmin(np.abs(r - z)))]
        zs.append(z)
        phis.append(phi)
        if phi > np.pi and abs(z) < 2 * dphi:
            break
    return np.array(zs), np.array(phis)


def _inside(points, poly):
    """Ray casting: whether each point lies inside the closed polygon poly (complex vertices)."""
    import numpy as np
    x, y = points.real[:, None], points.imag[:, None]
    x1, y1 = poly.real[None, :], poly.imag[None, :]
    x2, y2 = np.roll(poly.real, -1)[None, :], np.roll(poly.imag, -1)[None, :]
    cross = ((y1 > y) != (y2 > y)) & (x < (x2 - x1) * (y - y1) / np.where(y2 != y1, y2 - y1, 1) + x1)
    return np.count_nonzero(cross, axis=1) % 2 == 1


def internal_amplification(g, writes, n_phi=2048):
    """max over S0 of max_w |theta_w(z)|, its point z* and write index. S0 is the component of the absolute stability
    region that touches the origin (the islands of |R| <= 1 far from it, around the zeros of R of a high-order
    scheme, are left out: feagin-108's maximum sat at z = 11.5 - 11.1i otherwise). The maximum of the polynomials
    theta_w over S0 lies on its boundary: the outer curve (stability_component) or the curve |R| = 1 around a hole,
    whose points are found among the roots of R(z) = e^{i phi} on n_phi angles inside the outer curve; the best is
    refined by golden section in phi on its root branch."""
    import numpy as np
    coeffs = np.array(g[::-1], dtype=complex)

    def roots(phi):
        c = coeffs.copy()
        c[-1] -= np.exp(1j * phi)
        return np.roots(c)

    def value(z):
        th, _ = writes(z)
        k = int(np.argmax(np.abs(th)))
        return float(abs(th[k])), k
    curve, curve_phi = stability_component(g, n_phi)
    cands = [(z, ph) for z, ph in zip(curve, curve_phi)]
    for phi in np.linspace(0, 2 * np.pi, n_phi, endpoint=False):
        r = roots(phi)
        r = r[np.isfinite(r)]
        if r.size:
            for z in r[_inside(r, curve)]:
                cands.append((z, phi))
    best = (-1.0, 0j, 0, 0.0)
    for z, phi in cands:
        v, k = value(z)
        if v > best[0]:
            best = (v, z, k, phi)
    v0, z0, k0, phi0 = best
    lo, hi = phi0 - 2 * np.pi / n_phi, phi0 + 2 * np.pi / n_phi
    zc = z0

    def at(phi):
        nonlocal zc
        r = roots(phi)
        zc = r[int(np.argmin(np.abs(r - zc)))]
        return value(zc)[0]
    gr = (np.sqrt(5) - 1) / 2
    x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
    f1, f2 = at(x1), at(x2)
    for _ in range(60):
        if f1 > f2:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - gr * (hi - lo)
            f1 = at(x1)
        else:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + gr * (hi - lo)
            f2 = at(x2)
    r = roots((lo + hi) / 2)
    z = r[int(np.argmin(np.abs(r - z0)))]
    v, k = value(z)
    return (v, z, k) if v >= v0 else (v0, z0, k0)


def rounding_bound(writes, z):
    """sum_w |theta_w(z)| w(z): the first-order bound of a step's rounding error, in units of eps |u|; w(z) is the sum
    of the absolute values of the terms the write combines (the summation bound: a Butcher stage state with large
    coefficients that cancel rounds far more than eps |Y_i|, 41 times for lsrk-144 against eps |Y_i|, #14 1.2)."""
    import numpy as np
    th, w = writes(z)
    return float(np.sum(np.abs(th) * np.abs(w)))


# ------------------------------------------------------------------------------------------------ error constants
# tau(t) = (b^T phi(t) - 1/gamma(t)) / sigma(t), the coefficient of the elementary differential of the tree t in the
# local error of an explicit tableau (Butcher 2008, ch. 3; Kennedy, Carpenter & Lewis 2000, eq. (8)); A^(q) its 2-norm
# over the trees of order q. A tree is a sorted tuple of its subtrees (notes/methods-check.py's canonical form): the
# caller passes the trees of each order and gamma(t), so that this module keeps no tree generator of its own.

def symmetry(t) -> int:
    """sigma(t): the order of the automorphism group of the rooted tree t."""
    from collections import Counter
    from math import factorial
    s = 1
    for u, m in Counter(t).items():
        s *= factorial(m) * symmetry(u) ** m
    return s


class ElementaryWeights:
    """The stage vectors phi(t) of a tableau (phi of the one-node tree: ones; phi(t)_i = prod_u (A phi(u))_i), cached per
    tree, in mp; A explicit or diagonally implicit (a full lower triangle)."""

    def __init__(self, a):
        self.a = [[mp.mpf(x) for x in row] for row in a]
        self.s = len(self.a)
        self.cache = {}

    def phi(self, t):
        if t not in self.cache:
            v = [mp.mpf(1)] * self.s
            for u in t:
                pu = self.phi(u)
                v = [v[i] * mp.fsum(self.a[i][j] * pu[j] for j in range(i + 1)) for i in range(self.s)]
            self.cache[t] = v
        return self.cache[t]

    def tau(self, w, t, gamma) -> mp.mpf:
        p = self.phi(t)
        return (mp.fsum(mp.mpf(w[i]) * p[i] for i in range(self.s)) - mp.mpf(1) / gamma(t)) / symmetry(t)


def error_norms(ew, w, trees_of_order, gamma, q):
    """(2-norm, max-norm) of tau over the trees of order q, and the tau themselves (a dict tree -> tau)."""
    taus = {t: ew.tau(w, t, gamma) for t in trees_of_order(q)}
    vals = list(taus.values())
    return mp.sqrt(mp.fsum(x ** 2 for x in vals)), max(abs(x) for x in vals), taus


def pair_ratios(ew, b, b_hat, p_hat, trees_of_order, gamma):
    """Dormand & Prince's (1980) measures of a pair whose embedded weights have order p_hat: A-hat = ||tau-hat||_2 at
    order p_hat + 1, B = ||tau-hat^(p_hat+2)|| / A-hat, C = ||tau-hat^(p_hat+2) - tau^(p_hat+2)|| / A-hat,
    E = ||tau^(p_hat+2)|| / A-hat (Kennedy, Carpenter & Lewis 2000, section 2.4)."""
    a_hat, _m, _t = error_norms(ew, b_hat, trees_of_order, gamma, p_hat + 1)
    n_hat2, _m, th = error_norms(ew, b_hat, trees_of_order, gamma, p_hat + 2)
    n2, _m, tm = error_norms(ew, b, trees_of_order, gamma, p_hat + 2)
    diff = mp.sqrt(mp.fsum((th[t] - tm[t]) ** 2 for t in th))
    return a_hat, n_hat2 / a_hat, diff / a_hat, n2 / a_hat


# ------------------------------------------------------------------------------------------------ algebraic stability
def algebraic_stability(a, b):
    """(every b_i >= 0, lambda_min(M)) with M = BA + A^T B - b b^T, B = diag(b) (Burrage & Butcher 1979; Crouzeix
    1979): the method is algebraically stable (hence B-stable) when b >= 0 and M is positive semidefinite. In mp; the
    eigenvalues of the symmetric M by mp.eigsy."""
    s = len(b)
    m = mp.matrix(s, s)
    for i in range(s):
        for j in range(s):
            aij = a[i, j] if isinstance(a, mp.matrix) else a[i][j]
            aji = a[j, i] if isinstance(a, mp.matrix) else a[j][i]
            m[i, j] = b[i] * aij + aji * b[j] - b[i] * b[j]
    ev = mp.eigsy(m, eigvals_only=True)
    return all(x >= 0 for x in b), min(ev[i] for i in range(s))


# ------------------------------------------------------------------------------------------------ A(alpha)
def lmm_locus(a, b):
    """The boundary locus z(theta) = rho(e^{i theta}) / sigma(e^{i theta}) of the k-step scheme
    u^{n+1} = sum_{j=1..k} a_j u^{n+1-j} + dt sum_{j=0..k} b_j R^{n+1-j} (SELAH's convention: a = a_1..a_k,
    b = b_0..b_k): rho(zeta) = zeta^k - sum_j a_j zeta^{k-j}, sigma(zeta) = sum_j b_j zeta^{k-j}."""
    k = len(a)

    def z(th):
        w = mp.exp(1j * th)
        rho = w ** k - mp.fsum(a[j - 1] * w ** (k - j) for j in range(1, k + 1))
        sig = mp.fsum(b[j] * w ** (k - j) for j in range(0, k + 1))
        return rho / sig
    return z


def a_alpha(locus, n=20000):
    """The A(alpha) angle in degrees of a scheme whose unstable set lies inside its boundary locus, to the right of
    the origin (BDF): the largest alpha with the sector |arg(-z)| < alpha free of the locus, the minimum over theta of
    |arg(-z(theta))| over the locus points with Re z < 0; 90 when the locus never enters the left half plane. A scan of
    n angles, then a ternary search around the smallest."""
    def ang(th):
        z = locus(th)
        return mp.pi / 2 if mp.re(z) >= 0 else abs(mp.arg(-z))
    best, tb = mp.pi / 2, None
    for i in range(1, n):
        th = mp.pi * i / n
        v = ang(th)
        if v < best:
            best, tb = v, th
    if tb is None:
        return mp.mpf(90)
    lo, hi = tb - mp.pi / n, tb + mp.pi / n
    for _ in range(100):
        m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if ang(m1) < ang(m2):
            hi = m2
        else:
            lo = m1
    return ang((lo + hi) / 2) * 180 / mp.pi


# ------------------------------------------------------------------------------------------------ linear order
def linear_order(a, b, tol, jmax=None):
    """The largest p with b^T A^{j-1} 1 = 1/j! for j = 1..p: the order on u' = lambda u (R(z) = e^z + O(z^{p+1})), for
    an explicit or diagonally implicit tableau. A condition holds when its defect is within tol times its scale,
    max(1, |b|^T |A|^{j-1} 1) (methods-check.py's: the sum of the absolute values of its terms, at least 1); j runs
    to jmax (default 2s + 2). Returns (p, limited): limited when the scan stopped because 1/(p+1)! is below 100 tol, the
    precision of the coefficients (lssp-17's 1/18! from R8P digits): p is then a lower bound."""
    s = len(b)
    jmax = 2 * s + 2 if jmax is None else jmax
    v, va = [mp.mpf(1)] * s, [mp.mpf(1)] * s
    p = 0
    for j in range(1, jmax + 1):
        g = mp.fsum(mp.mpf(b[i]) * v[i] for i in range(s))
        ga = mp.fsum(abs(mp.mpf(b[i])) * va[i] for i in range(s))
        target = mp.mpf(1) / mp.factorial(j)
        if target < 100 * tol * max(1, ga):
            return p, True
        if abs(g - target) > tol * max(1, ga):
            break
        p = j
        v = [mp.fsum(mp.mpf(a[i][k]) * v[k] for k in range(s)) for i in range(s)]
        va = [mp.fsum(abs(mp.mpf(a[i][k])) * va[k] for k in range(s)) for i in range(s)]
    return p, False


# ------------------------------------------------------------------------------------------------ controller stability
# Where the step is limited by stability, not accuracy, a controller and the solution form a coupled map (Hall 1985;
# Hall & Higham 1988; Hairer & Wanner II, IV.2): on u' = lambda u, with log|y_n| = u_n, log dt_n = v_n,
# u_{n+1} = u_n + log|R(z_n)| and the error log e_n = log|E(z_n)| + u_n + const, E = R - R-hat. SELAH's controller is
# Soderlind's filter dt_{n+1} = dt_n s e_n^{-b1/k} e_{n-1}^{-b2/k} e_{n-2}^{-b3/k} rho_{n-1}^{-a2} rho_{n-2}^{-a3},
# k = p-hat + 1 (docs/reference/step-control.md). Its fixed point has |R(z*)| = 1; linearised there, with
# a = d log|R| / d log dt and b = d log|E| / d log dt at z*, the map is the 6 x 6 matrix below, stable when its
# spectral radius is below 1.

CONTROLLERS = {'elementary': ((1.0, 0.0, 0.0), (0.0, 0.0)), 'pi': ((0.7, -0.4, 0.0), (0.0, 0.0)),
               'h211b': ((0.25, 0.25, 0.0), (0.25, 0.0)), 'pi42': ((0.6, -0.2, 0.0), (0.0, 0.0))}


def dlog_modulus(g, z):
    """d log|P(z dt)| / d log dt at z, P(z) = sum g_k z^k: Re(z P'(z) / P(z))."""
    p = sum(c * z ** k for k, c in enumerate(g))
    dp = sum(k * c * z ** k for k, c in enumerate(g))
    return float((dp / p).real)


def controller_matrix(a, b, k, beta, alpha):
    """The linearised map of (u_n, v_n, u_{n-1}, v_{n-1}, u_{n-2}, v_{n-2}) at the fixed point."""
    import numpy as np
    b1, b2, b3 = beta
    a2, a3 = alpha
    m = np.zeros((6, 6))
    m[0, 0], m[0, 1] = 1, a                           # u_{n+1} = u_n + a v_n
    m[1, 0], m[1, 1] = -b1 / k, 1 - b1 * b / k - a2   # v_{n+1}: the filter on e_n = u_n + b v_n, e_{n-1}, e_{n-2}
    m[1, 2], m[1, 3] = -b2 / k, -b2 * b / k + a2 - a3
    m[1, 4], m[1, 5] = -b3 / k, -b3 * b / k + a3
    m[2, 0] = m[3, 1] = m[4, 2] = m[5, 3] = 1
    return m


def spectral_radius(m) -> float:
    import numpy as np
    return float(max(abs(np.linalg.eigvals(m))))


def real_boundary(g) -> float:
    """The point where the stability interval on the negative real axis ends: the largest negative root of
    R(x) = 1 or R(x) = -1."""
    import numpy as np
    c = np.array(g[::-1], dtype=float)
    roots = []
    for sign in (1, -1):
        cc = c.copy()
        cc[-1] -= sign
        r = np.roots(cc)
        roots += [x.real for x in r if abs(x.imag) < 1e-9 and x.real < -1e-9]
    return max(roots)
