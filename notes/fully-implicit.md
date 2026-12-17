# Fully implicit Runge–Kutta schemes (#14, step 4.1: a design)

## The contract change

Gauss, Radau IIA and Lobatto IIIC schemes couple their $s$ stages: $Y_i = u^n + \Delta t\sum_j a_{ij}F(Y_j)$ for every
$i$ at once, an $sN$ system (per cell $sm$ unknowns for $m$ components, when $F$'s Jacobian is local or the caller's
solver handles the coupling across cells). SELAH's stage contract is sequential: stage $k$'s state is known before its
residual is asked, and a DIRK's implicit stage is one $m$-system per cell, solved by the caller or by fixed-point
stages. A fully implicit step needs instead an iteration window in which all $s$ stage states are visible and all
$s$ residuals are written each iteration:

- `begin_iteration(it)`: the stepper builds the $s$ states $Y_i = u^n + Z_i$ from the current iterate;
- `stage_state(i)`, `rhs_register(i)` for $i = 1..s$: the caller evaluates $F(Y_i)$ into each;
- `end_iteration(it)`: the stepper applies the Newton update (options below), or the caller writes its own
  ($Z$ visible as `stage_increment(i)`);
- `finish_step`: $u^{n+1} = u^n + Z_s$ for the stiffly accurate schemes (Radau IIA, Lobatto IIIC), else
  $u^n + \Delta t\sum_j b_j F(Y_j)$ with the derivatives recovered from the solve
  ($F(Y) = (A\otimes I)^{-1}Z/\Delta t$, the stiff-safe form of #13's D2).

Registers (field-sized): $Z$ ($s$), the residuals ($s$), the Newton increment ($s$, in place over the residuals in
option (b)): $3s$, 9 for Radau IIA(3), against $s + 2 = 5$ for a 3-stage DIRK. The Jacobian (per cell $m \times m$, or
the caller's operator) is the caller's.

## Three ways to solve it

The simplified Newton iteration with $J$ frozen at the step's start, for $Z_i = Y_i - u^n$:

- **(a) The coupled block.** $(I - \Delta t\,A\otimes J)\,\Delta Z = -Z + \Delta t\,(A\otimes I)F$: per cell a dense
  $sm \times sm$ system, which SELAH's `selah_kernel_newton_block` (#11) already solves for any block size.
- **(b) The transformed system** (Butcher 1976; Hairer & Wanner II, IV.8): $T^{-1}A^{-1}T$ is block diagonal (for
  Radau IIA(3) one real eigenvalue $\gamma$ and a pair $\alpha \pm i\beta$), so with $W = (T^{-1}\otimes I)Z$ the
  system splits into $(\gamma/\Delta t\,I - J)\Delta W_1 = r_1$ (real) and
  $((\alpha + i\beta)/\Delta t\,I - J)(\Delta W_2 + i\Delta W_3) = r_2 + ir_3$ (complex), $m \times m$ each, plus two
  fused passes per iteration for the transformations ($T$, $T^{-1}$, $\gamma$, $\alpha$, $\beta$ are constants of the
  scheme: typed, as D2 requires).
- **(c) The caller's solver**, as for DIRKs (`iterations=0`): the stepper exposes the $s$ states and increments, the
  caller iterates (Newton–Krylov across cells, a multigrid, its own block solve), and the stepper recovers the
  derivatives from $Z$.

No option needs a reduction inside SELAH: the convergence test is the caller's (a norm over its boxes and ranks), as
for `newton_solver` and `newton_krylov` (the library never sums over boxes).

## The prototype

`notes/fully-implicit-proto.F90` (no library: `gfortran -O2 notes/fully-implicit-proto.F90 -o
exe/fully-implicit-proto`) runs Radau IIA(3) by simplified Newton in both (a) and (b). $T$ and the eigenvalues come
from $A^{-1}$ at run time (its characteristic cubic; $\gamma = 3.637834$, $\alpha = 2.681083$, $\beta = 3.050430$, those
of Hairer's `radau5`); $T^{-1}A^{-1}T$ is block diagonal to $1.3\cdot10^{-15}$.

| Problem | Result |
|---|---|
| van der Pol, $\varepsilon = 10^{-6}$, $y(0) = (2, -2/3 + 10\varepsilon/81)$, $t \in [0, 1/2]$, 2 to 64 fixed steps, against 20480 steps | error on $y_1$ $1.4\cdot10^{-6}$ to $3.1\cdot10^{-14}$: orders 4.84, 4.98, 5.02, 5.03 (the differential variable keeps order $2s - 1 = 5$); on $y_2$ 4.76 down to 3.08 (the algebraic variable falls to the stage order 3) |
| Robertson to $t = 40$, 1002 steps growing from $10^{-6}$ by 1.05 to 0.05 | $y(40)$ within $1.6\cdot10^{-13}$ relative of Hairer & Wanner's reference; $\sum y_i - 1$ within $4.4\cdot10^{-16}$ |
| (a) against (b) | the same iterates to rounding: $6.7\cdot10^{-16}$ (van der Pol), $3.7\cdot10^{-16}$ relative (Robertson) |

The per-cell footprint on the A30's architecture (`notes/fully-implicit-ptx.F90`, one Newton solve per cell, compiled
with `nvfortran -acc -gpu=cc80,ptxinfo`; ptxas's figures are the compiled kernel's, the same on any sm_80 device):

| Components $m$ | (a) $sm \times sm$ block | (b) real + complex $m \times m$ |
|---|---|---|
| 2 | 96 registers, 336 B stack | 78 registers, no stack |
| 5 | 210 registers, 1920 B stack | 110 registers, 720 B stack |

With 65536 registers per SM, (a) at $m = 5$ leaves about 312 threads per SM (15 % occupancy), (b) about 595 (29 %);
the stack, thread-local memory, adds traffic in both at $m = 5$. (a) grows as $(sm)^2$, (b) as $3m^2$ ($m^2$ real and
$m^2$ complex).

## The typed transformations (#17, 2.1)

`notes/fully-implicit-check.py` generalizes the prototype's construction to every scheme of `FIRK_SCHEMES` and types
it: in 100 digits, from the tableau's exact coefficients, the characteristic polynomial of $A^{-1}$
(Faddeev–LeVerrier), its roots (one real $\gamma$ for three stages, one pair $\alpha \pm i\beta$, $\beta > 0$), and
$T = [v_\gamma, \operatorname{Re} v, \operatorname{Im} v]$ with each eigenvector's last entry 1, so that
$T^{-1}A^{-1}T = \Lambda = [\gamma;\ \alpha, \beta;\ -\beta, \alpha]$. It checks $\lVert T^{-1}A^{-1}T - \Lambda\rVert$ and
$\lVert TT^{-1} - I\rVert$ below $10^{-30}$, the same with every factor rounded to double precision below $10^{-15}$
relative (at most $1.7\cdot10^{-16}$), and Radau IIA(3)'s eigenvalues against the prototype's; `--module` writes
`src/lib/selah_schemes_firk_transform.F90`. With this $T$ the complex system's shift is $(\alpha - i\beta)/\Delta t$
(the prototype's `bet_sign`): for $X = \Delta W_a + i\Delta W_b$ the rows of $\Lambda$'s pair give
$((\alpha - i\beta)/\Delta t - J)X = r_a + ir_b$.

**Four stages (#19, 2.1).** For `gauss-4`, `radau-iia-4` and `lobatto-iiic-4` $A^{-1}$ has two complex pairs and no
real eigenvalue. The construction is general now: the real eigenvalue (odd $s$) first, then each pair ordered by
$\beta$ decreasing, $T = [v_\gamma, \operatorname{Re} v_1, \operatorname{Im} v_1, \operatorname{Re} v_2,
\operatorname{Im} v_2]$ restricted to what exists, each eigenvector a null vector of $A^{-1} - \lambda I$ from its first
$s - 1$ rows with the last entry 1 (the cross products of three stages give the same vectors: the $s \le 3$ values
typed before are unchanged to every digit). Two more checks: every eigenvalue again by mpmath's QR (`mp.eig`) within
$10^{-30}$, and the four-stage pairs against those #19's plan prints. The typed residuals stay below $3.1\cdot10^{-16}$;
$T$'s condition grows with $s$ (about 116 for `gauss-4`, 72 for `radau-iia-4`, 21 for `lobatto-iiic-4`).

## The measured verdict (#17, 2.2 and 2.4)

SELAH's solve keeps the transformed blocks in registers: on the A30 (CUDA 12.9, job 1373796) the per-cell kernel has
no stack frame at widths 1 to 5, for 62 to 186 registers, where the prototype's loop form had 720 B at $m = 5$ and the
real Newton block of the same widths had up to 240 B (0 B since it shares the unrolled elimination, 2026-12-17)
([Performance](../docs/reference/performance.md)). Per accuracy,
on two stiff problems of 1M cells with a local stiff part (job 1373832), `radau-iia-3` reaches $10^{-6}$ and $10^{-9}$
in 0.33 to 0.65 of the time of the best DIRK of #13 (`kc-esdirk-5`, `wso-744`); `gauss-3` is faster still on van der Pol
(order 6; started on the slow manifold, nothing fast to damp) and takes 36 times Radau IIA's time on the heat problem,
whose initial layer $R(-\infty) = -1$ leaves undamped. The
fully implicit route pays where the stiffness is local to a cell: the D7 = B decision of #14 holds on measurement.

**Four stages (#19, 2.4).** On the same two problems (job 1373972) the four-stage schemes pay from $10^{-9}$ on: a step
costs about 1.3 times a three-stage one, and orders 7 and 8 need fewer: `radau-iia-4` takes 0.48 and 0.26 of
`radau-iia-3`'s time on the heat problem at $10^{-9}$ and $10^{-12}$ (0.29 of the best DIRK's at $10^{-12}$), `gauss-4`
reaches $10^{-12}$ on van der Pol in 3 steps (0.62 of `gauss-3`'s time). At $10^{-6}$ the three-stage schemes stay 27
to 32 % ahead. With the footprint of 2.2 (no frame at widths 1 to 5), the second complex block is affordable on the
device; the case for more stages (#19's D1 B) is a tighter tolerance still, against registers that are nearly spent at
width 5 (244 of 255).

## Options for the owner (D row of G4)

- **A** The iteration-window contract with (c) only: the caller solves, the stepper builds the states and recovers
  the derivatives. Smallest library change; every solver the caller already has applies.
- **B** A and (b) as SELAH's own per-cell solve (a complex block kernel next to `selah_kernel_newton_block`, the
  transformation passes, typed $T$ for Radau IIA(3), Radau IIA(5), Gauss, Lobatto IIIC), for local stiffness
  (chemistry, relaxation): half (a)'s registers at $m = 5$.
- **C** A and (a) through the existing block kernel: no new kernel, but $(sm)^2$ per cell: 210 registers at $m = 5$.
- **D** Defer: a DIRK of weak stage order (`wso-*`, #13) avoids order reduction with $s$ sequential $m$-systems per
  step, cheaper than one $sm$-system; a fully implicit scheme pays off when B-stability (Gauss, Radau IIA) or order
  $2s - 1$ on a differential variable (5 with 3 stages, against the DIRKs' $s$ or less) is what the problem needs.

Recommended: **B**, with (c) always allowed: the transformed system is what production Radau codes do, the prototype
shows it reproduces (a) to rounding at half the footprint, and the contract change (the iteration window) is needed by
every option.
