---
title: Magnus schemes
---

# Magnus schemes

A linear system whose operator changes in time, $y' = A(t)\,y$ (a driven quantum system, a rotation at a varying
rate, a wave operator with time-dependent coefficients), has an exact flow that is a product of exponentials. A
commutator-free Magnus scheme keeps that structure: a step is

$$y^{n+1} = e^{B_J} \cdots e^{B_1}\, y^n,\qquad B_j = h \sum_{k=1}^{K} a_{jk}\, A(t^n + c_k h),$$

$K$ evaluations of $A$ at the Gauss nodes of the step and $J$ exponentials, $B_1$ first. When $A$ is skew-symmetric
(the real form of a Schrödinger equation, a rotation) each $e^{B_j}$ is orthogonal: the norm is kept, where a
Runge–Kutta polynomial lets it drift. The schemes, their sources and costs:
[Schemes](/reference/schemes#commutator-free-magnus-schemes); the contract:
[Stepper: exponential stages](/reference/stepper#exponential-stages-the-magnus-form).

`magnus_stepper` (`selah_magnus`) is driven by requests: after `begin_step(bx, h, q)`, while `request()` is not
`MAGNUS_DONE`, you answer it and call `advance(bx)`. With the dense action (`MAGNUS_DENSE`: $A$ couples the components
of a cell only, a block of up to `MAGNUS_MAX_BLOCK` = 16), the requests are $K$ times `MAGNUS_NODE`: write
$A(t^n + c_k h)$, $c_k$ = `node_time(node())`, into `block_register()`, `blk(cell, v, w)` $= A_{vw}$. After the last
node, `advance` makes and applies every exponential of every cell in one kernel.

## A driven two-level system

$i\psi' = H(t)\psi$, $H = \tfrac{\omega_0}{2}\sigma_z + F\cos(\omega_0 t)\,\sigma_x$ (a resonant drive), in real form:
$\psi = u + iv$, $y = (u, v)$, $u' = Hv$, $v' = -Hu$, the block $\begin{pmatrix} 0 & H \\ -H & 0 \end{pmatrix}$ in
each cell:

<<< @/examples/snippets/cookbook_magnus-run.F90{fortran}

Each scheme at 40 and 80 steps over $t \in [0, 10]$, against `cf4-3opt` at 5120:

<<< @/examples/snippets/cookbook_magnus-two-level.F90{fortran}

<<< @/examples/output/magnus-two-level.txt{text}

The error falls 16 times per halving at order 4, 64 at order 6 and 3 at order 8 from 40 to 80 steps: there `cf8-11`
reaches the floor of its 880 exponentials, $2\cdot 10^{-13}$, each approximant within the unit roundoff of the exact
exponential (the degree from the norm, #12; degree 8 everywhere had stayed near $10^{-19}$ on these small blocks and
reached $5\cdot 10^{-14}$). `cf4-3opt` and `cf4-4` are 30 to 40 times more accurate than `cf4-2` for one or two
more exponentials. `cf4-4`'s exponentials all
advance forward in time ($a_j > 0$, Blanes, Casas & Thalhammer 2017): the one for a dissipative operator; the schemes
of order 6 and 8 each have one running backwards, harmless here, where $A$ is skew-symmetric.

![The largest error of every Magnus scheme and of ADAM's CFM-4 against the steps, on both systems](/verification/magnus-orders.png)

*Every scheme at its order on two systems whose operators do not commute ([A10](/verification/accuracy/magnus)).*

## The norm against a Runge–Kutta scheme

$10^4$ steps of 0.05, `cf4-2` and `rk4` through the stepper, the residual $R = A(t)\,y$:

<<< @/examples/snippets/cookbook_magnus-norm.F90{fortran}

<<< @/examples/output/magnus-norm.txt{text}

The dense action computes each exponential by the diagonal Padé approximant of degree 3, 5, 7 or 9, the smallest whose
backward-error threshold $\theta_m$ (Higham 2005) holds the block's norm, then degree 9 with scaling and squaring
(#12, `notes/magnus-expm.md`). A short step's small blocks take degree 3: two matrix products instead of the five of
degree 9. Every degree is orthogonal for a skew-symmetric block: the probability is kept to rounding ($2.1\cdot 10^{-14}$ after $10^4$
steps), where `rk4`'s drifts by $1.5\cdot 10^{-7}$ ([A10](/verification/accuracy/magnus): within 2.5 ε per step for
every scheme).

## A coupled operator: the Krylov action

When $A(t)$ couples the cells (a derivative, a Laplacian), `MAGNUS_KRYLOV` builds each exponential's action in a
Krylov space: `MAGNUS_APPLY` asks you to apply $\sum_k a_{jk} A(t^n + c_k h)$, $a_{jk}$ = `weight(exponential(), k)`,
to `apply_in()` into `apply_out()` (your halo exchange first), and `MAGNUS_REDUCE` to sum `sums(1:nsums)` over your
boxes and ranks: one reduction per Krylov iteration, the inner products fused, one more per step for $\lVert q\rVert$.
Here $u_t = -c(t)\,u_x$ on 64 periodic cells by GIDEON's centred difference, a skew-symmetric operator
(`skew=.true.` keeps the norm exactly), 20 steps to $t = 1$, against the exact semi-discrete solution of one Fourier
mode:

<<< @/examples/snippets/cookbook_magnus-krylov.F90{fortran}

<<< @/examples/output/magnus-krylov.txt{text}

The operators at different times commute here ($A(t) = c(t)\,A_0$), so a step is the exact semi-discrete flow up to
the Gauss quadrature of $\int c$ over it; over a whole period of $c$ the quadrature errors of the steps cancel (each
is the same factor times $e^{2\pi i t^n}$, and these sum to zero), so at $t = 1$ the error left is the Krylov action's
own, within its tolerance of 1000 ε per unit step. The cost is in the reductions: `cf8-11`'s 11 exponentials make 60 a step where `cf4-2` makes 10 ([Stepper:
exponential stages](/reference/stepper#exponential-stages-the-magnus-form)).

## An exponential of your own

With `MAGNUS_CALLER` SELAH gives the nodes, the weights and the order; you apply each exponential: `MAGNUS_ACTION`,
$J$ times, asks for `q` $\leftarrow e^{h \sum_k a_{jk} A_k}$ `q` with $a_{jk}$ = `weight(exponential(), k)`. Here a
rotation at the rate $1 + t^2$, each exponential a rotation in closed form:

<<< @/examples/snippets/cookbook_magnus-caller.F90{fortran}

<<< @/examples/output/magnus-caller.txt{text}

The rotation's matrices commute, so the step is the rotation by the Gauss quadrature of the angle, exact for the
quadratic rate: the error is the rounding's. ADAM's CFM-4 was this contract with each exponential replaced by a
forward-Euler step; that made it a Runge–Kutta method of order 2 ([A10](/verification/accuracy/magnus)).
