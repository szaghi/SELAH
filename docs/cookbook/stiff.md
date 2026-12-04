---
title: Stiff terms
---

# Stiff terms

The implicit multistep schemes (`am-k`, `bdf-k`) advance $U^{n+1} = E + \gamma R(U^{n+1})$, $\gamma = \Delta t\,
b_0$. Their own fixed-point iterations converge only where $\lvert\gamma\lambda\rvert < 1$ for the eigenvalues
$\lambda$ of the residual's Jacobian ([Fixed-point stages](/reference/stepper#fixed-point-stages)). A stiff term
is past that bound by construction. With `iterations=2`, stage 2 is the scheme's only implicit stage: you solve
$U = E + \gamma R(U)$ in it, write the solution into the stage state, and evaluate the residual there; the
stepper's update $E + \gamma R(U)$ returns $U$ to your solver's tolerance. SELAH gives that stage solvers: the
stage contract is unchanged, and each solver is an object you drive inside the stage
(decision D1 of [#11](https://github.com/szaghi/SELAH/issues/11)).

## Newton, cell by cell

A relaxation, a chemical source or a collision term couples the components of one cell only: the Jacobian of $R$
is block-diagonal, one $n_v \times n_v$ block per cell. `newton_solver` makes the Newton step
$U \leftarrow U - (I - \gamma J)^{-1}(U - E - \gamma R(U))$ as a small dense solve per cell (Gaussian elimination
with partial pivoting, up to `NEWTON_MAX_BLOCK` = 16 components), on the device in a device build, with no linear
solver across cells and no reduction but the convergence test. Robertson's kinetics, the classic stiff
system, by `bdf-1` (backward Euler), the step growing from $10^{-5}$ to $t = 40$:

<<< @/examples/snippets/cookbook_stiff-newton.F90{fortran}

<<< @/examples/output/stiff-newton.txt{text}

- **The Jacobian.** `NEWTON_BLOCK`: you write `jac(cell, v, w)` $= \partial R_v / \partial y_w$, an array shaped
  like the field with one more dimension of the components, as the stepper's registers are. `NEWTON_DIAGONAL`: when
  each component depends on itself only, `perturb(bx, y, yp)` writes $y + h$, $h = \sqrt{\varepsilon}\max(\lvert y
  \rvert, \text{scale})$, you evaluate $R$ there too, and `update` takes $\partial R_v / \partial y_v$ from the
  difference quotient: two residuals per iteration, no Jacobian to write.
- **The convergence test.** `update` returns its box's largest $\lvert\delta\rvert / (\text{atol} + \text{rtol}\,
  \lvert y\rvert)$. With several boxes or ranks you reduce it (a maximum) before `converged(dmax)`, which is
  `dmax <= 1` and stops the run after `max_iterations`.
- **The first guess** is yours: $U^n$ above. The stepper's own first iterate, $E + \gamma R(U^n)$, is far from the
  solution of a stiff cell.
- **The stage's residual.** After the last update, evaluate $R$ once more at the solution: the stepper's update
  reads it. Newton's iterations cost one residual each (two in the diagonal form), plus that one.
- **Its accuracy.** `selah_test_newton`: `bdf-2` on a 3-component relaxation with $\lambda\Delta t$ from 1 to
  $10^4$ gives the closed-form BDF step within $10^{-12}$ in at most 2 iterations (4 with a cubic coupling), both
  layouts; the diagonal form on Prothero–Robinson at $\lambda\Delta t = 100$ the trapezoid's closed form, 2
  iterations. What is left is the update's own rounding, $\gamma\lambda\varepsilon$: $E + \gamma R(U)$ cancels
  two terms of size $\gamma\lambda\lvert U\rvert$.
- **Backward Euler is first order.** $y_1(40) = 0.7295$ above against 0.7158 (Hairer & Wanner's reference): the
  steps near $t = 40$ are 13 long. `bdf-2` and up keep a history: write its levels and call `resume_history(dt)`
  before the first step ([The history](/reference/stepper#the-history)), as `selah_test_newton` does.

## The diagonal form

When each component's term depends on itself only (a radiative cooling, a pointwise decay), `NEWTON_DIAGONAL` takes
$\partial R_v / \partial y_v$ from one more residual per iteration, at the state `perturb` writes, and you write no
Jacobian. Radiative cooling, $u' = -s(u^4 - 1)$, from $u$ = 2 to 16, $s\,\Delta t\,4u^3$ up to $1.6\cdot 10^5$:

<<< @/examples/snippets/cookbook_stiff-diagonal.F90{fortran}

<<< @/examples/output/stiff-newton-diagonal.txt{text}

The first step starts Newton from $U^n$ = 16 for a solution near 1.25: far from the root each Newton step on $u^4$
shrinks the iterate by about a quarter (its tangent's zero), and only near it does the convergence turn quadratic, so
14 iterations. The later steps start close and take 3 to 6.

## Anderson's acceleration, no Jacobian

When the stiff part couples the cells and you have no Jacobian, `anderson_mixing` accelerates the stage's own
iteration $U \leftarrow G(U) = E + \gamma R(U)$ (Anderson 1965; Walker & Ni 2011): each iterate is $G$ of the
last one minus a combination of the last $m$ differences of $G$, with the coefficients that make the same
combination of the last $m$ differences of the residual $G(U) - U$ closest to the residual itself. On a linear residual it is GMRES in disguise, so it converges where
the plain iteration diverges. The 1-D heat equation at 10 times forward Euler's bound ($\gamma\lambda_{max} = 20$):

<<< @/examples/snippets/cookbook_stiff-anderson.F90{fortran}

<<< @/examples/output/stiff-anderson.txt{text}

- **The loop.** With the stage state $x$ and $R(x)$ in the stage's register, `residual` makes $G(x)$, the residual
  $f = G(x) - x$ and the newest differences, and returns `sums_size()` partial sums (the norms and the inner
  products of the differences); you sum them over your boxes and ranks, one reduction per iteration, and
  `converged(sums)` is $\lVert f\rVert \le$ `atol` + `rtol` $\lVert G(x)\rVert$. Otherwise `mix` writes the next
  iterate into the stage state, from the least-squares solve on the host (the $m \times m$ normal equations).
- **The stage's residual** is already there when it converges: $R(x)$ of the last iterate, and the stepper's
  update $E + \gamma R(x)$ is $G(x)$, one more plain iteration.
- **The depth** must cover the spectrum. Depth 4 diverges on this problem (32 modes, $\gamma\lambda$ up to 20):
  Anderson converges for a contractive map, and beyond it only as a Krylov method with memory enough. 8 to 16 here;
  `ANDERSON_MAX_DEPTH` is 16, at $2m + 2$ registers of the field's size.
- **Its accuracy.** `selah_test_fixed_point`: `am-1` at $\gamma\lambda$ = -2, -5, -20 (the plain iteration
  diverges) and a spectrum from -0.5 to -20 give the implicit step within $10^{-12}$ in 3 to 11 residuals; at
  $\gamma\lambda$ = -0.5 and -0.9 3 residuals against the plain iteration's 45 and 318.

