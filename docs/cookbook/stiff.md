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

## Newton–Krylov, matrix-free

Far beyond the explicit bound a coupled stiff term needs Newton's method on the whole field. `newton_krylov` solves
Newton's step $J\delta = -F$, $F(U) = U - E - \gamma R(U)$, by restarted GMRES (Saad & Schultz 1986), each
product $Jz = z - \gamma\,(R(U + \varepsilon z) - R(U))/\varepsilon$ one residual of yours (Knoll & Keyes 2004):
no Jacobian, no matrix. Each GMRES cycle (at most $m$ = `NK_MAX_RESTART` = 16 iterations) is one Newton step, and a
cycle stops early when its residual estimate falls below `forcing` (default $10^{-4}$) times $\lVert F\rVert$. The
same heat equation at 100 times forward Euler's bound:

<<< @/examples/snippets/cookbook_stiff-krylov.F90{fortran}

<<< @/examples/output/stiff-krylov.txt{text}

- **The requests.** The solver asks; you answer, then `advance(bx)`. `NK_RESIDUAL`: $R$ at `state_view()` into
  `residual_view()` (the stage state and its register for $F$, or the perturbed state $U + \varepsilon z$ and the
  solver's own register). `NK_REDUCE`: sum `sums(1:nsums)` over your boxes and ranks. `NK_PRECONDITION`:
  `precondition_out()` $= M^{-1}$ `precondition_in()` for a right preconditioner of yours
  (`initialize(preconditioned=.true.)`; its vector's norm costs one more reduction per iteration). `NK_DONE`:
  $\lVert F\rVert \le$ `atol` + `rtol` $\lVert U\rVert$; the stage state is $U$ and its register $R(U)$.
- **One reduction per Krylov iteration.** Classical Gram–Schmidt fuses the $j + 1$ inner products of the new vector
  with the basis and its own norm into one reduction; the new vector's norm then follows from Pythagoras. Where the
  new vector keeps less than a tenth of its norm, Pythagoras loses two digits, and a second pass (one more reduction)
  reorthogonalises it: 2 iterations in 816 in `selah_test_newton_krylov`; above, the reductions less the Krylov
  iterations.
- **The memory.** $m + 4$ registers of the field's size: the basis, the preconditioned vector, the perturbed state
  and its residual. A Krylov iteration streams the residual's inputs, $2 + j$ registers for the inner products and
  $j + 1$ for the orthogonalisation.
- **Its accuracy.** `selah_test_newton_krylov`: the 2-D heat equation, $64^2$ cells, `bdf-2` at 100 times the
  explicit bound, 5 steps: within $6\cdot 10^{-13}$ of a dense direct solve (numpy's LU of the $4096 \times 4096$
  system, `notes/heat-bdf2-reference.py`), unpreconditioned and with a Jacobi preconditioner of the caller's.

## In the Nordsieck form

The Nordsieck form's BDF (`nordsieck_stepper`, `NORDSIECK_BDF`: [Schemes](/reference/schemes#the-nordsieck-form))
has the same implicit stage, $y = E + \gamma R(y)$, from its stage 2: `stage_gamma(2)` is $l_0$, `explicit_part()` is
$E$, and any of the solvers above takes it, with the step and order free to change between steps. Mind the order on
oscillatory stiff modes: the BDF of orders 3 to 5 are A($\alpha$)-stable only, $\alpha$ = 86.03°, 73.35°, 51.84° (the
multistep `bdf-6`: 17.84°, [Schemes](/reference/schemes#the-implicit-multistep-schemes)): an eigenvalue at an angle of
more than $\alpha$ from the negative real axis needs a lower order (2 or 1: A-stable).
`selah_test_newton_krylov` runs the heat equation above by its BDF of order 2 and `newton_krylov`: the same discrete
solution as the stepper's `bdf-2`, within $8\cdot 10^{-14}$ of the dense direct solve.

## A DIRK step

The diagonally implicit Runge–Kutta schemes take the same solvers, one implicit stage at a time
([Stepper: implicit Runge–Kutta stages](/reference/stepper#implicit-runge–kutta-stages)). With `iterations=0` every
implicit stage is yours to solve in place: `stage_state()` holds $E_i$ as the first guess, `explicit_part()` the same
$E_i$, `stage_gamma(k)` is $a_{ii}$; you write the solution and no residual, and the stepper recovers the stage's
derivative from it. Robertson's kinetics again, by `alexander-3` (L-stable, third order), on the same steps:

<<< @/examples/snippets/cookbook_stiff-dirk.F90{fortran}

<<< @/examples/output/stiff-dirk.txt{text}

- **A third-order scheme at the same steps.** Its error constant, not its order, does the work on this stiff problem
  (stiffly, `alexander-3` is first order: [P7](/verification/properties/order-reduction)). $y_1(40) = 0.71576$, against 0.7158 (Hairer & Wanner's reference); backward
  Euler gave 0.7295 above. Three solves per step instead of one.
- **No residual after the solve.** `stage_needs_residual(k)` is false on an implicit stage: the stepper takes
  $K_i = (Y_i - E_i)/(\Delta t\,a_{ii})$, which satisfies the stage equation the solver met. Evaluating the residual at
  the solved stage instead would multiply the solve's error by the stiffness ([A11](/verification/accuracy/dirk#results)).
- **An explicit row** ($a_{ii} = 0$, the first stage of `trapezoid`) is an ordinary stage: its residual is written.
- **Without a solver**, the default `iterations` makes $p$ fixed-point stages per implicit row: a non-stiff default,
  as the implicit multistep schemes' (they converge where $\lvert\Delta t\,a_{ii}\lambda\rvert < 1$).

## A fully implicit step

Gauss, Radau IIA and Lobatto IIIC couple their stages: the $s$ stages are one system, solved together
([Stepper: fully implicit stages](/reference/stepper#fully-implicit-stages), #17). In `FORM_FULLY_IMPLICIT` you iterate
it in windows: `begin_iteration` builds every $Y_i = q + Z_i$, you write each $R(Y_i)$ and update every $Z_i$ through
`stage_increment(i)`, `end_iteration` closes the window. Robertson's kinetics again, by `radau-iia-3` (order 5,
L-stable, stiffly accurate), the simplified Newton iteration on the $3 \times 3$ block of the stages per cell, each block
$I - \Delta t\,a_{ij} J$ with $J$ frozen at $q^n$:

<<< @/examples/snippets/cookbook_stiff-firk.F90{fortran}

<<< @/examples/output/stiff-firk.txt{text}

- **The order holds on the differential variable.** $y(40) = (0.715827, 9.18553\cdot10^{-6}, 0.284164)$: Hairer &
  Wanner's reference to the six digits printed, on the steps where `alexander-3` gives 0.71576. One coupled solve
  of $3m$ unknowns per cell and iteration, against `alexander-3`'s three solves of $m$.
- **The update needs no residual.** `finish_step` adds $\sum_i d_i Z_i$, $d = A^{-T}b$, to $q$: here $Z_3$ itself
  (Radau IIA is stiffly accurate); no residual is multiplied by $\Delta t$.
- **Simplified Newton.** $J$ frozen for the step costs more iterations (up to 9 here, against 4 for the DIRK's exact
  Newton at every stage) and no Jacobian per iteration; the block of $sm$ unknowns grows as $(sm)^2$, which is why
  SELAH's own per-cell solve, below, transforms it into one real and one complex $m \times m$ block.

### SELAH's solve

When the stiff part couples only the components of a cell, as here, SELAH solves the stages for you (#17, 2.2): with
`iterations=m` you write the block $J$ once per step and the residuals in each window, and `solve_iteration` makes the
simplified Newton step per cell through the scheme's typed transformation $T^{-1}A^{-1}T$ (one real and one complex
$3 \times 3$ solve for `radau-iia-3`, [Stepper: fully implicit stages](/reference/stepper#fully-implicit-stages)). Its
`dmax` is the box's largest scaled correction, reduced by you:

<<< @/examples/snippets/cookbook_stiff-firk-selah.F90{fortran}

<<< @/examples/output/stiff-firk-selah.txt{text}

- **The same steps, the same answer.** The iterates are the coupled block's to rounding ([A14](/verification/accuracy/firk)):
  the windows per step and $y(40)$ match the recipe above.
- **At most `m` windows.** A step that has not converged by then stops the program: reject it and retry with a
  smaller $\Delta t$ in a production loop, or raise `m`.

A stiff term next to a non-stiff one, each with its own treatment, is an IMEX problem: the IMEX pairs and the IMEX
multistep schemes ([IMEX pairs](/cookbook/imex), [SBDF and CNAB](/cookbook/imex#imex-multistep)) solve only the stiff
part, with the solvers below.

### Which DIRK for a stiff problem

| You need | Schemes | Why |
|---|---|---|
| the order, whatever the stiffness | `wso-433`, `wso-744`, `wso-1255` | weak stage order equal to the order: no order reduction ([P7](/verification/properties/order-reduction)); `wso-643`, order 4 with weak stage order 3, keeps 3 |
| an error estimate for an adaptive step | `kc-esdirk-3`, `kc-esdirk-4`, `kc-esdirk-5`, `kc-esdirk-437`, `kc-esdirk-548`; `hw-sdirk-43`, `kc-sdirk-43` | the ESDIRKs have stage order 2: about order 2 when stiff, with errors far below the SDIRKs' |
| the fewest solves | `alexander-2`, `alexander-3`, `backward-euler` | L-stable, stiffly accurate; order 1 when stiff |
| no damping of resolved waves | `gauss-1`, `trapezoid` | $\lvert R(i y)\rvert = 1$; $R(-\infty) = -1$: stiff modes are not damped |

## Which solver

| The stiff term | Solver | Per iteration |
|---|---|---|
| couples the components of a cell only, Jacobian at hand | `newton_solver`, `NEWTON_BLOCK` | one residual, your blocks, an LU per cell |
| each component on its own | `newton_solver`, `NEWTON_DIAGONAL` | two residuals |
| couples the cells, moderately stiff ($\gamma\lambda$ up to tens) | `anderson_mixing` | one residual, one reduction |
| couples the cells, far beyond the explicit bound | `newton_krylov` | one residual, one reduction |

