---
title: IMEX pairs
---

# IMEX pairs

A semi-discretisation often has two terms of very different stiffness: transport, whose step is bounded by a CFL
number, and diffusion, a reaction or a relaxation, stiff far below that step. An implicit–explicit (IMEX) pair takes
the first explicitly and the second implicitly, on the same stages:
$y' = R^{\mathrm E}(t, y) + R^{\mathrm I}(t, y)$. Each stage solves only for the stiff term, and the explicit term is
evaluated at the solved stage. The pairs, their sources and properties:
[Schemes](/reference/schemes#imex-schemes); the contract: [Stepper: IMEX stages](/reference/stepper#imex-stages).

Per stage you write two residuals: $R^{\mathrm E}$ into `rhs_register()`, $R^{\mathrm I}$ into
`rhs_implicit_register()`. With `iterations=0` every implicit stage is yours to solve, as a
[DIRK's](/cookbook/stiff#a-dirk-step): $U = E + \gamma R^{\mathrm I}(U)$, $\gamma = \Delta t$ `stage_gamma(k)`,
$E$ = `explicit_part()`, the solution written into `stage_state()`. `stage_needs_residual(k)` says whether
$R^{\mathrm I}$ is to be written (not after your solve: the stepper recovers it), `stage_needs_explicit_residual(k)`
whether $R^{\mathrm E}$ is. Evaluate each term at its own time: `stage_time(k)` for $R^{\mathrm E}$,
`stage_time_implicit(k)` for $R^{\mathrm I}$.

## A stiff relaxation

$y' = \cos t - (y - \sin t)/\varepsilon$ in each cell, $\varepsilon = 10^{-6}$, from $y(0) = 0$: the solution is
$\sin t$. The forcing is the explicit term, the relaxation the implicit one, whose stage equation is linear and solved
in closed form. An explicit scheme needs $\Delta t < 2\varepsilon$; the pairs take $\Delta t = 1/10$ to $1/40$,
$10^5$ times more:

<<< @/examples/snippets/cookbook_imex-relaxation.F90{fortran}

<<< @/examples/output/imex-relaxation.txt{text}

- **Stable at $\Delta t/\varepsilon = 10^5$.** The stiff term never enters an explicit stage.
- **The relaxed limit decides the error, not the order.** As $\varepsilon \to 0$ the exact solution sits on
  $y = \sin t$; `ars-111` and `ars-222` land on it at the end of every step, to $O(\varepsilon\,\Delta t)$, because the step's
  result is their last stage in both tableaux (their $R(z^{\mathrm E}, -\infty) = 0$ in the
  [table](/reference/schemes#imex-schemes)). `ars-343` is third order on a non-stiff problem, but its explicit weights
  are not its explicit tableau's last row: the explicit term pulls the step off the equilibrium, and it falls to second
  order with errors $4\cdot10^4$ times larger. For a stiff relaxation choose a pair that damps the stiff mode whatever
  the explicit term does: `ars-111`, `ars-222`, `ars-443`, the `kc-ark-*`, the `pr-*`, `cb-2`, `cb-3c`, `cb-3d`, `cb-3e`,
  `cb-3f` and `cb-4`. A 0 in that table's last column alone is not enough: `ars-122`, `ars-233` and `cb-3a` reach it
  at $\lambda_{\mathrm E}\Delta t = -1$ only ([the note below the table](/reference/schemes#imex-schemes)).
- **Your solver for a nonlinear term.** Here the stage equation is solved in closed form; for a nonlinear $R^{\mathrm I}$,
  drive `newton_solver`, `anderson_mixing` or `newton_krylov` on it as for a DIRK ([Stiff terms](/cookbook/stiff)),
  with the residual written into `rhs_implicit_register()`.
- **Without a solver**, the default `iterations` makes $p$ fixed-point stages per implicit row, each taking
  $R^{\mathrm I}$, the last also $R^{\mathrm E}$: a non-stiff default.
- **Low storage.** A pair of low-storage depth 2 or 3 (`cb-*`, `cn-rkw3`, and the small `ars-*` and `pr-*` pairs) runs
  the same loop in `FORM_IMEX_LOW_STORAGE`: 4 or 6 registers instead of $2s + 2$, the same steps to rounding
  ([Forms](/reference/stepper#forms)).

## The stage table

What each stage of a pair asks, in both modes, for `ars-222`: the times of its two residuals, their weights (the ones
a flux register refluxes with, [AMR](/cookbook/amr)), $a^{\mathrm I}_{ii}$, and what you write. With your solver an
implicit stage is solved, then takes $R^{\mathrm E}$ at the solution; with fixed-point stages each iteration takes
$R^{\mathrm I}$, the last also $R^{\mathrm E}$, and only the last carries the row's weights:

<<< @/examples/snippets/cookbook_imex-stages.F90{fortran}

<<< @/examples/output/imex-stages.txt{text}

`ars-222`'s weights differ ($b^{\mathrm E} = (\delta, 1 - \delta, 0)$, $b^{\mathrm I} = (0, 1 - \gamma, \gamma)$): a
flux register keeps two weights per stage, `stage_weight(k)` for the explicit fluxes and `stage_weight_implicit(k)`
for the implicit ones. In a pair that shares its weights (`ars-232`, `ars-343`, the Kennedy–Carpenter pairs) they are
equal.

## IMEX multistep schemes {#imex-multistep}

The same relaxation by the IMEX linear multistep schemes of Ascher, Ruuth and Wetton (1995): one implicit stage per
step, $U = E + \gamma R^{\mathrm I}(U)$ with $E$ built from the history ([Schemes](/reference/schemes#imex-multistep)).
The loop is the pairs' with one guard: stage 1's state is $q$ itself (`stage_state_is_q`), and only a stage with
$\gamma > 0$ is solved. Their start-up steps are an IMEX pair's (`imex_lmm_starter`), driven through the same loop:

<<< @/examples/snippets/cookbook_imex-multistep.F90{fortran}

<<< @/examples/output/imex-multistep.txt{text}

- **One solve per step**, against a pair's two or three: SBDF-$k$ is the BDF of order $k$ on $R^{\mathrm I}$ and the
  extrapolation of order $k$ on $R^{\mathrm E}$, L-stable on the stiff part, so it lands on the relaxed solution.
- **The history.** `imex_lmm_history` gives the levels kept between steps (`history_levels()`, for a checkpoint): the
  solution levels, the explicit residuals, and the implicit ones for CNAB, MCNAB and CNLF, which read $R^{\mathrm I}$
  of past steps. The registers count the start-up pair's: SBDF-4 takes 20, 8 of them `ars-343`'s.
- **CNAB keeps a stiff layer.** Its implicit part is the trapezoidal rule, $|R(-\infty)| = 1$: a perturbation off the
  slow manifold is not damped. Here none arises, since the L-stable start-up lands each step on it; from a history
  that carries one, SBDF damps it to $10^{-9}$ in 20 steps and CNAB keeps it ([A12](/verification/accuracy/imex#imex-multistep-schemes-14)).

