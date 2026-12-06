---
title: C6 Mutation testing
icon: selah
---

# C6 Mutation testing

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| C6 | Contracts | C | CPU (gfortran 16.2, `tests-gnu`) | no | `scripts/mutation_test.py` |

## Case and scope

A test suite can pass because the code is right, or because the tests cannot see the defect. Mutation testing asks the
second question directly. It plants one defect at a time in a scratch copy of the tree, rebuilds, runs the whole suite,
and the defect (the *mutant*) is *killed* when at least one program fails. A surviving mutant is a defect the suite is
blind to.

## Setup

| Mutant | What it changes |
|---|---|
| ssp22-weight, ssp33-weight, rk4-weight | a Butcher weight in the fifth digit |
| ssp54-shu-osher-beta, ssp104-alpha | a Shu–Osher coefficient (converted at run time) |
| ssp33-two-register-c | a two-register coefficient |
| lsrk33-A, lsrk54-B | a 2N coefficient (lsrk54-B in the 13th digit) |
| yoshida-w1, blanes-moan-s6-a1 | a splitting coefficient |
| ssp-coefficient-max | the SSP coefficient as the maximum instead of the minimum ratio |
| axpy-sign, lincomb-beta, stage-state-dt, step-update-dq-zero, shu-osher-2r-swap | a kernel body |
| williamson-a0-reads | the 2N stage with $A = 0$ reads its register again |
| mask-sign | the mask's sign convention inverted in one kernel |
| box-ghost-bound | the box's allocation lower bound off by one |
| stage-state-copy-n1 | the copy shortcut taken for one register instead of none |
| registers-butcher | one register too few for the Butcher form |
| rhs-slot | the residual register is the stage state's |
| stage-weight-c | `stage_weight` returns $c_k$ instead of $b_k$ |
| ketcheson-euler-step, ketcheson-combination | Ketcheson's recipe: the Euler step, the mid-step combination |
| stages-on-q-all | every stage treated as evaluated on q |
| two-register-no-qn | the two-register form forgets to keep $q^n$ |
| splitting-subflow | the splitting sub-flow scaled by 1.0001 |
| *the code v0.3.0 added* | |
| leapfrog-raw-alpha | `leapfrog-raw`'s filter share $\alpha$ in the fourth digit |
| leapfrog-filter-half-nu | the filter's displacement with $\nu$ instead of $\nu/2$ |
| leapfrog-unfiltered-history | the unfiltered step keeps $U^{n+1}$ as the history instead of $U^n$ |
| leapfrog-startup-no-un | the start-up forgets to keep $u^n$ |
| leapfrog-dt-check-shrink | the `dt` check stops only on a larger step, not on a smaller one |
| boris-rotation-sign, boris-rel-rotation-sign, vay-rotation-sign, higuera-cary-rotation-sign | each pusher turns the wrong way ($\tau \to -\tau$) |
| boris-half-step, boris-rel-half-step, vay-half-step, higuera-cary-half-step | each pusher's half step $q\,\Delta t/(2m)$ a full one |
| decay-phi1 | `decay=`'s $\varphi_1$ without its factor $e^{z/2}$, in the step |
| decay-stage-exponent | `decay=`'s stage state decays over the step, not over $c_k\,\Delta t$ |
| stage-current-divisor | `stage_current` not divided by $a_{k+1,k}$ |
| lookahead-row | `lookahead(k)` with row $k$ of $A$ instead of row $k+1$ |
| companion-filter | `initialize_companion` does not copy the leapfrog field's filter |
| companion-stages-on-q | `initialize_companion` does not copy the stages on q |
| strang-half | Strang's half step in the fourth digit |
| additive-substep-time | the additive splitting's clock counts the other operator's substeps |
| masked-q-fill | with `masked_q`, the masked cells of the stage state are not filled with $q^n$ |
| euler-fraction-min | `stage_euler_fraction` the minimum ratio instead of the maximum |
| *#10's phase 4: the implicit multistep schemes* | |
| am1-weight, bdf2-beta | an Adams–Moulton weight, a BDF weight in the fourth digit |
| abm-predictor-steps | `abm-<k>` predicted by `ab-<k-1>` instead of `ab-<k>` |
| bdf-default-iterations | `bdf-<k>` iterated once by default instead of k times |
| fixed-point-poly-power | the iterated step's characteristic polynomial with $g^{m+1}$ instead of $g^m$ (the stepper's bounds) |
| aberth-no-restart | the root finder does not restart from complex values when the warm start fails |
| fp-lincomb-gamma | the in-place fixed-point iteration with $1.001\,\gamma$ |
| fp-state-slot | the two stage registers swapped (state and residual) |
| fp-update-residual | the update with the last stage's state instead of its residual |
| fp-one-stage-e | a one-stage step updates with $E$ not made |
| fp-stage-gamma | `stage_gamma` returns $b_0/2$ |
| fp-predictor-un | the predictor's step without $U^n$ |
| bs32-bhat, cooper-verner-a31, zhang10-a42 | a generated coefficient of #11's tableaux: an embedded weight, a rational, a 40-digit literal with one digit wrong |
| ssp53-beta, ssp43-two-register-a | a Shu–Osher coefficient of `ssp-53`, a two-register coefficient of `ssp-43` |
| two-register-error-sign, two-register-error-first | the low-storage error accumulator: its sign after stage 1; the first-stage path taken at every stage |
| error-acc-scale | the low-storage estimate scaled by $\lvert q^{n+1}\rvert$ alone |
| reject-step-copy | `reject_step` does not put $q^n$ back |
| second-estimate-weights | `step_error(second=.true.)` with the first estimate's weights |
| dop853-weight | `dop853_error` with 0.1 instead of 0.01 |
| magnus-coefficient, magnus-node, magnus-cf8-coefficient | a coefficient of `cf4-2` and of `cf8-11`, a node of `cf4-2`, each cut to a few digits |
| pade-coefficient, pade-numerator, pade-scaling, pade-squaring | the Padé approximant: a coefficient, the numerator's sign, the scaling factor, one squaring dropped |
| magnus-exponential-order | the dense kernel applies the exponentials last first |
| krylov-subtract, krylov-estimate, krylov-skew, krylov-substep | the Krylov action: the Gram–Schmidt sign, an error estimate of 0, the skew structure's sign, a sub-step counted twice |
| dirk-coefficient, dirk-diagonal | a coefficient of `hw-sdirk-43` (one unit in a denominator), the diagonal of `alexander-3` cut to 10 digits |
| dirk-recover, dirk-iteration | the recovered derivative divided by $\Delta t$ instead of $\Delta t\,a_{ii}$; a fixed-point iteration reading the previous row's derivative |

## Program

```bash
python3 scripts/mutation_test.py [--only NAME ...]     # about 2 h for the 72 mutants (13 in 22 min)
```

## Results

**148 of 148 mutants killed** (2026-12-06: the 3 of #13's phase 3, on the IMEX pairs: a coupling coefficient of
`kc-ark-3`, the weights interleaved the wrong way, the implicit residual's time taken from the explicit tableau, 3 of
3 by `--only`, the first two killed by `selah_test_imex`, `selah_vv_imex` and the golden test, the third by
`selah_test_imex`; and five mutants re-anchored on the code #13's phases 2 and 3 moved (`rhs-slot`,
`stages-on-q-all`, `reuse-on-rejection`, `dirk-recover`, `dirk-iteration`), whose anchors no longer matched: the
first three since phase 2, so that its count of 145 was not a run on them; each killed again by `--only`. Then
2026-12-05: the 4 of #13's phase 2, on the diagonally implicit schemes: a coefficient,
a diagonal entry cut to 10 digits, the recovered derivative's divisor, the fixed-point iteration's register, 4 of 4
by `--only`, each killed by `selah_test_dirk` and the golden test, three also by `selah_vv_dirk`
(`notes/mutation-run-2026-12-05-dirk.txt`). Then 2026-12-04: the 12 of #6, on the Magnus integrators: three coefficients, the Padé
approximant's coefficient, numerator, scaling and squaring, the order of the exponentials, the Krylov action's
subtraction, estimate, skew structure and sub-steps, 12 of 12 by `--only`, after one equivalent mutant was replaced
and one gap closed (Findings; `notes/mutation-run-2026-12-04-magnus.txt`). Then the 10 of #11's phase 6, on the Runge–Kutta–Nyström stage, the updates of $q$
and $p$, the embedded estimate, a coefficient of `rkn-4`, the Störmer two-step sum, the history $y_{n-1}$, the ring's
advance, a weight of `stormer-4` and Cowell's $\gamma$, 10 of 10 by `--only` (`notes/mutation-run-2026-12-04-phase6.txt`).
Then the 10 of #11's phase 5, on the Nordsieck form's Pascal prediction,
its correction, the rescaling, the inverse Pascal of a rejection, the Adams and BDF vectors $l$, the order rise's
new column, the error estimate, the stability cap and the stability-limit detection: 8 of 10 at first; the
order rise's new column and the cap's magnitude survived (a wrong column costs accuracy the next corrections repair,
and the advection's steps stay accuracy-limited below the cap), and `selah_test_nordsieck` gained a check of each,
then 2 of 2; the correction's mutant hung the test's time loops, which now stop after 200000 attempts and fail
(`notes/mutation-run-2026-12-04-phase5.txt`). Then the 13 of #11's phases 3 and 4, on `dopri-54`'s continuous extension and its
Horner sum, Hermite's basis, `ab-k`'s interpolant, the event locator's direction and its resumption, the block Newton's
elimination and the diagonal Newton's step, Anderson's differences and its back substitution, GMRES's Jacobian-vector
product and its orthogonalisation, and the constraint's ratio, 13 of 13 by `--only`
(`notes/mutation-run-2026-12-04-phase34.txt`): each killed by the test of its own feature (`selah_test_dense`,
`selah_test_events`, `selah_test_newton`, `selah_test_fixed_point`, `selah_test_newton_krylov`,
`selah_test_constraints`). Then the 11 of #11's phase 2, on the generated tableaux, the SSP schemes'
forms, the low-storage error accumulator and its scale, `reject_step`, the second estimate and DOP853's norm, 11 of 11
by `--only` (`notes/mutation-run-2026-12-04-methods.txt`). The first run left three alive: `zhang10-a42`, written to
change digits beyond what double precision holds, an equivalent mutant (now a one-digit typo); and the accumulator's
sign and scale, which `selah_test_embedded` could not see. Its low-storage case started at $t = 0$, where stage 1's
residual $t u^2$ is 0, so a flipped accumulation gave $-e$ and the same $\lvert e\rvert$. Its $u$ grew, so
$\max(\lvert q^n\rvert, \lvert q^{n+1}\rvert)$ was always $\lvert q^{n+1}\rvert$. The case now starts at $t = 1/2$
with negative values. Then the 13 of #11's phase 1, on the step controllers' coefficients, their limits after a rejection, their history and the error floor, the starting step's rules and measures, the per-component kernel's layout map, the first-same-as-last copy and the reuse after a rejection, 13 of 13 by `--only` (`notes/mutation-run-2026-12-04-control.txt`): `selah_test_step_control` kills eleven, `selah_test_embedded` and `selah_test_fsal` the others. 2026-12-03: 51 in the run of 2026-12-01, `notes/mutation-run-2026-12-01.txt`, and 21
added by #10, each set killed in its own run with `--only`: `foodie-name-ssp33`, on the FOODIE name map, by
`selah_test_foodie_names` (`notes/mutation-run-2026-12-03-foodie-names.txt`); `lsrk64-B` and `lsrk124-A`, on the 2N
coefficients of HALE-RK 6 and Niegemann–Diehl–Busch 12, by six and eight programs
(`notes/mutation-run-2026-12-03-lsrk.txt`); `dopri-b-hat` and `cash-karp-A`, on an embedded weight of Dormand–Prince and
on Cash–Karp's tableau (`notes/mutation-run-2026-12-03-embedded.txt`); `step-error-weight` and `step-size-exponent`, on
the error-estimate kernel and the step-size rule, by `selah_test_embedded` and `selah_vv_embedded`
(`notes/mutation-run-2026-12-03-step-error.txt`); `lssp-factorial` and `lssp-2r-combination`, on the linear-SSP
weights and the two-register form (`notes/mutation-run-2026-12-03-lssp.txt`); the twelve of phase 4, on the
Adams–Moulton and BDF weights, the ABM predictor, the default iterations, the iterated step's bounds, the root
finder's restart and the fixed-point stages, with `leapfrog-dt-check-shrink` re-anchored, 13 of 13 by `--only`
(`notes/mutation-run-2026-12-03-implicit.txt`): `selah_test_fixed_point`, `selah_test_golden`, `selah_test_lmm` and
`selah_test_nonautonomous` kill them, `fixed-point-poly-power` and `fp-stage-gamma` by `selah_test_fixed_point` alone). The 28 of the first
run (2026-11-17, `notes/mutation-run-2026-11-17.txt`) are on the code that predates v0.3.0. The other 23 cover each
feature v0.3.0 added: the leapfrog, the pushers, `decay=`, the stage currents and the look-ahead, the companions, the
additive splitting, `masked_q` and `stage_euler_fraction`. 22 of them are on that new code. The 23rd, `strang-half`,
is on the older Strang coefficients that the additive splitting reads, and `selah_test_additive_splitting` is one of
the programs that kill it. The v0.3.0 features went without mutants until this run, against the rule of
[Regression](../regression) that a new feature gets its mutants. Adding them was the follow-up of issue #7, D4, done in
issue #8, step 1.1. No test had to change: each of the 23 was killed on its first run.

## Findings

- **An equivalent mutant and the gap it showed (#6, G2).** `krylov-norm` left $\lVert q\rVert$ unchanged after a Krylov
  sub-step, so the next exponential started from $v_1 = q/\beta$ of the wrong length. It survived, and it should: the
  Arnoldi relation $M V_i = V_i H_i + h_{i+1,i} v_{i+1} e_i^T$ holds for any length of $v_1$, so $\beta V_i e^{hH_i} e_1$
  is the same product; the update only keeps $v_1$ a unit vector, for the Gram–Schmidt's conditioning. But looking
  for a mutant that can be killed there showed that no test reached the sub-steps at all (every exponential converged
  within $m = 16$): `selah_test_magnus` now runs the Krylov case at $m = 8$ too (1.74 sub-steps per exponential, within
  $7.6\cdot 10^{-13}$ of the reference), and `krylov-substep`, a sub-step counted twice, is killed by it.
- **Three of the Padé mutants are seen by one program only.** `pade-scaling` and `pade-squaring` change nothing on the
  small blocks of the golden file and of `selah_vv_magnus` (no scaling needed): `selah_test_magnus`'s rotation by 40
  (six squarings) and its 16 × 16 block kill them. `krylov-skew` changes nothing on the golden file's symmetric operator.

- **A stale mutant (#10, G4).** `leapfrog-dt-check-shrink` was anchored on `if (dt /= self%lf_dt)`, which #10's step
  2.2 replaced by the history's `hs_dt` when the leapfrog moved onto the multistep bookkeeping: from then on the tool
  printed it as NOT APPLIED, and the leapfrog's `dt` check had no mutant. Its anchor is now the check as it stands,
  and G4's run kills it again. Every anchor of the list applies to the tree of G4 (checked before the run).
- The first run killed 27. The survivor, `ssp104-alpha`, changed the coefficient of $u^n$ in ssp-104's last Shu–Osher
  stage. Nothing in the library reads it: the Butcher conversion skips the row of $u^n$, and the SSP coefficient skips
  $\beta = 0$. So a wrong value in the public `shu_osher()` result was invisible. `selah_test_schemes` now checks that
  every Shu–Osher form is consistent (each row of $\alpha$ sums to 1), and the mutant is killed.
- Most mutants are caught by several programs at once: the golden file, the orders and the contract checks overlap.
  Five are caught by one program only: `ssp104-alpha` (`selah_test_schemes`), `leapfrog-dt-check-shrink`
  (`selah_test_xfail_leapfrog_dt`), `companion-filter` (`selah_test_leapfrog`), `companion-stages-on-q`
  (`selah_test_companion`) and `additive-substep-time` (`selah_test_additive_splitting`).
- The leapfrog's `dt` check is tested in one direction only. `selah_test_xfail_leapfrog_dt` takes a smaller step after
  the start-up, so it kills a check that stops only on a larger step (`leapfrog-dt-check-shrink`). The opposite
  defect, a check that stops only on a smaller step, would survive. Catching it needs a second expected-failure
  program that takes a larger step. No mutant of that kind is in the list.
