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
| lincomb-to-alpha | the out-of-place combination (#15 2.1) with β for α |
| term-list-negative, fsal-parity-no-flip, axpy-chain-first-slot, fused-start-no-save | #15's phase 2: the nonzero-term lists, the FSAL parity, ab-k's one-pass dense output, the fused two-register start |
| newton-exact-pivot, nordsieck-pascal-scalar | #15's phase 3: the exact-width Newton kernel's row swap (in `selah_kernel_newton_lu_col.INC`, shared with the fully implicit kernels since 2026-12-17), the Nordsieck form's unrolled Pascal update |
| newton-exact-skip-column, newton-exact-row-guard, newton-exact-last-diagonal, newton-dispatch-block-w13, firk-dispatch-s3-w11 | the exact-width kernels' own code (2026-12-20): in the generated section of `selah_kernel_newton_lu.INC`, column 9's elimination skipped at width 10, row 7's division never reached at width 7, width 14's last row divided by $M_{14,13}$; in `selah_newton.F90`'s dispatch, a block of width 13 sent to the width-12 instance and a three-stage block of width 11 to the width-10 one |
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
| extrap-euler-coefficient, extrap-midpoint-coefficient, idc-coefficient | #18: an entry of `euler-ex-4`'s $A$, of `midpoint-ex-6`'s $b$, of `idc-3`'s $A$, each in the fourth digit |
| extrap-embedded-swapped | #18: `euler-ex-4`'s $b$ and $\hat b$ swapped (the pair advancing with its lower order) |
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
| pade-coefficient, pade-numerator, pade-scaling, pade-squaring | the Padé approximant: a coefficient of degree 9, the numerator's sign, the scaling factor, one squaring dropped |
| pade-degree-threshold, pade-degree-coefficient | #12 2.1, the degree from the norm: degree 5 used up to $\theta_7$; a coefficient of degree 5 |
| magnus-exponential-order | the dense kernel applies the exponentials last first |
| krylov-subtract, krylov-estimate, krylov-skew, krylov-substep | the Krylov action: the Gram–Schmidt sign, an error estimate of 0, the skew structure's sign, a sub-step counted twice |
| dirk-coefficient, dirk-diagonal | a coefficient of `hw-sdirk-43` (one unit in a denominator), the diagonal of `alexander-3` cut to 10 digits |
| dirk-recover, dirk-iteration | the recovered derivative divided by $\Delta t$ instead of $\Delta t\,a_{ii}$; a fixed-point iteration reading the previous row's derivative |
| imex-coefficient, imex-interleave, imex-time | an IMEX pair (#13, phase 3): a coupling coefficient of `kc-ark-3` scaled by 0.9; the explicit and implicit weights interleaved the wrong way; the implicit residual's time taken from the explicit tableau ($c$ for $c^{\mathrm I}$) |
| foodie-name-ssp33 | FOODIE's SSP(3,3) name translated to `ssp-22` |
| lsrk64-B, lsrk124-A | a Williamson 2N coefficient of `lsrk-64` and of `lsrk-124` perturbed in the ninth or eighth digit |
| dopri-b-hat, cash-karp-A, dense-weight | a coefficient of an embedded or a dense weight: `dopri-54`'s $\hat b_3$ (one unit in a numerator), `cash-karp-54`'s $a_{52}$, a `b_dense` entry cut to 8 digits |
| step-error-weight, tol-array-layout | the error kernel with $b$ instead of $b - \hat b$; a per-component tolerance read from the wrong component index |
| step-size-exponent | `embedded_step_size` with the exponent $1/\hat p$ instead of $1/(\hat p + 1)$ |
| lssp-factorial, lssp-2r-combination | the linear-SSP family: a factorial short by one factor; the two-register combination with the previous stage's weight |
| pi-beta2, h211b-alpha, control-growth-after-reject, control-ratio-proposal, control-reject-exponent, control-error-floor | the step controllers: a PI gain, the H211b filter's $\alpha$, growth allowed after a rejection, the step history fed the proposal instead of the step taken, a rejection's exponent halved, the error floor removed |
| initial-probe-factor, initial-step-cap, initial-difference-sign, initial-norms-register | the starting step: the probe's factor, the cap on $h_0$, the difference's sign, the norm of the wrong register |
| fsal-copy-slot, reuse-on-rejection | first same as last: the last-but-one stage's residual copied; a step begun again never reusing stage 1's residual |
| hermite-h10, ab-interpolant, dense-horner | dense output: a Hermite basis coefficient, the `ab-k` interpolant's divisor, one Horner term dropped |
| event-direction, event-resume | event location: a direction test that drops zero crossings of one sign; the resumed bracket from the wrong end |
| newton-elimination, newton-diagonal | `newton_solver`: the block elimination's sign (the shared `selah_kernel_newton_lu_col.INC`), the diagonal form's denominator sign |
| anderson-dG, anderson-backsolve | `anderson_mixing`: the residual difference's sign, the back substitution's sign |
| gmres-jv, gmres-orthogonalise, constraint-ratio | `newton_krylov`: the Jacobian-vector product's sign, the Gram–Schmidt sign; `step_constraint`'s ratio with the wrong sign |
| nordsieck-pascal, nordsieck-correct, nordsieck-rescale, nordsieck-retract, nordsieck-adams-l, nordsieck-bdf-l, nordsieck-order-up, nordsieck-estimate, nordsieck-cap, nordsieck-detection | the Nordsieck form: the Pascal prediction one column short, the correction's sign, the rescaling, the inverse Pascal of a rejection, the Adams and BDF vectors $l$, the order rise's new column, the error estimate scaled by 0.01, the stability cap, the stability-limit test reversed |
| nystrom-stage, nystrom-update-q, nystrom-update-p, nystrom-error, nystrom-coefficient | the Runge–Kutta–Nyström form: the stage's sign, the updates of $q$ and $p$ with the wrong power of $h$, the embedded estimate, a coefficient of `rkn-4` |
| stormer-two-step, stormer-history, stormer-ring, stormer-weight, cowell-gamma | the Störmer and Cowell forms: the two-step sum's sign, the history $y_{n-1}$ written with $q^{n+1}$, the ring's advance, a weight of `stormer-4` a decade off, Cowell's $\gamma$ with one power of $h$ |
| analysis-ssp-ratio, analysis-ssp-negative | the SSP radius (#14): the bound on $rKe$ doubled, the negativity threshold fixed at $10^{-3}$ instead of the coefficients' precision |
| analysis-internal-first-stage, analysis-internal-summation, analysis-internal-islands | the internal amplification: the exact first-stage copy counted as a write, the summation bound replaced by $\lvert Y_i\rvert$, the islands of $\lvert R\rvert \le 1$ kept |
| analysis-tree-symmetry, analysis-algebraic-m, analysis-a-alpha-sector, analysis-linear-target, analysis-controller-gain | the tree symmetry without its factorials, $M$ without $bb^T$, the A($\alpha$) sector measured from the positive axis, the linear order's target $1/(j+1)!$, the controller's gain over $k + 1$ |
| vv-internal-unit, vv-internal-reference, vv-controller-settled | the measuring programs: the unit roundoff ten times smaller, the exact 2N reference with $A$ for $B$, the settling threshold 5 instead of 0.05 |
| *#14's phase 2: the schemes and forms it added* | |
| nystrom3-weight, milne-simpson2-weight, simpson-order | a Nyström and a Milne–Simpson weight; Simpson's rule declared of order 3 |
| heun3-weight, higham-hall-54s-bhat, ssp63-alpha, pkd53-beta, sspirk32-diagonal | a coefficient of a classical, an SSP, a 3S* and an implicit SSP scheme |
| ssprk2-last-c, ssprk-n2-save-stage, ssprk-n2-combination | SSPRK(s,2)'s two-register form; SSPRK(n²,3)'s saved stage and recombination |
| kcl-3r-carried, kcl-error-weight, kcl-setup-c | the KCL kernel's carried term and error weight, the KCL setup's coefficient |
| ketcheson-3s-delta, ketcheson-3s-reject | the 3S* kernel's $\delta$; the 3S* form's `reject_step` from the wrong register |
| *#14's G3: the Runge–Kutta–Chebyshev form* | |
| rkc-mu-nu-swap, rkc-role-swap-skipped | $\mu$ and $\nu$ swapped in the stage kernel; $Y_{j-1}$ and $Y_{j-2}$ always in the same register |
| rkc-beta-shift, rkc2-16-coefficient | `rkc_stages` one stage above the smallest; a typed coefficient of `rkc2-16` |
| rkc-estimate-weight, rkc-r0-toggle | the RKC2 estimate's weight; the $F(Y_0)$ register not toggled after an accepted step |
| *#14's 2.6: the IMEX multistep schemes* | |
| sbdf3-weight, cnab-implicit-history | an SBDF-3 solution weight; CNAB's implicit weight of $R^{\mathrm I}_n$ |
| imex-implicit-level, imex-startup-explicit-head | $E$ reads $R^{\mathrm I}$ one level off; the start-up copies $R^{\mathrm E}(U^n)$ into the wrong ring slot |

## Program

```bash
python3 scripts/mutation_test.py [--only NAME ...]     # one rebuild and suite per mutant: about 2 min each
```

## Results

**223 of 223 mutants killed** (2026-12-20: the five mutants of the exact-width kernels' own code, which only their
instances carry (the class kernels share `selah_kernel_newton_lu_col.INC`), with the two of the shared elimination,
by `--only`, `notes/mutation-run-2026-12-20-unrolled.txt`: 7 of 7. Each is killed by `selah_test_newton` (the
reference elimination at every width) and by golden v21's Newton lines, in `selah_test_golden` and
`selah_test_golden_device`; `newton-elimination` by `selah_vv_firk` too. On 2026-12-17 the two shared mutants were
killed by `selah_test_newton` alone (and `selah_vv_firk`): the golden file now sees the per-cell kernels.)
Before it:
**218 of 218 mutants killed** (2026-12-17: the Newton block's exact-width kernels share the fully implicit kernels'
unrolled elimination, and the two mutants of its code follow it into `selah_kernel_newton_lu_col.INC`, by `--only`,
`notes/mutation-run-2026-12-17-newton-lu.txt`: the row swap that never fires (`newton-exact-pivot`, killed by
`selah_test_newton`), the elimination's sign (`newton-elimination`, killed by `selah_test_newton` and `selah_vv_firk`)).
Before it:
**218 of 218 mutants killed** (2026-12-16, #19's G2: the three mutants of the four-stage solve, two complex blocks
per cell, by `--only` on the code of phase 2, `notes/mutation-run-2026-12-16-firk4-p2.txt`: the second block given the
first pair's shift (`firk4-pair-shift`), its $\beta_2$ sign flipped (`firk4-beta2-sign`), $T$'s columns 3 and 4
swapped in the back-transformation (`firk4-t-columns`); each killed by `selah_test_golden`, `selah_test_newton` and
`selah_vv_firk`). Before it:
**215 of 215 mutants killed** (2026-12-16, #19's G1: the four-stage tableaux built from their nodes, by `--only` on
the code of phase 1, `notes/mutation-run-2026-12-16-firk4-p1.txt`: a node of `radau-iia-4` off by $10^{-4}$
(`firk4-radau-node`) and `lobatto-iiic-4`'s first column zeroed (`firk4-lobatto-first-column`), each killed by
`selah_test_dirk` and `selah_vv_firk`; `firk-stiffly-shortcut-gauss`, which now reaches `gauss-4` too, killed again.
The construction in `notes/dirk-imex-check.py` was mutated the same way on a copy: $a_{i1} = 0$ for Lobatto IIIC
fails its self-test on the printed tableaux, and a guess that sends `radau-iia-4`'s second node onto the third zero
is refused). Before it:
**213 of 213 mutants killed** (2026-12-15, #17's G2: the three mutants of SELAH's solve of the fully implicit
stages by `--only` on the code of phase 2, `notes/mutation-run-2026-12-15-firk-p2.txt`: $T$ and $T^{-1}$ swapped
(`firk-transform-swap`) and the complex block's shift $(\alpha + i\beta)/\Delta t$ for $(\alpha - i\beta)/\Delta t$
(`firk-beta-sign`), each killed by `selah_test_golden` and `selah_vv_firk` (the second by `selah_test_newton` too);
the step's $\Delta t$ not reset at `begin_step` (`firk-stale-dt`) **survived** a first run, since no test reused one
stepper over steps of a changing $\Delta t$ with SELAH's solve: `selah_vv_firk`'s Robertson now runs on one stepper
over its 1002 growing steps, which kills it). Before it:
**210 of 210 mutants killed** (2026-12-15, #17's G1: the four mutants of the fully implicit schemes by `--only`
on the code of phase 1, `notes/mutation-run-2026-12-15-firk.txt`: the update's weights $d = A^{-T}b$ perturbed
(`firk-recovery-weight`), $A$ in place of $A^T$ in their solve (`firk-ainv-row`), the stiffly accurate shortcut
$q + Z_s$ forced on Gauss (`firk-stiffly-shortcut-gauss`), the window's $Y_i = q + \frac12 Z_i$
(`firk-window-state`); each killed by `selah_test_firk_window` and `selah_vv_firk`). Before it:

**206 of 206 mutants killed, every mutant run** (2026-12-14/15, #12's G2: the full run on the code of 2.4, two runs
side by side, `notes/mutation-run-2026-12-15-g2.txt`). Every mutant applied. `stage-state-dt` made
`selah_test_events` loop, as before; the harness's suite timeout counted it a kill, and the looping program was
stopped by hand. The mutation tool builds the host suite, so the OpenACC device's exact-size kernels of 2.4 are seen
by the device runs, not by it. Before it:

**206 of 206 mutants killed** (2026-12-14, #12's 2.2: the two mutants of the Padé degree and the retargeted
`pade-coefficient` and `pade-scaling` (the degree-8 constants and the scaling to 1 are gone), with `pade-numerator`,
`pade-squaring` and `magnus-exponential-order`, by `--only` on the code of 2.2,
`notes/mutation-run-2026-12-14-magnus-degree.txt`: 7 of 7. `pade-degree-threshold` (degree 5 up to $\theta_7$) is
killed by `selah_test_magnus`'s block at $0.99\,\theta_7$, `pade-degree-coefficient` by `selah_test_magnus`,
`selah_vv_magnus` and the golden file). Before it:

**204 of 204 mutants killed** (2026-12-14, #18's G1: the four mutants of the extrapolation and deferred-correction
tableaux by `--only`, `notes/mutation-run-2026-12-14-extrapolation.txt`): `extrap-euler-coefficient` is killed by ten
programs (`selah_test_schemes`, `selah_test_golden`, `selah_vv_embedded`, `selah_vv_stability` among them),
`extrap-midpoint-coefficient` by eleven, `idc-coefficient` by six (the IDC schemes are no pair, so not by
`selah_vv_embedded`), and `extrap-embedded-swapped` by nine, `selah_vv_embedded` and the order checks among them.
Before it:

**200 of 200 mutants killed** (2026-12-14, #16's G1: the five mutants of the downwind SSP schemes by `--only`,
`notes/mutation-run-2026-12-14-downwind.txt`): `downwind-flag-inverted` (the flag on the stages of positive weight)
and `downwind-sign-test-dropped` (`one_sign_columns` blind to a column of both signs), `downwind-radius-abs` (the
radius of $K$ instead of $|K|$, its last row signed) are killed by `selah_test_downwind`; `downwind-coefficient`
(SSP(8,5)'s $b_5$ at 10 digits) by `selah_test_downwind`, `selah_test_schemes`, `selah_test_decay`,
`selah_test_nonautonomous` and `selah_test_rk_particles`; `downwind-analysis-abs` (`notes/analysis.py`'s radius of a
signed weight row) by `notes/analysis-check.py`. A coefficient perturbed in its last printed digit, as #16's plan
asked, would not be seen by any check: the 15 digits are the tableau's own precision. Before it:

**195 of 195 mutants killed, every mutant run** (2026-12-13/14, #13's G4 and the release: the full run on the code
after `admissible-implicit`, two runs side by side, `notes/mutation-run-2026-12-13-v070.txt`). Every mutant applied:
none had lost its anchor since #15's G5. `stage-state-dt` made `selah_test_events` loop, as before; the harness's
suite timeout counted it a kill. Before it:

**195 of 195 mutants killed** (2026-12-13, before v0.7.0: `admissible-implicit`, `stage_current_admissible()` true
again for a diagonally implicit scheme or an IMEX pair, which `stage_current` refuses; killed by
`selah_test_stage_current`, by `--only`, `notes/mutation-run-2026-12-13-admissible.txt`). Before it:

**194 of 194 mutants killed, every mutant run** (2026-12-13, #15's G5: the full run on the code of the audit, two
runs side by side, `notes/mutation-run-2026-12-13-g5.txt`). Seven mutants no longer matched the code #15 rewrote and
were retargeted to it:

- `second-estimate-weights` survived. Its dense branch is bypassed since 2.2: dopri-853's estimates go through the
  lists. Retargeted to the listed branch, it is killed by `selah_test_embedded`.
- Six were not applied:
  - `companion-filter`: 4.3's `queue=`; now killed by `selah_test_leapfrog`.
  - `fsal-copy-slot`: 2.3's re-index, retargeted to `fs_slot`; killed by `selah_test_fsal`.
  - `initial-norms-register`: 3.4's resident weights; killed by `selah_test_step_control`.
  - `nordsieck-pascal` and `nordsieck-retract`: 3.2's scalar columns; killed by `selah_test_nordsieck`.
  - `dirk-iteration`: 2.1's `axpy_to`; killed by the DIRK and IMEX tests and the golden test.

The step-by-step records before it:
**194 of 194 mutants killed** (2026-12-13, #15's G3: `newton-exact-pivot`, the exact-width Newton kernel swapping no
row (killed by `selah_test_newton`, whose blocks need pivoting), and `nordsieck-pascal-scalar`, one unrolled Pascal
update subtracting (killed by `selah_test_nordsieck`, `selah_test_newton_krylov` and the golden test), by `--only`).
Before it, **192 of 192 mutants killed** (2026-12-13, #15's G2: the 4 mutants of 2.2-2.5 by `--only`, on the code of the
phase: `term-list-negative` (the lists of 2.2 keep only the positive coefficients; killed by 19 programs, the golden
test among them), `fsal-parity-no-flip` (an accepted FSAL step leaves the parity: `selah_test_fsal`),
`axpy-chain-first-slot` (ab-k's dense output reads the first level for every term: `selah_test_dense`),
`fused-start-no-save` (`fused_start`'s first stage forgets to store $q^n$: `selah_test_stepper_options`)). Before it,
**188 of 188 mutants killed** (2026-12-13, #15's 2.1: `lincomb-to-alpha`, the out-of-place combination reading β
for α, by `--only` on the code of 2.1; killed by `selah_test_kernels`, `selah_test_device_kernels`, the DIRK and IMEX
tests and the golden test). Before it, **187 of 187 mutants killed** (2026-12-11: a full run of every mutant on the code of #14's phase 3 and 2.6, two halves
side by side, `notes/mutation-run-2026-12-11-phase3.txt`; `stage-state-dt` made `selah_test_events` loop again, the
harness's suite timeout counted it a kill). Before it, 2026-12-11, #14's 2.6: the 4 mutants of the IMEX multistep schemes by `--only`, an
SBDF-3 weight, CNAB's implicit weight of $R^{\mathrm I}_n$, $E$ reading $R^{\mathrm I}$ one level off, the start-up
copying $R^{\mathrm E}(U^n)$ into the wrong slot of the ring; killed by `selah_test_imex_lmm` and the golden test. A
first candidate, every implicit-ring slot shifted by one, survived: it shifts the writes, the reads, the history and
the start-up's copy alike, a rotation of the ring's storage no test can see (an equivalent mutant), and was replaced.
Then **183 of 183 mutants killed** (2026-12-11, #14's G3: the 6 mutants of the Runge–Kutta–Chebyshev form by `--only` on
the code of phase 3: μ and ν swapped in the stage kernel, the roles of $Y_{j-1}$ and $Y_{j-2}$ not swapped, the β table
shifted by one s in `rkc_stages`, the estimate's weight, the $F(Y_0)$ register not toggled, a typed coefficient of
`rkc2-16`; killed by `selah_test_rkc`, `selah_vv_rkc` and the golden test. Then **177 of 177 mutants killed**
(2026-12-11: a full run of every mutant on the code of #14's phase 2, the 16 of that phase
among them: the weights of `nystrom-3` and `milne-simpson-2` and Simpson's order (killed by `selah_test_lmm` and
`selah_test_nonautonomous`), a coefficient of `heun-3`, of `higham-hall-54s`'s estimate, of `ssp-63`, of `pkd-53-3s`
and of `sspirk-32`, SSPRK(s,2)'s two-register form, SSPRK(n²,3)'s saved stage and recombination (`selah_vv_forms`, the
stepper tests and the golden test), the KCL kernel's carried term and error weight and the KCL setup's coefficient,
the 3S* kernel's delta and the 3S* form's `reject_step` (`selah_test_embedded`, `selah_vv_forms`, the golden test).
Run as two halves side by side (`notes/mutation-run-2026-12-11.txt`); `stage-state-dt` made `selah_test_events` loop
again, the harness's suite timeout counted it a kill. Then 2026-12-10: 161 of 161, a full run of every mutant, the
first since 2026-12-01, on the code of
#14's phase 1: the 13 of #14 among them, the ten on `notes/analysis.py` killed by `notes/analysis-check.py` (which
fails or no longer reproduces `notes/analysis-check.txt`), the three on the measuring programs by `selah_vv_internal`
and `selah_vv_controller`. Two mutants made a test loop instead of fail (`stage-state-dt`: `selah_test_events` ran 20
minutes; one in the controller run: `selah_vv_controller`, its rejected steps then uncapped), both killed by stopping
the loop; the harness now counts a suite that times out as a kill, and `selah_vv_controller` caps its attempts. The
machine restarted after 71 mutants and the other 90 ran by `--only` (`notes/mutation-run-2026-12-10.txt`). Then
2026-12-06: the 3 of #13's phase 3, on the IMEX pairs: a coupling coefficient of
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
