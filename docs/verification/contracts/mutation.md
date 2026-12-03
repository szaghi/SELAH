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

## Program

```bash
python3 scripts/mutation_test.py [--only NAME ...]     # about 1 h 45 min for the 60 mutants
```

## Results

**60 of 60 mutants killed** (2026-12-03: 51 in the run of 2026-12-01, `notes/mutation-run-2026-12-01.txt`, and nine
added by #10, each set killed in its own run with `--only`: `foodie-name-ssp33`, on the FOODIE name map, by
`selah_test_foodie_names` (`notes/mutation-run-2026-12-03-foodie-names.txt`); `lsrk64-B` and `lsrk124-A`, on the 2N
coefficients of HALE-RK 6 and Niegemann–Diehl–Busch 12, by six and eight programs
(`notes/mutation-run-2026-12-03-lsrk.txt`); `dopri-b-hat` and `cash-karp-A`, on an embedded weight of Dormand–Prince and
on Cash–Karp's tableau (`notes/mutation-run-2026-12-03-embedded.txt`); `step-error-weight` and `step-size-exponent`, on
the error-estimate kernel and the step-size rule, by `selah_test_embedded` and `selah_vv_embedded`
(`notes/mutation-run-2026-12-03-step-error.txt`); `lssp-factorial` and `lssp-2r-combination`, on the linear-SSP
weights and the two-register form (`notes/mutation-run-2026-12-03-lssp.txt`)). The 28 of the first
run (2026-11-17, `notes/mutation-run-2026-11-17.txt`) are on the code that predates v0.3.0. The other 23 cover each
feature v0.3.0 added: the leapfrog, the pushers, `decay=`, the stage currents and the look-ahead, the companions, the
additive splitting, `masked_q` and `stage_euler_fraction`. 22 of them are on that new code. The 23rd, `strang-half`,
is on the older Strang coefficients that the additive splitting reads, and `selah_test_additive_splitting` is one of
the programs that kill it. The v0.3.0 features went without mutants until this run, against the rule of
[Regression](../regression) that a new feature gets its mutants. Adding them was the follow-up of issue #7, D4, done in
issue #8, step 1.1. No test had to change: each of the 23 was killed on its first run.

## Findings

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
