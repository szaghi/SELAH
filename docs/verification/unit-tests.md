---
title: Test programs
---

# Test programs

`bash scripts/run_tests.sh` runs every program in `exe/`, built by a `tests-*` mode of FoBiS (`--exe-dir exe-r4` for
the single-precision `tests-*-r4` modes). Each program exits
non-zero on any failed check, and prints one line per check. The `*_xfail_*` programs must fail: the runner passes them
when they exit with an error. The suite runs:
- with gfortran 16.2 (optimised, debug with every runtime check), nvfortran 26.9 (optimised, debug) and ifx 2026.2;
- with gfortran's host OpenMP (`tests-gnu-omp`), 4 threads in CI's matrix. `selah_test_companion` sums over its
  particles in a fixed order, so that its bitwise checks hold with any number of threads: as OpenMP reductions, its
  sums combined in an order that depended on the threads, and up to v0.3.0 it failed from 3 threads on
  ([issue #9](https://github.com/szaghi/SELAH/issues/9), [Installation](/guide/installation#where-it-runs));
- under fpm (`fpm test`), the regular programs only: fpm counts a non-zero exit as a failure, so the `*_xfail_*`
  programs run under `scripts/run_tests.sh` alone;
- in single precision ([C7](./contracts/precision));
- on an NVIDIA A30 ([C5](./contracts/device)).

| Program | What it asserts | Checks (R8P) | Page |
|---|---|---|---|
| `selah_test_kinds` | the kinds reach a client through `use selah` | 5 | — |
| `selah_test_fundal` | FUNDAL allocation, bounds, initial values; a device is present in a device build | 3 | — |
| `selah_test_tableau_forms` | the conversions between coefficient forms; the order checker; `is_explicit`; the SSP coefficient on hand-made forms | 12 | [P2](./properties/ssp-coefficients) |
| `selah_test_schemes` | order conditions over every rooted tree to the declared order (b, and b_hat of the embedded pairs), exact order, $c = A\mathbf 1$, explicitness, SSP coefficients, Shu–Osher consistency, form equivalence, published values, observed orders | 198 | [A1](./accuracy/order-conditions), [A2](./accuracy/scalar-orders), [P2](./properties/ssp-coefficients) |
| `selah_test_adam_parity` | ADAM's tableaux and two-register coefficients, bitwise | 11 | [C1](./contracts/adam-equivalence) |
| `selah_test_splittings` | partition sums, palindromes, alternation, observed orders on two problems | 37 | [A4](./accuracy/splittings) |
| `selah_test_storage` | `registers_needed` for every scheme and form; every listed name fits `SCHEME_NAME_LEN` and is found | 58 | — |
| `selah_test_embedded` | `step_error` for the five pairs: emax bitwise a host reference in the kernel's order with gfortran and ifx (on a GPU and with nvfortran within 64 ε of the scale of e's rounding: its terms cancel), esum within 64 ε, ncells; NaN ghost sentinels (the partials stay finite); masked cells; a rejected step leaves q bitwise; `embedded_step_size` | 53 | [An adaptive step](/cookbook/adaptive-step) |
| `selah_vv_embedded` | the caller's adaptive loop on the Riccati equation: the global error follows the tolerance (slope 1 ± 0.2) for heun-euler-21, cash-karp-54, dopri-54, calvo-65 | 4 (R4P: the loop ends) | [An adaptive step](/cookbook/adaptive-step) |
| `selah_test_lssp` | the linear-SSP family, s = 2 to 20, both variants: R(z) the Taylor polynomial of exp to the order and not beyond, the SSP coefficient, the two-register form equal to the Butcher form, the stage times, observed orders (s ≤ 6), the names and registers | 24 (14 in R4P, without the orders) | [Schemes: the linear-SSP family](/reference/schemes#the-linear-ssp-family) |
| `selah_test_lmm` | the linear multistep coefficients: Adams–Bashforth 1 to 16 exact on polynomials of degree k and not k + 1, their roots at z = 0, the leapfrog's bounds through the root condition equal to selah_leapfrog's, AB1 to AB3 against the textbook bounds, the names; Adams–Moulton 0 to 15 implicit and exact on degree k + 1, not k + 2, their roots, default iterations and names, the converged real-axis bounds of `am-2` to `am-6` against Lambert's (6, 3, 1.8367, 1.1842, 0.7686) | 131 | [Schemes: linear multistep schemes](/reference/schemes#linear-multistep-schemes) |
| `selah_test_history` | the multistep form's history, `ab-1` to `ab-6` with an exact history written by the caller: the levels and registers, a checkpoint and restart bitwise (q and every level, the rings at another phase), a regrid by injection bitwise, the ghost cells untouched; the built-in start-up: its table (order ≥ r for r = 1 to 10, SSP when asked, none past), and `ab-2` to `ab-6` started by it within their own error of the exact-history run | 49 | [Stepper: the history](/reference/stepper#the-history) |
| `selah_test_fixed_point` | the fixed-point stages of an implicit multistep step, `am-1` on $u' = \lambda u$, $\lambda\Delta t = -1/2$: 50 iterations give the closed-form trapezoid step within 1e-14, 20 steps its 20th power within 1e-13; the error falls by $\lvert\gamma\lambda\rvert = 1/4$ per stage within 1e-12; the stage contract (stages, times, `stage_gamma`, `explicit_part`, registers); a caller's Newton step in stage 2; the bounds of 1, 2, 3 iterations (Euler, Heun, the cubic); ghost cells | 12 | [Stepper: fixed-point stages](/reference/stepper#fixed-point-stages) |
| `selah_test_lmm_ssp` | the SSP linear multistep schemes, fixed and variable step: order, SSP coefficients 1/2, 1/3, 1/2 (and the stepper's), FOODIE's literals to one rounding; fixed = variable step at a constant step, bitwise; the observed order with a varying step within 0.15 (FOODIE's defect F1 fixed); a restart with the steps, bitwise | 22 (17 in R4P, without the orders) | [Schemes: the SSP linear multistep schemes](/reference/schemes#the-ssp-linear-multistep-schemes) |
| `selah_test_msrk` | the multistep-multistage SSP schemes: the order conditions with exact past values in QP (scaled by their terms: ≤ 1e-14 to the order, > 1e-8 beyond; order 8 of `msrk-ssp-458` by its 205 conditions), the observed order 3 of `-223` and `-323`, one residual evaluation per stage, the SSP coefficients | 9 (7 in R4P, without the orders) | [Schemes: the multistep-multistage SSP schemes](/reference/schemes#the-multistep-multistage-ssp-schemes) |
| `selah_test_foodie_names` | `selah_scheme_name`: every ported FOODIE name gives its SELAH scheme, which has a storage form; an unported or foreign name gives '' | 54 | [Porting from FOODIE](/cookbook/foodie) |
| `selah_test_kernels` | every kernel, both layouts, masked and unmasked (and the stage state with `masked_q`), component ranges, active prefixes: values and untouched cells | 348 | [C3](./contracts/stage-contract) |
| `selah_test_kernels_adam` | whole steps from SELAH's kernels against ADAM's FNL kernels (bitwise) and CPU loops (4 ε) | 27 | [C1](./contracts/adam-equivalence) |
| `selah_test_device_kernels` | every kernel on FUNDAL device memory | 57 | [C5](./contracts/device) |
| `selah_test_device_adam` | SELAH's against ADAM's kernels on the device, bitwise | 18 | [C1](./contracts/adam-equivalence), [C5](./contracts/device) |
| `selah_test_stepper` | orders in every form, the stage contract, stages on q, stage coefficients, telescoping, splittings through the stepper | 667 | [A3](./accuracy/stepper-orders), [C3](./contracts/stage-contract), [P4](./properties/conservation) |
| `selah_test_stepper_options` | `stage_time` (the abscissae; a splitting's from the other partition's flows), caller registers, `dq`, masks through the stepper, the mask policy `masked_q` | 79 | [C3](./contracts/stage-contract) |
| `selah_test_forest` | the stepper driven as ADAM's forest drives its integrator: two realms of two blocks, seams filled per stage or lagged (#113), every Runge–Kutta scheme and form: per-stage seams give the single-block solution bitwise; lagged seams the lagged scheme's definition; the reflux register telescopes; end-of-step and per-stage reflux conserve; caller registers are scratch between steps (the D_flux diagnostic) | 420 | [C3](./contracts/stage-contract) |
| `selah_test_nonautonomous` | time-dependent residuals through the stepper, every scheme and form: $u' = q\,t^{q-1}$ exact for $q \le p$ (splittings with either partition time-dependent; `ab-1` to `ab-16` from an exact history, and not for $k + 1$; `am-0` to `am-15` for $q \le k + 1$, not $k + 2$, one residual per iteration, counted); observed orders on the Riccati equation (`ab-1` to `ab-6` with their start-up), on $u' = \cos(t)\,u$ (`am-0` to `am-5`, the default iterations) and on a forced oscillator | 123 (80 in R4P, without the orders) | [C3](./contracts/stage-contract) |
| `selah_test_stage_euler` | the per-stage forward-Euler fractions and the SSP coefficient against the literature, in every form; planted Shu–Osher forms; a positivity limiter through the stepper: positive with $f_k\,\Delta t$, negative with half of it | 76 | [P2](./properties/ssp-coefficients) |
| `selah_test_additive_splitting` | the field step composed with the caller's flow: queries, orders of lie, strang and the palindromes with exact sub-flows (either operator first), with the stepper as the field step, with both terms time-dependent, with a stiff flow (the cooling model) | 48 (14 in R4P, the queries) | [A6](./accuracy/additive-splitting) |
| `selah_test_particle_flows` | kick and drift through the splitting form: KDK's discrete solution and phase error on the oscillator, Kepler orders and bounded energy for every splitting, gas and sinks coupled through the additive splitting | 16 (6 in R4P, the oscillator) | [A7](./accuracy/particle-flows) |
| `selah_test_companion` | a field and a companion (`initialize_companion`) coupled both ways: bitwise one state in every form, both particle layouts, active extent within a capacity, rebuild, the coupled orders | 92 (72 in R4P, without the orders) | [C8](./contracts/companion) |
| `selah_test_rk_particles` | `imag_axis_bound`, `real_axis_bound` against closed forms and computed values; gyration $w_n = R^n w_0$ on a companion; stability at the bound; the $E\times B$ drift kept | 119 (81 in R4P) | [C8](./contracts/companion), [A5](./accuracy/stability) |
| `selah_test_pushers` | `selah_push`: Boris's angle, speed, drift and layouts; every pusher's defining equation; force-free; relativistic drift; volume; the non-relativistic limit | 23 (19 in R4P, without the volume values) | [A8](./accuracy/pushers) |
| `selah_test_stage_current` | `lookahead` and `stage_current`: Gauss's law ($D + \sin x$) at every stage and step, every scheme; the look-ahead against the next stage; admissibility | 51 | [C9](./contracts/stage-currents) |
| `selah_test_decay` | `decay=`: a frozen source exact for $\lambda\Delta t$ up to $10^6$, $\lambda = 0$ bitwise explicit, a coupled pair's equilibrium, stability and order | 126 (108 in R4P, without the orders) | [P5](./properties/decay) |
| `selah_test_leapfrog` | the leapfrog form: `registers_needed`; `selah_leapfrog_step` in both layouts, masked and not, filtered and not, against the formulas (ghost and masked cells untouched, the flat kernel bitwise the box kernel); constant and linear sequences unchanged by the filter (ADAM's filter not); a rotation through the stepper, a companion bitwise the field; the start-up bitwise one ssp-22 step, `restart_history`, a checkpoint resumed bitwise; the queries and the axis bounds against 80-digit values | 53 | [A9](./accuracy/leapfrog), [P6](./properties/leapfrog) |
| `selah_test_stepper_ranks` | fields of rank 1 to 4, seven shapes: rank k bitwise rank 5, orders, the stage contract, stage coefficients, masks, splittings | 1784 (1469 in R4P, without the RK orders) | [A3](./accuracy/stepper-orders), [C3](./contracts/stage-contract), [C5](./contracts/device) |
| `selah_test_golden` | 6144 pinned values (v5): every Runge–Kutta scheme in every form, every splitting, every kernel; the leapfrog form, `decay=`, the stage currents, each pusher; every multistep scheme with its start-up | 118 | [C4](./contracts/golden) |
| `selah_vv_stability` | stability polynomials, axis limits (and the library's `imag_axis_bound`, `real_axis_bound` against them), SSP discs | 55 | [A5](./accuracy/stability) |
| `selah_vv_ssp_tvd` | TVD up to $\nu = C$, the SSP Runge–Kutta schemes and the SSP linear multistep ones (against the max over their levels) | 8 | [P1](./properties/ssp-tvd) |
| `selah_vv_splitting_energy` | bounded energy error for splittings, drift for Runge–Kutta | 5 | [P3](./properties/splitting-energy) |
| `selah_vv_forms` | every low-storage form on its Butcher form's solution | 6 | [C2](./contracts/forms) |
| `selah_vv_leapfrog` | four filters through the stepper, start-up included: the observed amplitude-drift, phase and global orders on an oscillation, an advection and a damped oscillation; the amplification factors against the roots of Williams's eq. (11); the three-level mean kept with $\alpha = 1/2$; stability just below `imag_axis_bound`, growth just above | 23 (7 in R4P, the mean and the stability) | [A9](./accuracy/leapfrog), [P6](./properties/leapfrog) |
| `selah_test_xfail_dq_form` | `dq` for a non-Butcher form stops the program | — | [C3](./contracts/stage-contract) |
| `selah_test_xfail_step_error` | `step_error` for a scheme without embedded weights stops the program | — | [An adaptive step](/cookbook/adaptive-step) |
| `selah_test_xfail_registers` | registers numbered from 0 stop the program | — | [C3](./contracts/stage-contract) |
| `selah_test_xfail_additive_backward` | an additive splitting with backward substeps, not declared reversible, stops the program | — | [A6](./accuracy/additive-splitting) |
| `selah_test_xfail_form` | a scheme in a form it does not have stops the program | — | [C3](./contracts/stage-contract) |
| `selah_test_xfail_leapfrog_dt` | a leapfrog step with a `dt` other than the start-up's, without `restart_history()`, stops the program | — | [Stepper: leapfrog](/reference/stepper#leapfrog) |
| `selah_test_xfail_leapfrog_decay` | `decay=` with the leapfrog form stops the program | — | [Stepper: leapfrog](/reference/stepper#leapfrog) |

The benchmarks (`src/bench/`, modes `bench-*`) are not tests: they time, they do not assert.
