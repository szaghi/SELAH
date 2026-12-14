# #16 G1: the stepper benchmark, base against candidate

`SELAH_MODE=bench-stepper-nvf-oac` through `scripts/medooza/selah-tests.slurm` (`SELAH_RUN_GLOB='selah_bench_*'`), NVIDIA A30,
both jobs on gnode02, started together (2026-12-14): base job 1373527 on 196888b (before #16), candidate job 1373528
on the tree of #16's step 1.4. The median over each run's 3 passes per operation, candidate / base (the gate: every
existing operation within 3 %). No operation is new: #16 adds no register, kernel or storage form.

| # | operation | base [ms] | candidate [ms] | ratio |
|---|---|---|---|---|
| 1 | ADAM SSP(5,4) step | 4.579 | 4.556 | 0.995 |
| 2 | ADAM FLUME SSP(5,4) step + residual kernel | 4.959 | 4.935 | 0.995 |
| 3 | SELAH stepper SSP(5,4) Butcher | 2.692 | 2.683 | 0.997 |
| 4 | SELAH stepper SSP(5,4) Butcher + dq fused | 2.718 | 2.708 | 0.996 |
| 5 | SELAH SSP(5,4) + dq, stage 1 on q (kernels) | 2.549 | 2.541 | 0.997 |
| 6 | SELAH stepper SSP(10,4) Butcher | 6.404 | 6.395 | 0.999 |
| 7 | SELAH stepper SSP(10,4) Ketcheson 2 registers | 2.347 | 2.355 | 1.003 |
| 8 | SELAH SSP(5,4) + dq (kernels, the control of 5) | 2.714 | 2.704 | 0.996 |
| 9 | stage state of stage 1 (no register): u = q + 0 | 0.164 | 0.163 | 0.994 |
| 10 | copy u = q | 0.164 | 0.163 | 0.994 |
| 11 | SELAH stepper SSP(5,4) + dq, stages_on_q | 2.552 | 2.545 | 0.997 |
| 12 | SELAH stepper leapfrog | 0.269 | 0.269 | 1.000 |
| 13 | SELAH stepper leapfrog-raw | 0.269 | 0.269 | 1.000 |
| 14 | SELAH stepper ab-3 multistep | 0.420 | 0.421 | 1.002 |
| 15 | SELAH stepper bdf-2, 3 fixed-point iterations | 1.249 | 1.243 | 0.995 |
| 16 | SELAH stepper dopri-54 step_error, scalar tol | 0.928 | 0.923 | 0.995 |
| 17 | SELAH stepper dopri-54 step_error, tol per comp | 0.933 | 0.933 | 1.000 |
| 18 | SELAH stepper ssp-43 two-register + estimate | 1.683 | 1.686 | 1.002 |
| 19 | SELAH stepper ssp-43 Butcher + step_error | 3.242 | 3.222 | 0.994 |
| 20 | SELAH stepper dopri-853 step_error (first) | 0.955 | 0.951 | 0.996 |
| 21 | SELAH stepper dopri-853 step_error, second | 0.954 | 0.951 | 0.997 |
| 22 | SELAH stepper dopri-54 dense_output | 0.533 | 0.532 | 0.998 |
| 23 | SELAH stepper dopri-54 hermite_output | 0.533 | 0.532 | 0.998 |
| 24 | SELAH stepper dopri-54 step_constraint | 0.880 | 0.885 | 1.006 |
| 25 | newton_solver block 5x5 update | 0.956 | 0.972 | 1.017 |
| 26 | newton_solver diagonal perturb + update | 0.646 | 0.649 | 1.005 |
| 27 | anderson_mixing residual, 8 differences | 5.502 | 5.464 | 0.993 |
| 28 | newton_krylov GMRES(16), per Krylov iteration | 4.289 | 4.292 | 1.001 |
| 29 | nordsieck Adams 12, a step | 3.146 | 3.146 | 1.000 |
| 30 | nordsieck Adams 5, a step | 1.640 | 1.636 | 0.998 |
| 31 | nordsieck error_sums, q = 5 | 0.585 | 0.580 | 0.991 |
| 32 | nordsieck set_step, q = 12 | 1.495 | 1.495 | 1.000 |
| 33 | nystrom rkn-64, a step | 3.636 | 3.622 | 0.996 |
| 34 | stormer-8, a step | 0.709 | 0.708 | 0.999 |
| 35 | cowell-4, a step (2 stages) | 1.028 | 1.022 | 0.994 |
| 36 | magnus cf4-2 dense 5 x 5, a step | 17.186 | 17.146 | 0.998 |
| 37 | magnus cf4-2 Krylov, a step | 86.198 | 85.542 | 0.992 |
| 38 | SELAH stepper alexander-3, 2 Newton 5x5 / stage | 8.429 | 8.480 | 1.006 |
| 39 | kernels alexander-3, the same by hand | 8.887 | 8.939 | 1.006 |
| 40 | SELAH stepper kc-ark-3, 2 Newton 5x5 / stage | 9.279 | 9.339 | 1.006 |
| 41 | kernels kc-ark-3, the same by hand | 9.738 | 9.806 | 1.007 |
| 42 | SELAH stepper lsrk-54 Williamson 2N | 1.298 | 1.297 | 0.999 |
| 43 | SELAH stepper kcl-54-2r KCL 2R+ + estimate | 3.459 | 3.456 | 0.999 |
| 44 | SELAH stepper rdpk-54-3s 3S* + estimate | 4.702 | 4.702 | 1.000 |
| 45 | SELAH stepper rkc2-16 RKC | 5.134 | 5.132 | 1.000 |
| 46 | SELAH stepper lssp-5 linear SSP 2R | 1.775 | 1.788 | 1.007 |
| 47 | SELAH stepper dopri-54 step, fsal=.true. | 3.254 | 3.248 | 0.998 |
| 48 | SELAH stepper ab-3 dense_output | 0.382 | 0.380 | 0.995 |
| 49 | newton_solver block 5x5 update, V_FIRST | 1.180 | 1.191 | 1.009 |
| 50 | SELAH stepper SSP(5,4) Butcher, queue 1 | 2.657 | 2.652 | 0.998 |

50 operations, passes 3-3 / 3-3; worst ratio 1.017 (newton_solver block 5x5 update); past 3 %: 0 []
