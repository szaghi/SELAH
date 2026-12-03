# The A30 stepper benchmark across #10's phase 1 (2026-12-03)

#10's performance gate for the steps that touch the stepper or the kernels (1.3, 1.4): the existing schemes' step time
within 3 % of the base. `bench-stepper-nvf-oac --varset iac` (nvfortran 26.9, CUDA 12.9, cc80), medooza `dev-gn`,
both jobs on gnode01 (NVIDIA A30) and started within 4 s of each other:

- job 1371400: the base, 922ea3a (before #10);
- job 1371399: the tree of step 09 of the night (`71014635a2ac`, every scheme of phase 1, `step_error`, the
  linear-SSP form; step 10 changes tests only).

The raw logs are in `notes/foodie-port-bench-data/`. Pass 1 (SELAH timed first), time per step in ms:

| operation | base | night | ratio |
|---|---|---|---|
| SELAH stepper SSP(5,4) Butcher | 2.687 | 2.682 | 0.998 |
| SELAH stepper SSP(5,4) Butcher + dq fused | 2.714 | 2.707 | 0.997 |
| SELAH SSP(5,4) + dq, stage 1 on q (kernels) | 2.546 | 2.540 | 0.998 |
| SELAH stepper SSP(10,4) Butcher | 6.397 | 6.394 | 1.000 |
| SELAH stepper SSP(10,4) Ketcheson 2 registers | 2.323 | 2.310 | 0.994 |
| SELAH stepper SSP(5,4) + dq, stages_on_q | 2.545 | 2.544 | 1.000 |

Every SELAH operation is within 0.6 % of the base: the gate holds. The new forms and the error-estimate kernel
(`FORM_LINEAR_SSP_2R`, `selah_step_error`) are not in the benchmark yet.
