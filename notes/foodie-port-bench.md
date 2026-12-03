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

## #10's phase 2: the history forms (G2, 2026-12-03)

Gate of step 2.2: the leapfrog step within 3 % of the base. The benchmark had no leapfrog operation, so the night's
step 04 adds three (leapfrog, leapfrog-raw, `ab-3`), and the base is the commit `78d90fb` with the same benchmark
file and the two leapfrog operations only (tree `e53294144cf6`, built by the night; the night's tree with the
benchmark is `0fe547f9203b`). Both on gnode01 (A30), started 3 s apart:

- job 1371417: the base;
- job 1371418: the night's step 03 tree plus the benchmark.

| operation | base (pass 1, 2, 3) | night | ratio |
|---|---|---|---|
| SELAH stepper leapfrog | 0.268, 0.268, 0.269 | 0.268, 0.268, 0.268 | 1.000, 1.000, 0.996 |
| SELAH stepper leapfrog-raw | 0.269, 0.269, 0.269 | 0.269, 0.268, 0.269 | 1.000, 0.996, 1.000 |
| SELAH stepper ab-3 multistep | — | 0.418, 0.421, 0.419 | — |

Every other operation of the benchmark is within 0.4 % of the base (Ketcheson SSP(10,4): 1.004 in all three
passes; the rest within 0.1 %). Raw logs: `notes/foodie-port-bench-data/selah_bench_stepper-137141{7,8}.log`.

## #10's phase 3 (G3, 2026-12-03)

The same pair on the tree of phase 3 (step 08, `67b668747f44`, the multistep schemes; step 09 changes tests only):
job 1371421 (the base with the benchmark, tree `e53294144cf6`) and job 1371422 (the night), gnode01, started in the
same second. Every operation within 0.65 % of the base (the largest: Ketcheson SSP(10,4) 1.006 in pass 1, the stage-1
state 1.006 in pass 3); leapfrog and leapfrog-raw 0.996 in all three passes; ab-3 0.419, 0.421, 0.419 ms. Raw logs:
`notes/foodie-port-bench-data/selah_bench_stepper-137142{1,2}.log`.

## #10's phase 4 (G4, 2026-12-03)

The base `ee5d29a` (the end of phase 3) against the night's G4 tree with one more operation, `bdf-2` with three
fixed-point iterations (tree `3c413a8afb87`): jobs 1371456 and 1371457, gnode01, started together. Every operation of
the base within 0.82 % (the largest: Ketcheson SSP(10,4) 1.006, 1.008, 1.003; leapfrog 0.996, 1.000, 1.000; ab-3 1.000,
1.000, 0.998). `bdf-2`, 3 iterations: 1.242, 1.245, 1.245 ms, 15 accesses, 506 GB/s. Raw logs:
`notes/foodie-port-bench-data/selah_bench_stepper-13714{56,57}.log`.
