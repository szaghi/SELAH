# GPU/HPC audit of 2026-12-11: SELAH's base and measurements (#15)

SELAH's companion plan to szaghi/adam#175 is szaghi/SELAH#15. This note records the base that every later gate of
the plan compares with (step 1.1), and the measurements of the later steps. The audit itself (SELAH, ELISHA, SETH,
RUTH and their ADAM consumers) lives outside the repository, in three reports: [1] `hpc-audit-1.md`, [2]
`hpc-audit-2.md` and [3] `hpc-audit-3.md`.

## 1.1 The base

The tree is the base `1c41f97` with the benchmark operations of 1.1 and the `iac-ptxinfo` varset. The library is
unchanged. medooza, NVIDIA A30 (driver 545.23.08, 1440 MHz), nvfortran 26.9 with CUDA 12.9 (`--varset iac`).

| Job | Node | Mode | What |
|---|---|---|---|
| 1372980 | gnode05 | `bench-stepper-nvf-oac` | base run 1 of `selah_bench_stepper` (49 operations, 3 passes) |
| 1372981 | gnode05 | `bench-stepper-nvf-oac` | base run 2, started with run 1 |
| 1372982 | gnode05 | `bench-nvf-oac` | `selah_bench_kernels`: the push and the dense Magnus step in both layouts |
| 1372975 | gnode25 | `tests-nvf-oac --varset iac-ptxinfo` | the device suite (57 programs, all passed) and the ptxinfo report |
| 1372976 | gnode25 | `tests-nvf-oac-r4` | the single-precision device suite (55 programs, all passed) |

The logs are in `notes/gpu-audit-bench/`.

**Noise floor.** Taking the median over the passes of each run, runs 1 and 2 agree within 0.5 % on every operation:
the worst is the `LAYOUT_V_FIRST` Newton block, at 1.005. Ops 1-41 are within 1.0 % of job 1371904 (#13 4.2, the last
recorded run); the worst is Adams-12, at 1.010. The gate asked for 3 % and 5 %.

**The operations added by 1.1** (`selah_bench_stepper`):

| Op | Operation | Accesses | Time [ms] (run 1) | For |
|---|---|---|---|---|
| 46 | lssp-5 in `FORM_LINEAR_SSP_2R`, a step | 32 | 1.937 | 2.1: the start, copy then combination, in one pass |
| 47 | dopri-54 with `fsal=.true.`, an accepted step | 46 | 4.247 | 2.3: the FSAL copy of register 8 into register 2 |
| 48 | ab-3 `dense_output` at θ = 1/2 | 11 | 0.695 | 2.4: the copy and three `axpy` in one kernel |
| 49 | `newton_solver` 5 × 5 block, `LAYOUT_V_FIRST` | 9 | 1.653 | 1.4, 3.1: op 25 in the components-first layout |

**The layout pairs:**
- **Op 49 against op 25.** Op 49 is the Newton block step with the components first. It took 1.653 ms against op 25's 1.165 ms, a
  ratio of 1.42. In `LAYOUT_V_FIRST` the cell index runs over dimension 2, so neighbouring threads are `size(y, 1)` = 5
  doubles apart.
- **The dense Magnus step of op 36** (`selah_bench_kernels`, job 1372982). `LAYOUT_V_FIRST` against `LAYOUT_V_LAST`:
  17.309 ms against 16.882 ms, a ratio of 1.025. Both run at about 29 GB/s, so the kernel is not bound by its access
  pattern (#12).

  Op 36's twin in `LAYOUT_V_FIRST` was first added to `selah_bench_stepper` as op 50. Its 10 register fields
  exhausted the A30's 24 GB, and `newton_krylov`'s registers, allocated after them, then failed with an illegal
  address in `k_residual` (jobs 1372972 and 1372973, as 1371902 had). The pair therefore moved to
  `selah_bench_kernels`.
- **The Boris push**, 2^22 particles of 8 components (`selah_bench_kernels`, job 1372982). `LAYOUT_V_FIRST`, `p(8, np)`:
  1.344 ms, 499 GB/s. `LAYOUT_V_LAST`, `p(np, 8)`: 0.824 ms, 814 GB/s. The ratio is 1.63.

**ptxinfo** (job 1372975, `-gpu=cc80,cuda12.9,ptxinfo`). Of 479 device kernels, 20 have a stack frame. Six of them are the
library's:

| Kernel | Stack [B] | Registers | Spills |
|---|---|---|---|
| `selah_magnus_dense_last` / `_first` | 12,544 | 159 / 154 | 0 |
| `selah_newton_update_block_last` / `_first` | 2,176 | 107 / 99 | 0 |
| `selah_nordsieck_k_retract` | 112 | 74 | 0 |
| `selah_nordsieck_k_predict` | 112 | 80 | 0 |

These match [1]: 2,176 B for the Newton block, from `m(16,16)` and `d(16)` per thread; 112 B for the Nordsieck
columns `a(0:13)`; 12,544 B for the Magnus dense kernel (#12's). The other 14 frames belong to the tests' own
residual kernels (16-56 B: their private window copies, see B3 of SELAH#1).

**Copy-in at the solvers' calls.** nvfortran 26.9 with `-O4 -fast -acc -gpu=cc80 -Minfo=all` reports "Possible copy in and
copy out" 8 times in `selah_anderson`, 21 times in `selah_magnus` and 29 times in `selah_newton_krylov`. All of them concern
the pointer components without `contiguous` (`regs`, `coef_d`, `a_d`, and the views `e`, `y`, `r`, `q`) passed to
explicit-shape dummies. The list is in `notes/gpu-audit-bench/minfo-copy-in-base.txt`.

**Program counts at the base** (the standing gate "program count = 1.1's + the step's new programs"):

| Build | Programs |
|---|---|
| `tests-gnu`, `tests-nvf`, `tests-intel` | 67 (60 regular, 7 expected failures) |
| `tests-gnu-r4`, `tests-nvf-r4`, `tests-intel-r4` | 63 |
| `tests-gnu-omp` | 67 |
| `tests-nvf-oac` (A30, RTX) | 57 |
| `tests-nvf-oac-r4` (A30, RTX) | 55 |

The golden file has 22624 values, every one bitwise equal in `tests-gnu`.

## Phase 2: fewer field passes (G2)

Each step was timed against the base of 1.1 (job 1372980/81's tree), base and step started together on one node, the
median over the passes; `docs/reference/performance.md` has the table.

| Step | Operation | Accesses | Ratio to the base | Bound | Jobs |
|---|---|---|---|---|---|
| 2.1 | lssp-5 | 32 → 29 | 0.915 | 0.933 | 1372990 / 1372991 |
| 2.1 | alexander-3, kc-ark-3 | 89 → 83, 105 → 99 | 0.958, 0.961 | 0.96, 0.97 | 1372990 / 1372991 |
| 2.2 | dopri-54 step_error, dense_output | 8 → 7, 9 → 8 | 0.647, 0.744 | 0.901, 0.916 | 1373007 / 1373008 |
| 2.3 | dopri-54 FSAL step | 43 → 41 (2.2's 43) | 0.866 of 2.2's | 0.982 | 1373015 / 1373016 |
| 2.4 | ab-3 dense_output | 11 → 5 | 0.541 | 0.5: missed; 0.541 accepted (owner, 2026-12-13) | 1373031 / 1373032 |
| 2.5 | ssp-43 two-register + estimate, fused_start | 28 → 26 | 0.911 | 0.96 | 1373031 / 1373033 |

Ops 1-11 (ADAM's SSP paths) stayed within 0.5 % of the base in every pair. 2.4's miss: the copy and the axpy launches
average 656 GB/s over their 11 accesses, the one-pass kernel 552 over its 5, as the history kernel of the same shape
does. Mutants: lincomb-to-alpha (2.1), term-list-negative, fsal-parity-no-flip, axpy-chain-first-slot,
fused-start-no-save (G2): 5 of 5 killed (`notes/mutation-run-2026-12-13-phase2.txt`).

The G2 gate on snapshot 09 found two tests comparing `step_error`'s esum with `==` across two calls. Under OpenMP the
order of that reduction changes from call to call. Step 10 compares esum to rounding; emax, the states and the outputs
stay bitwise.

## Phase 3: the solver kernels (G3)

The base and the tree of 3.1, 3.2 and 3.4 (jobs 1373043 and 1373044, gnode13). `docs/reference/performance.md` has
the table. ptxinfo on the A30 build (job 1373041):

| Kernel | Stack at the base [B] | Now [B] |
|---|---|---|
| Newton block, 5 × 5 (exact width) | 2,176 | 240 |
| Newton block, widths 1 and 2 / 3 / 4 | 2,176 | 0 / 96 / 160 |
| Newton block, classes up to 8 / up to 16 | 2,176 | 576 / 2,176 |
| Nordsieck `k_predict`, `k_retract` | 112 | 0 |

- **3.1** reaches 396 GB/s for the 5 × 5 block (0.817 of the base's time), short of D5's 469 (0.9 of the diagonal
  update's 521). The owner accepted 396 GB/s on 2026-12-13; D5's B, which is not bitwise, was not taken.
- **3.2** confirms [3]'s attribution: with the columns in registers Adams-12 takes 0.430 of the base's time.
- **3.3** was not kept. One pass with up to 18 reduction scalars, each sum under a guard on n, ran at about a third of
  the bandwidth of one reduction per launch: Anderson 1.109, GMRES 1.036, Magnus Krylov 1.156 of the base's time
  (jobs 1373039 and 1373040). The owner dropped the step on 2026-12-13.
- **3.4** removes the Störmer/Cowell uploads and `initial_step`'s allocations. The Krylov coefficients stay: nvfortran
  turns a firstprivate array into an `update device` per launch.

Mutants of the phase: newton-exact-pivot and nordsieck-pascal-scalar, both killed
(`notes/mutation-run-2026-12-13-phase3.txt`).

## 4.1 Host vectorisation of the box kernels

The base's host OpenMP loops are `collapse(5)` (`OMPLOOP` is `parallel do` on the host). medooza gnode15 (Ice Lake
server), `selah_bench_kernels` at 64 blocks, one pass, OMP_NUM_THREADS 1 and 8. Job 1373055: gfortran 16.2,
`bench-gnu-omp`. Job 1373056: nvfortran 26.9 `-mp`, `bench-nvf-omp`. Both ran on the node at the same time, so the two
jobs shared its memory bandwidth; the ratios compare the two loops within one run.

| Kernel, threads | gfortran collapse(5) [ms] | gfortran collapse(4) + simd [ms] | ratio | nvfortran collapse(5) | nvfortran prototype | ratio |
|---|---|---|---|---|---|---|
| axpy, 1 | 4.502 | 1.143 | 3.94 | 4.091 | 0.864 | 4.74 |
| axpy, 8 | 0.538 | 0.126 | 4.29 | 0.509 | 0.132 | 3.85 |
| stage state, 4 registers, 1 | 10.155 | 3.850 | 2.64 | 9.408 | 3.876 | 2.43 |
| stage state, 4 registers, 8 | 1.246 | 0.407 | 3.06 | 1.365 | 0.498 | 2.74 |

**The vectorisation reports** (`notes/gpu-audit-bench/vect-report-*.txt`) show the collapse(5) loops not vectorised:
- gfortran (`-fopt-info-vec-optimized`) reports no vectorised loop in `selah_kernel_axpy.INC`. It vectorises only the
  registers' inner loop of the stage state and of the update, not the cell loop.
- nvfortran (`-Minfo=vect`) prints "Loop not vectorized: data dependency" for the axpy.

[1] SELAH-5 holds on SELAH's own kernels. The prototype is at least 1.2 times faster at 8 threads with both compilers
(at least 2.7 times here), so 4.2 goes ahead.

## 4.2 Host loops: collapse(4) + simd

The library's 43 box loops without a reduction now collapse 4 loops and vectorise dimension 1 in a host OpenMP build;
the reduction loops keep collapse(5). Device builds compile the same preprocessed sources: gfortran -E with DEV_OAC
and with DEV_OMP, 62 files compared to snapshot 19, blank lines aside. Each base and 4.2 run had a node to itself
(gnode15-18 and gnode25: jobs 1373058 gfortran base, 1373059 nvfortran base, 1373062 gfortran 4.2, 1373061 nvfortran
4.2), at 64 blocks:

| Library kernel, 8 threads | gfortran base [ms] | gfortran 4.2 | speed-up | nvfortran base | nvfortran 4.2 | speed-up |
|---|---|---|---|---|---|---|
| `selah_axpy` | 0.538 | 0.116 | 4.6 | 0.507 | 0.114 | 4.4 |
| `selah_stage_state`, 4 registers | 1.248 | 0.651 | 1.9 | 1.185 | 0.482 | 2.5 |

The 4.1 gate asked for 1.2 at 8 threads with both compilers. At one thread the speed-ups are 5.1 and 1.9 with
gfortran, and 4.7 and 2.4 with nvfortran. `tests-gnu-omp` with 4 threads passes 67/67. The golden file gives 22568
of 22624 values bitwise, worst 7.8e-16; the base gives 22568 to 22596 from run to run, because of the OpenMP
reductions.

## 4.3 The caller's queue

`initialize(queue=)` (D7 = A): every library kernel that takes a box carries `async(bx%queue)`, and the stepper gives
its queue to every call's box (`box_of`). A kernel with a reduction waits for its queue before the host reads the
value. An upload waits too, and so do destroy and reallocations. OpenMP offload stays synchronous.

| Run (A30, gnode19) | Job | Result |
|---|---|---|
| tests-nvf-oac / -r4, final tree | 1373076 / 1373077 | 57/57, 55/55; both queue checks bitwise |
| bench NB = 256, snapshot 22 vs 4.3 | 1373072 / 1373073 | 0 of 49 operations past 3 %; op 50 (op 3 on queue 1) 0.989 of op 3 |
| bench NB = 2, 4.3 | 1373074 | op 3 0.066 ms, on queue 1 0.036 ms: 0.548 (bound 0.9) |
| bench NB = 2, snapshot 22 | 1373075 | op 3 0.068 ms (the synchronous step unchanged) |

The tutorial's program (chapter 9) with `queue=1_I4P` and `async(1)` on its two loops prints 5.581E-07 on the RTX
4070, the same as without the queue.

## 5.1 A stepper on the host in a device build

`initialize(on_device=.false.)` (D6 = A) gives the stepper host memory through `selah_mem` and runs its kernels on
the host: `if(bx%on_device)`, set by `box_of`.

| Run | Job | Result |
|---|---|---|
| tests-nvf-oac / -r4 | 1373082 / 1373083 | 58/58, 56/56; host instance 6743 (R8P) and 6812 (R4P) of 6912 values bitwise to the device instance, all within 1000 eps |
| nsys, `host 3` / `host 300` | 1373084 / 1373085 | the same 11 host-to-device copies (0.012 MB) and 1 cuMemAlloc in both runs (the runtime's start); no CUDA kernel |

The nsys summaries are in `gpu-audit-bench/1373084-host-instance-nsys.log` and `1373085-host-instance-nsys.log`.

## G5 The final tree against the audit base

Jobs 1373086 (base 01c) / 1373087 (final, snapshot 25's code) for `selah_bench_stepper`, and 1373088 / 1373089 for
`selah_bench_kernels`, all on gnode20 at NB = 256. The comparisons are `gpu-audit-bench/g5-stepper.cmp` and
`g5-kernels.cmp`.

- 18 stepper operations are faster: dopri-54 step_error 0.645, dopri-853 step_error 0.675, dense/hermite output
  0.743, ssp-43 two-register + estimate 0.912, Newton 5×5 0.814 (V_FIRST 0.705), Nordsieck Adams-12 0.430 and
  Adams-5 0.666, alexander-3 0.821, kc-ark-3 0.838 (by hand 0.867/0.879: the Newton kernels), lssp-5 0.904,
  dopri-54 fsal step 0.765, ab-3 dense_output 0.544.
- No operation is slower than 3 %. ADAM's operations 1-11 are within 0.994-1.000, and every kernel of
  `selah_bench_kernels` is within 3 %.
- Targets missed: 2.4 (0.544, bound 0.5) and 3.1 (D5's 469 GB/s; op 25 at 0.814 of the base); the owner accepted
  both measured values on 2026-12-13. 3.3 was not kept and the owner dropped it.
