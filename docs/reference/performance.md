---
title: Performance
icon: cpu-gpu
---

# Performance

SELAH's kernels, and whole steps through the [stepper](./stepper), against ADAM's FNL kernels, the code they were carved from, on an NVIDIA A30 (medooza, driver 575.51.03,
nvfortran 26.9, OpenACC `-gpu=cc80,cuda12.9`). The programs are `src/bench/selah_bench_kernels.F90` (kernels, M3) and
`src/bench/selah_bench_stepper.F90` (whole steps, M5). The method and every job are in `notes/m3-bench.md` and
`notes/m5-bench.md` of the repository.

## Setup

- **Field:** 5 components, 16³ interior cells with 3 ghost cells, 256 blocks, in ADAM's device layout; 109 MB per field.
- **Timing:** every launch is synchronous: `!$acc wait` before `system_clock`.
  - First, an unreported warm-up pass of every operation.
  - Then 3 passes, alternating which side is timed first.
  - Each operation: the median of 7 trials of 20 launches.
- **Bandwidth reference:** a STREAM triad over arrays the size of one field, **816 GB/s**.

## Results

![SELAH against ADAM, kernel by kernel](/guide/perf-kernels.png)

| Operation | SELAH/ADAM | SELAH [GB/s] | of triad |
|---|---|---|---|
| stage state (stage 5 of SSP(5,4)) | 0.969 | 536 | 0.66 |
| step update (5 registers) | 0.995 | 504 | 0.62 |
| copy of a residual into a register | 0.995 | 513 | 0.63 |
| two-register stage | 1.001 | 763 | 0.93 |
| stage state, masked | 1.002–1.014 | 491 | 0.60 |
| step update fused with the step residual | — | 550 | 0.67 |
| **whole SSP(5,4) step** | **0.795** | 427 | 0.52 |

**Per kernel, SELAH matches ADAM**, to within 3%. **On a whole step SELAH is 20% faster.** It builds each stage state
directly from the solution: 37 field accesses per step, against ADAM's 47, which first copy the solution into every
stage buffer (M3 counted 43: the in-place stage also reads its buffer). The time ratio, 0.795, sits on the access
ratio, 0.787. This row still copies each residual into its register, as ADAM does; the stepper (below) does not.

**Neither code reaches 80% of the triad.** The kernels stream 6 to 8 arrays over the interior of each block, a gap
every 256 contiguous values; the triad streams 3 contiguous arrays.

## Whole steps through the stepper

![Whole steps on the A30](/guide/perf-steps.png)

*Time per step and field accesses per step, job 1368116 (pass 2): ADAM in brown, SELAH in blue.*

The stepper driven as a solver drives it, the residual left in its register (the caller's work, the same on both sides).
Field accesses per step over the interior, counted from the code before the runs; job 1368100.

| Step | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| ADAM SSP(5,4) | 47 | 4.569 | 432 |
| ADAM FLUME SSP(5,4) + its step residual kernel | 53 | 4.948 | 449 |
| SELAH stepper SSP(5,4), Butcher | 27 | 2.688 | 421 |
| SELAH stepper SSP(5,4), Butcher, step residual fused | 28 | 2.714 | 433 |
| the same, `stages_on_q=.true.` (stage 1 evaluated on q; job 1368116) | 26 | 2.552 | 427 |
| SELAH stepper SSP(10,4), Butcher | 77 | 6.399 | 505 |
| SELAH stepper SSP(10,4), Ketcheson's two registers | 39 | 2.322 | 705 |

- **With the step residual, a SELAH step costs 0.548 of ADAM FLUME's** (accesses: 0.528); without it, 0.588 of
  ADAM's (0.574). Three passes of the field are gone: the copy of the solution into every stage buffer, the copy of
  every residual into its register (the caller writes it in place, into `rhs_register()`), and the rereading of every
  stage for the step residual (fused into the update).
- **The stepper costs nothing**: the same kernels called without it take 0.999 of the time.
- **Or no copy at all.** With `stages_on_q=.true.` the caller evaluates stage 1 on `q` and the stepper skips the
  copy: 0.940 of the step, 0.515 of ADAM FLUME's (see [Stepper](./stepper#stages-on-q)).
- **The state of the first stage is a copy.** The summing kernel with nothing to sum ran at 0.57 of a copy's speed;
  `selah_stage_state` now hands that case to the copy kernel, which made the SSP(5,4) step 4.3% faster.

**SSP(10,4) in two registers.** Its kernels stream 3 or 4 arrays and reach 0.86 of the triad, so it costs 0.363 of the
Butcher form of the same scheme, below its access ratio (0.506). At equal simulated time, with the time step at the
SSP limit (coefficient 6 against SSP(5,4)'s 1.508), against SSP(5,4):

| | SSP(10,4) Ketcheson / SSP(5,4) Butcher |
|---|---|
| integrator time | 0.217 |
| residual evaluations | 0.503 |
| stored fields (with q) | 3 / 7 |

A solver's ratio lies between the first two rows, by the share of its step the residual takes. Where accuracy rather
than the SSP limit sets the step, this comparison does not apply; it has not been measured.

## The history forms

The leapfrog and the multistep form keep their history across steps ([Stepper: the history](./stepper#the-history)).
Jobs 1371417 (the base, `78d90fb`, with these two operations added to the benchmark) and 1371418 (the night of #10's
phase 2), both on gnode01 and started 3 s apart; pass 2:

| Step | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| SELAH stepper, leapfrog (h, r and q read; h and q written) | 5 | 0.268 | 782 |
| SELAH stepper, leapfrog-raw (the filter in the same pass) | 5 | 0.268 | 782 |
| SELAH stepper, `ab-3` (q and the 3 residual levels read, q written) | 5 | 0.421 | 498 |

- **The leapfrog did not move** when its history went onto the shared bookkeeping: 1.000, 0.996 and 1.000 of the
  base over the three passes, and every other operation of the benchmark within 0.4 % of it.
- **A multistep step is one pass.** `ab-3` reads each level once and writes `q` once; nothing is copied and no residual
  is evaluated again. Its sum runs through the ring's slot table (the order of the levels, whatever slot holds each),
  as the Butcher kernels sum their registers, and at their speed (SSP(5,4) Butcher: 421 GB/s); the leapfrog's kernel,
  with fixed arrays, streams at 0.96 of the triad (816 GB/s), `ab-3` at 0.61. The start-up steps (two `ssp-22` steps
  for `ab-3`) are not timed.
- **The fixed-point stages** (#10's phase 4; jobs 1371456, the base `ee5d29a`, and 1371457, the night's tree with the
  operation, gnode01, started together). `bdf-2` with 3 iterations: $E$ (q and $U^{n-1}$ read, $E$ written), the first
  iterate ($q$, $E$, $R^n$ read, the stage register written), one iteration in place by `selah_lincomb` ($E$ and the
  residual read, written), the update ($q$, $E$, the residual read, $U^n$ saved, $q$ written): 15 accesses, 1.245 ms,
  505 GB/s, the speed of `ab-3`; an iteration past the first costs 3 accesses. Every other operation within 0.82 % of
  the base over the three passes (the largest, Ketcheson SSP(10,4), 1.008 in pass 2).

## The error estimate

#11's phase 1 gave `step_error` a tolerance per component (a second variant of its kernel, the scalar one unchanged).
Jobs 1371468 (the base, `30756de`) and 1371469 (the night's tree, with two benchmark operations added), gnode01,
started together; `dopri-54`'s `step_error` after the stages of one step, the 7 residuals and $q$ read, nothing
written:

| Operation | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| `step_error`, scalar tolerances | 8 | 1.438 | 233 |
| `step_error`, a tolerance per component | 8 | 1.438 | 233 |

- **The component costs nothing.** The cell's component, $i_1 + (i_5 - i_1) v_l + o$, and two reads of five-entry
  arrays add no time on the A30 (on the host CPU, 0.345 against 0.305 ms).
- **A reduction, not a stream.** Three reductions (a max, two sums) over a read-only pass run at 233 GB/s, half the
  update's 433: the kernel waits for its reductions. It runs once per step attempt.
- **Nothing else moved.** Every other operation within 1.04 % of the base over the three passes (Ketcheson SSP(10,4)
  and `ab-3`, 1.010 in pass 2).

#11's phase 2 added an error estimate in low storage and a second estimate. Jobs 1371491 (the base, `372e5c8`) and
1371492 (the phase's tree, four benchmark operations added; 1371483 and 1371484 the same on its first snapshot),
gnode01, started together, the median of three passes:

| Operation | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| `ssp-43`, two-register form and its error accumulator: a whole step and `step_error` | 28 | 1.833 | 641 |
| `ssp-43`, Butcher form: a whole step and `step_error` | 25 | 3.225 | 325 |
| `dopri-853` `step_error`, the first estimate: the 12 residuals and $q$ read | 13 | 1.406 | 388 |
| `dopri-853` `step_error`, the second (`second=.true.`): the same reads | 13 | 1.407 | 388 |

- **Fewer registers, faster.** The two-register `ssp-43` needs 3 registers instead of 5, and its step with the error
  estimate takes 57 % of the Butcher form's time: its stage kernel fuses the accumulation, every access a stream, while
  the Butcher form's estimate is a pass of reductions of its own.
- **The second estimate costs a pass.** It reads what the first read: a pair that needs both pays two passes of
  reductions (a fused kernel of the two would read the registers once).
- **Nothing else moved.** Every existing operation within 0.37 % of the base (Ketcheson SSP(10,4), 1.0035); the
  one-estimate `step_error` of `dopri-54` 1.436 ms against 1.437.

## Dense output, the implicit-stage solvers, the constraints

#11's phases 3 and 4. Jobs 1371514 (the base, `9bb5f7e`) and 1371515 (the night's tree, seven benchmark operations
added), gnode01, started together, the median of three passes (`notes/methods-bench-phase34/`):

| Operation | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| `dense_output`, `dopri-54` at $\theta = 1/2$: $q$ and the 7 residuals read, $u$ written | 9 | 0.715 | 528 |
| `hermite_output`, `dopri-54`: the same, by the stage-state kernel | 9 | 0.715 | 528 |
| `step_constraint`, `dopri-54`, every component $\ge 0$: $q$ and the 7 residuals read | 8 | 0.881 | 381 |
| `newton_solver`, a 5 × 5 block per cell: $E$, $R$, $U$ and 5 columns read, $U$ written | 9 | 1.152 | 327 |
| `newton_solver`, diagonal: `perturb` and `update` | 8 | 0.642 | 522 |
| `anderson_mixing%residual`, 8 differences held: the kernel and the 18 sums | 43 | 5.488 | 329 |
| `newton_krylov`, GMRES(16), per Krylov iteration (with the caller's residual) | 42 | 4.260 | 414 |

- **Dense output is a stage state.** Both outputs run the stage-state kernel at 528 GB/s, the rate of the stepper's
  own stage states (536 GB/s for SSP(5,4)'s stage 5 above).
- **The Newton block pays its LU.** 5 × 5 elimination per cell in registers holds it at 327 GB/s; the diagonal form,
  two streaming kernels, runs at 522.
- **Reductions, not streams.** `step_constraint` (one min over a read-only pass) and Anderson's sums (18 dot products,
  each a launch with its reduction) run at 330 to 380 GB/s, like `step_error`'s 233 to 388: the kernels wait for their
  reductions. A Krylov iteration mixes both, 414 GB/s on average over the cycle.
- **Nothing else moved.** Every existing operation within 0.43 % of the base (Ketcheson SSP(10,4), 1.0039).

## The Nordsieck form

#11's phase 5. Jobs 1371520 (the base, `60c67ec`) and 1371521 (the phase's tree, four benchmark operations added),
gnode01, started together, the median of three passes (`notes/methods-bench-phase56/`):

| Operation | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| `nordsieck_stepper`, Adams 12, a step: the prediction, the second stage's state, the correction | 58 | 7.290 | 334 |
| `nordsieck_stepper`, Adams 5, a step | 30 | 2.467 | 510 |
| `error_sums` at order 5: five reductions over a read-only pass | 5 | 0.580 | 362 |
| `set_step` at order 12: the 12 columns and $\Delta$ rescaled | 26 | 1.494 | 730 |

- **A step streams its columns twice.** The prediction reads and writes every column, the correction too: an
  Adams-5 step moves 30 fields at 510 GB/s, the rate of the stepper's own kernels; at order 12 the 13
  columns held per cell bring it to 334 GB/s.
- **A change of step is cheap.** The rescaling streams the columns once at 730 GB/s, near the triad, and needs no
  reduction: the step can change between any two steps.
- **Nothing else moved.** Every existing operation within 0.43 % of the base.

## Second-order systems

#11's phase 6. Jobs 1371560 (the base, `60c67ec`) and 1371561 (the phase's tree, three benchmark operations added),
gnode01, started together, the median of three passes (`notes/methods-bench-phase56/`); the forces are the caller's
work and left out:

| Operation | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| `nystrom_stepper` `rkn-64`, a step: six stage states from $q$, $p$ and the forces before them, then $q$ and $p$ | 43 | 3.631 | 497 |
| `stormer_stepper` `stormer-8`, a step: eight forces, $q$ and $y_{n-1}$ read, $q$ and $y_{n-1}$ written | 12 | 0.715 | 704 |
| `stormer_stepper` `cowell-4`, a step of two stages: $E$, the stage state, $y_{n-1}$, $q = E + \gamma R$ | 15 | 1.028 | 612 |

- **One field, not two.** A Nyström step holds $q$, $p$ and one force per stage; the first-order form of the same
  system holds a state twice as large in every register. `rkn-64` streams its 43 field accesses at 497 GB/s, the
  rate of the stepper's Butcher steps.
- **A multistep step is one pass.** `stormer-8` reads its ring and writes $q$ and $y_{n-1}$ in one kernel, at 704
  GB/s, near the triad; Cowell's implicit stage adds three short passes.
- **Nothing else moved.** Every existing operation within 0.87 % of the base.

## Magnus integrators

#6's G2. Jobs 1371596 (the base, v0.5.0, `71150e4`) and 1371597 (the night's tree, two benchmark operations added),
gnode02, started together, the median of three passes (`notes/magnus-bench/`); the blocks and the operator are the
caller's work and left out:

| Operation | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| `magnus_stepper` `cf4-2`, the dense action, $5 \times 5$ blocks: the blocks at 2 nodes and $q$ read, $q$ written | 12 | 17.149 | 29 |
| `magnus_stepper` `cf4-2`, the Krylov action, a step: a pointwise rotation, $h\lambda$ up to 1.94, 13 iterations per exponential | 787 | 85.624 | 385 |
| the dense action at $h = 2.6$ (op 51, #12): the exponentials' norms 2.50 and 4.00, two squarings each (job 1373540) | 12 | 19.781 | 25 |

![The dense Magnus action through the steps of #12, on the A30](/guide/perf-magnus.png)

*The dense action's time per step through the steps of #12, the median of three passes: before #12 (job 1373665),
after 2.1 (1373564) and 2.2 (1373566), both gnode01, and after 2.4 (1373666, gnode24); the dashed line is an `ssp-54`
step on 2.4's run (`docs/scripts/make_performance_figures.py`, from `notes/magnus-bench/`).*

- **The dense action is bound by the latency of its local memory** (#12 1.1, `notes/magnus-dense-gpu.md`). Each cell
  makes two exponentials of a $5 \times 5$ block (the Padé approximant of degree 8: five products, an elimination, the
  squarings) in six work arrays of $16 \times 16$ private to the thread, whatever the block's size: a 12,544-byte stack
  frame and 159 registers (ptxinfo). Nsight Compute on the A30 (jobs 1373541–1373553): the occupancy is 18.75 %,
  limited by the registers; 63 % of the stall cycles wait on local-memory loads; the issue slots are 21.5 % busy, the
  FP64 pipe 7.1 % (0.32 TFLOP/s), DRAM 39 % (the frames, 13 GB over $2^{20}$ threads, are written back past the L2).
  Neither the arithmetic nor the field traffic binds it. Op 36 took 17.167 ms again in job 1373540 (17.149 here), six
  times an `ssp-54` step's 2.7 ms.
- **The degree from the norm** (#12 2.1, jobs 1373563 base and 1373564, gnode01, started together, the median of three
  passes). Op 36's blocks ($\lVert X\rVert_1 \approx 10^{-3}$) take degree 3, two products instead of five: 17.176 ms
  to 10.337 ms (0.602). Op 51's ($\lVert X\rVert_1$ = 2.50, 4.00) take degree 9 with one squaring instead of degree 8
  with two: 19.786 ms to 18.135 ms (0.917). Every other operation within 0.7 %. The stack frame is unchanged
  (12,544 B; 204 registers), so the kernel stays bound by its local memory.
- **The work sized to the block** (#12 2.2, jobs 1373565 base and 1373566): $X^8$'s entries go straight into $V$ and
  $W$ (five work matrices, not six), and the kernel is instantiated for blocks of at most 4, 8 and 16. The 5 × 5
  blocks' frame falls from 12,544 B to 2,688 B (704 B with no spill at $n \le 4$), the arithmetic unchanged (the golden
  values bit for bit against 2.1), but op 36 moves only to 10.238 ms (0.596 of the base) and op 51 to 17.369 ms
  (0.877): 192 to 195 registers a thread still hold the occupancy down.
- **A cooperative kernel, not adopted** (#12 2.3, jobs 1373567 and 1373568): a gang of 32 lanes per cell, the
  matrices' entries across the lanes. It is correct (every Magnus check on the RTX 4070) but 2.5 times slower than
  the base on the A30 (op 36 42.8 ms): a synchronisation after every matrix step and the scalar steps gang-redundant
  (`notes/magnus-dense-gpu.md`, its source in `notes/magnus-dense-coop/`).
- **Blocks of a fixed size in registers** (#12 2.4, OpenACC only, D4; jobs 1373657 base and 1373659, gnode24, the
  median of three passes). On the OpenACC device a kernel per exact block size 2 to 5 makes every loop bound a
  constant: X formed with the nodes' loop outermost, the elimination's columns and the back substitution's rows
  unrolled by the preprocessor, X formed again before $U$ instead of kept live. nvfortran then keeps the cell's
  matrices in registers: the 5 × 5 kernel's frame falls from 2,688 B to 56 B (spills only, 255 registers), none at
  $n \le 4$. Op 36 takes **1.520 ms** (0.149 of 2.2's 10.193; 11.3 times faster than the 17.17 ms before #12) and op 51
  **2.108 ms** (0.122), every other operation within 0.8 %: #12's D3 (4.0 ms, 9.9 ms) is met. From $n = 6$ the
  matrices no longer fit (kilobytes of spills), so blocks of 6 to 16 keep the class kernels; the host and the OpenMP
  offload builds keep them for every size.
- **#12's G2** (jobs 1373664 at v0.5.1, 1373665 at 1.1, `9aac013`, and 1373666 on 2.4's tree, gnode24, the median
  of three passes): against 1.1, op 36 17.196 -> **1.536 ms** (0.089) and op 51 19.782 -> **2.099 ms** (0.106), the
  other 49 operations within 0.6 %; against v0.5.1, op 36 0.089 and the other 36 operations it shares within 1.2 %.
  The dense action now takes 0.57 of an `ssp-54` step's 2.7 ms (D3 asked for 1.5).
- **The Krylov action costs a stepper step per iteration.** 26 iterations a step at 3.3 ms each, 385 GB/s: every
  iteration streams the basis for its inner products and its subtraction (the sums one launch each, with their
  reduction), so the cost grows as $i^2$ within a sub-step, and a smaller tolerance or a shorter step pays in
  iterations. The benchmark counts the accesses from the iterations it measures: they follow the spectrum (13 per
  exponential with 256 blocks, $\lambda$ up to 97; 11 with 2 blocks, $\lambda$ up to 51).
- **Nothing else moved.** Every existing operation within 1.65 % of the base (`newton_solver`'s $5 \times 5$ blocks,
  1.0165; Adams 12, 1.0102; every other within 1 %).

## Extrapolation against the classical tableaux

#18 1.4. Job 1373562 (gnode01, the A30, `selah_bench_stepper 256 3 wp`, `notes/extrapolation-bench/`): the logistic
equation $u' = \lambda u(1 - u)$ on the benchmark's field, $\lambda$ from 5 to 9.3 per value, $u(0) = 1/2$, to $t = 1$
(exact solution known), in the Butcher form. Per scheme: the time of a step, the integrator alone and with the
residual (2 accesses a stage), the median of three passes; the step count $n^*$ that meets each accuracy (log-log
between the counts $2^{m/4}$ that bracket it) and the time to it, $n^*$ steps with the residual.

| Scheme | Stages | Accesses | Step, integrator [ms] | Step, with residual [ms] | $10^{-6}$: $n^*$, ms | $10^{-9}$: $n^*$, ms | $10^{-12}$: $n^*$, ms |
|---|---|---|---|---|---|---|---|
| `euler-ex-6` | 16 | 82 | 6.531 | 9.311 | 7.7, 71.5 | 21.8, 203.1 | 66.5, 619.3 |
| `midpoint-ex-6` | 10 | 40 | 3.719 | 5.441 | 7.6, 41.3 | 21.6, 117.7 | 66.1, 359.6 |
| `butcher-6` | 7 | 38 | 3.201 | 4.428 | 9.3, 41.2 | 26.8, 118.8 | 82.2, 364.1 |
| `midpoint-ex-8` | 17 | 74 | 6.390 | 9.371 | 5.0, 46.5 | 10.6, 99.2 | 23.8, 223.0 |
| `cooper-verner-8` | 11 | 66 | 5.186 | 7.122 | 6.2, 44.0 | 13.7, 97.7 | 31.4, 223.5 |

- **Midpoint extrapolation matches the classical tableau of its order.** `midpoint-ex-6` reaches each accuracy in the
  time of `butcher-6` (within 1.3 %), `midpoint-ex-8` in that of `cooper-verner-8` at $10^{-9}$ and $10^{-12}$ (within
  1.5 %; 6 % slower at $10^{-6}$): more stages per step, fewer steps. Euler extrapolation takes 1.7 times `butcher-6`'s time: its order-6 chains need 16 stages for the
  step count of midpoint's 10.
- **The Butcher form streams the chains' sparse rows.** The stage sums skip zero coefficients (#15 2.2), so
  `euler-ex-6` makes 82 accesses a step, not the 168 of a full lower triangle that `notes/extrapolation.md` assumed:
  its estimate of 14 ms becomes 6.8 ms at the same rates, and the step takes 6.53 ms (4 % below). Every scheme above
  runs at 450 to 530 GB/s of interior traffic, the rate of the stepper's other Butcher steps.
- **What a chain form could still gain.** The note's chain form, 68 accesses for `euler-ex-6` and 65 for
  `midpoint-ex-8` at the fused kernels' 808 GB/s, estimates about 3.5 ms for the integrator's step, half of the
  measured Butcher step. With the residual unchanged, `midpoint-ex-8` would reach $10^{-12}$ in about 154 ms against
  `cooper-verner-8`'s 224 ms. It is an estimate, not a measurement; whether to build the form (#14 D9 option B) is the
  owner's decision ([Schemes: extrapolation](/reference/schemes#extrapolation)).

## The DIRK stages

#13's G2. Jobs 1371796 (the base, `50fae7a`, after v0.5.1) and 1371797 (the tree of #13's phase 2, `1cba78bf5183`),
gnode02, started together, the median of three passes (`notes/dirk-bench/`): the stepper's implicit stages added no
cost to the explicit ones, every one of the 37 operations within 0.85 % of the base. The implicit stages' own cost
(the stage state, $E_i$'s copy, the recovered derivative) is measured with the IMEX stages in #13's phase 4.

## The implicit and IMEX stages

#13's 4.2. Jobs 1371903 (the base, `9cd78c6`, the DIRK schemes of #13's phase 2) and 1371904 (the tree with the IMEX
pairs and their low-storage form), gnode01, started together, the median of three passes (`notes/imex-bench/`). Every
one of the 37 earlier operations stays within 0.71 % of the base. Two whole steps join them, each through the stepper
and by hand, with the implicit stages solved by two `newton_solver` 5 × 5 updates from $E_i$ (the residual left in its
register, the caller's work, not timed):

| Operation | Accesses | Time [ms] | GB/s | the stepper's kernels alone |
|---|---|---|---|---|
| `alexander-3` (SDIRK3), through the stepper | 89 | 10.145 | 368 | 35 accesses, 3.155 ms, 465 GB/s |
| the same kernels and updates by hand | 89 | 10.141 | 368 | |
| `kc-ark-3` (ARK3, the IMEX pair), through the stepper | 105 | 10.962 | 402 | 51 accesses, 3.972 ms, 539 GB/s |
| the same by hand | 105 | 10.958 | 402 | |

- **The stepper adds nothing to an implicit step.** Through the stepper and by hand the steps take the same time,
  within 0.1 % in each pass: the stage states, $E_i$'s copy, the recovered derivatives and the update are the stepper's
  kernels, and the bookkeeping between them costs nothing measurable.
- **The solver dominates.** The six Newton updates take 6 × 1.165 ms of each step, at 324 GB/s, the block LU per
  cell; the stepper's own kernels, the step less those updates, run at 465 and 539 GB/s, within the explicit stepper's
  range (421–705).
- **An IMEX stage costs its extra register pass.** `kc-ark-3`'s stage states sum both tableaux' derivatives,
  interleaved, in one pass of the stage-state kernel: $2(i - 1)$ registers at stage $i$, against a DIRK's $i - 1$.


## The fully implicit solve

#17's 2.2: `newton_firk_update`, the per-cell step behind `stepper%solve_iteration`, keeps its blocks in registers.
A30 build with the device compiler's report (`--varset iac-ptxinfo`, CUDA 12.9, job 1373796, the tree of 2.2): every
kernel's stack frame and registers, both layouts, against the real Newton block of the same build (#15 3.1):

| Block width | complex kernel, 2 stages: stack [B], registers | 3 stages (real + complex): stack [B], registers | 4 stages (two complex, #19): stack [B], registers | Newton block: stack [B], registers | Newton block unrolled (job 1374072): stack [B], registers |
|---|---|---|---|---|---|
| 1 | 0, 62–68 | 0, 68–69 | 0, 76 | 0, 44 | 0, 44 |
| 2 | 0, 78–94 | 0, 86–87 | 0, 100–103 | 0, 54–55 | 0, 54–55 |
| 3 | 0, 96–99 | 0, 109–115 | 0, 137–139 | 96, 100–104 | 0, 66–68 |
| 4 | 0, 125–130 | 0, 141–144 | 0, 182–188 | 160, 102–108 | 0, 86 |
| 5 | 0, 164 | 0, 184–186 | 0, 242–244 | 240, 106–108 | 0, 114 |
| up to 8 | exact 6 / 7 / 8 (job 1374155): 0 / 0 / 344–544, 240–255 | exact 6 / 7 / 8: 0 / 184 / 552–584, 254–255 | exact 6 / 7 / 8: 184–216 / 592–632 / 1,176–1,200, 255 | 576, 102–107 | exact 6 / 7 / 8 (job 1374087): 0, 150 / 186–198 / 224–226 |
| up to 16 | exact 9–10 / 11 / 12 / 13 (job 1374157, `LAYOUT_V_LAST`): 1,072–1,760 / 2,144 / 2,824 / 3,448, 255; the class (14–16) 4,352, 208 | exact 9 / 10 / 11: 976 / 1,384 / 2,304, 255; the class (12–16) 6,528, 180 | exact 9 / 10: 2,160 / 2,904, 255; the class (11–16) 6,656, 182 | 2,176, 102–107 | exact 9 / 10 / 11–14 (job 1374103): 0 / 56–120 / 456–1,648, 244–255; the class (15, 16) 2,176, 104–107 |

- **No local memory at the exact widths.** The elimination's columns and rows unrolled by the preprocessor (#12 2.4's
  form) leave every index a constant, so the real and complex blocks stay in registers, at most 186 of the 255: 2.2's
  gate (0 B at widths 1 and 2, at most the Newton block's 96 / 160 / 240 B at 3 to 5) holds with D4's `complex(R_P)`
  blocks at every width, and the real $2m \times 2m$ form (D4's B) was not needed.
- **The Newton block now shares the elimination** (the last column; [below](#the-newton-block-unrolled)): with
  `selah_kernel_newton_lu.INC` its frames at widths 3 to 5 go from 96 / 160 / 240 B to 0 B, for fewer registers at
  widths 3 and 4.
- **Four stages fit too** (#19's 2.2, job 1373960, the same build's report). The two complex blocks formed one after the
  other from $-J$ kept in registers (#19's D3 = A) leave no frame at widths 1 to 5, for 76 to 244 registers: at width 5
  eleven short of the 255, about 12 % occupancy. #19's gate (0 B at widths 1 and 2, at most the Newton block's at 3 to
  5) holds without re-reading $J$ (D3's C).
- **The prototype's 720 B is gone.** `notes/fully-implicit-ptx.F90` measured 0 B and 110 registers at $m = 2$, 720 B at
  $m = 5$ for its loop form; the unrolled kernel has 0 B at $m = 5$ for 50 % more registers (fewer threads per SM: 29 %
  occupancy at 110 registers, about 17 % at 186).
- **The class 16 spills** its private arrays to local memory, as the Newton block's does. Above width 5 the fully
  implicit kernels now have exact instances too ([below](#beyond-width-5)), like the real Newton block
  ([its section](#the-newton-block-unrolled)).

### Beyond width 5

The night of 2026-12-17 gave the fully implicit kernels exact instances above width 5: first up to width 10 with 2
stages and up to 8 with 3 and 4 (the class "up to 8" gone, the class 16 above), then up to 13, 11 and 10 (below). Their frames (the table above) stay below the
class's 1,152 to 1,792 B, and at constant offsets. `selah_bench_newton`'s second table times one `newton_firk_update`
per width and layout (`gauss-2`, `radau-iia-3`, `radau-iia-4`; Z, R, Y and $J$'s columns about 2 GB; jobs 1374151, the
base `710d5dd` with the benchmark, and 1374152, gnode18):

| Stages (scheme) | Width | `LAYOUT_V_LAST`: class → exact [ms] (ratio) | `LAYOUT_V_FIRST`: class → exact [ms] (ratio) |
|---|---|---|---|
| 2 (`gauss-2`) | 6 | 12.03 → 4.71 (0.39) | 11.21 → 3.98 (0.35) |
| 2 (`gauss-2`) | 7 | 15.17 → 4.47 (0.29) | 16.73 → 4.07 (0.24) |
| 2 (`gauss-2`) | 8 | 19.38 → 10.91 (0.56) | 19.74 → 7.75 (0.39) |
| 2 (`gauss-2`) | 9 | 23.83 → 18.08 (0.76) | 26.06 → 18.52 (0.71) |
| 2 (`gauss-2`) | 10 | 29.64 → 21.09 (0.71) | 35.05 → 21.40 (0.61) |
| 3 (`radau-iia-3`) | 6 | 16.87 → 4.68 (0.28) | 17.57 → 4.36 (0.25) |
| 3 (`radau-iia-3`) | 7 | 21.50 → 7.44 (0.35) | 23.65 → 5.40 (0.23) |
| 3 (`radau-iia-3`) | 8 | 24.56 → 16.02 (0.65) | 27.12 → 16.88 (0.62) |
| 4 (`radau-iia-4`) | 6 | 16.75 → 12.54 (0.75) | 18.35 → 12.70 (0.69) |
| 4 (`radau-iia-4`) | 7 | 23.65 → 17.01 (0.72) | 26.03 → 17.68 (0.68) |
| 4 (`radau-iia-4`) | 8 | 28.93 → 21.60 (0.75) | 30.30 → 21.77 (0.72) |

- **Two stages at widths 6 and 7 and three stages at width 6 run 2.6 to 4.2 times faster**, with no frame. The spilling
  instances still beat the class: 1.3 to 2.6 times at widths 8 to 10 with 2 stages; 2.9 to 4.3 times at width 7 (a
  184 B frame) and 1.5 to 1.6 times at width 8 with 3; 1.3 to 1.5 times at widths 6 to 8 with 4 (two complex blocks
  spill first). Widths 1 to 5 and 16 are unchanged.
- **The same rounding story** as the Newton block: gfortran gives the class kernel's results bit for bit (widths 5 to
  11, one update per scheme, width and layout compared by its bits); nvfortran and ifx differ at the new exact widths
  by at most $1.9\cdot10^{-16}$ of the update's largest value.

**Further** (the same night, step 02). Exact instances past those widths, against the class 16, both built and timed in
one job on one node (job 1374161, gnode16; the trees alternated, A B A B, the lower of each tree's two passes):

| Stages (scheme) | Width | `LAYOUT_V_LAST`: class → exact [ms] (ratio) | `LAYOUT_V_FIRST`: class → exact [ms] (ratio) | Kept |
|---|---|---|---|---|
| 2 (`gauss-2`) | 11 | 34.94 → 25.84 (0.74) | 40.75 → 24.80 (0.61) | exact |
| 2 (`gauss-2`) | 12 | 39.54 → 32.65 (0.83) | 41.48 → 30.84 (0.74) | exact |
| 2 (`gauss-2`) | 13 | 44.51 → 41.00 (0.92) | 50.24 → 38.79 (0.77) | exact |
| 2 (`gauss-2`) | 14 | 49.48 → 76.98 (1.56) | 56.12 → 83.00 (1.48) | class |
| 3 (`radau-iia-3`) | 9 | 30.46 → 19.46 (0.64) | 34.25 → 20.44 (0.60) | exact |
| 3 (`radau-iia-3`) | 10 | 36.60 → 23.65 (0.65) | 44.01 → 24.57 (0.56) | exact |
| 3 (`radau-iia-3`) | 11 | 47.62 → 27.81 (0.58) | 54.01 → 29.19 (0.54) | exact |
| 3 (`radau-iia-3`) | 12 | 55.44 → 60.72 (1.09) | 57.70 → 62.90 (1.09) | class |
| 4 (`radau-iia-4`) | 9 | 36.97 → 27.11 (0.73) | 41.10 → 27.61 (0.67) | exact |
| 4 (`radau-iia-4`) | 10 | 46.29 → 32.52 (0.70) | 47.67 → 34.01 (0.71) | exact |
| 4 (`radau-iia-4`) | 11 | 54.78 → 73.04 (1.33) | 60.83 → 76.13 (1.25) | class |
| 4 (`radau-iia-4`) | 12 | 62.15 → 91.90 (1.48) | 63.47 → 94.17 (1.48) | class |

- **Kept where they win:** widths 11 to 13 with 2 stages (1.1 to 1.6 times faster), 9 to 11 with 3 (1.5 to 1.9), 9 and
  10 with 4 (1.4 to 1.5). Past those the spill outgrows the class's own array (width 14 with 2 stages, 12 with 3, 11
  and 12 with 4: 1.09 to 1.56 times slower), and the class 16 keeps them.
- **The spread:** the Newton table, the same code in both trees, moved by up to 6 % between the trees in this job;
  width 13 with 2 stages (0.92 with `LAYOUT_V_LAST`) is kept on its `LAYOUT_V_FIRST` ratio, 0.77.
- **Rounding:** gfortran bit for bit at widths 9 to 14; nvfortran and ifx differ at the new exact widths by at most
  $3.7\cdot10^{-16}$ of the update's largest value, the widths the class keeps unchanged.

#17's 2.4: what the fully implicit schemes cost per accuracy against the DIRKs of #13, on the A30 (job 1373832, gnode02,
driver 560.28.03, `SELAH_MODE=bench-firk-nvf-oac`, `src/bench/selah_bench_firk.F90`, the median of three passes). Two
stiff problems of 1M cells, the stiff part local to each cell: van der Pol at $\varepsilon = 10^{-6}$ on $[0, 1/2]$
(2 components, the error on the differential variable $y_1$) and a heat equation with a stiff relaxation source,
$u' = D\,u_{xx} - K(u - \cos(t + x))$, $D = 10^{-4}$, $K = 10^4$, on $[0, 1]$. Every scheme with the same frozen block
Jacobian per step and Newton tolerances ($10^{-12}$): `radau-iia-3` and `gauss-3` through `solve_iteration`, the DIRKs
with `newton_solver`'s block per implicit stage from $E_i$. The time is the whole integration, residuals and
Jacobians included, at the first step count of the ladder $\mathrm{round}(2^{j/4})$ that meets the error, interpolated
log-log between the bracketing runs:

| Scheme | van der Pol, $10^{-6}$: steps, time [ms] | van der Pol, $10^{-9}$ | heat + source, $10^{-6}$ | heat + source, $10^{-9}$ |
|---|---|---|---|---|
| `radau-iia-3` | 3, **33.8** | 10, 70.8 | 2, **4.0** | 10, **17.6** |
| `gauss-3` | 2, 29.3 | 4, **40.3** | 76, 144.6 | 108, 179.7 |
| `kc-esdirk-5` | 3, 60.8 | 13, 171.1 | 3, 16.2 | 91, 425.7 |
| `wso-744` | 8, 147.1 | 32, 386.7 | 3, 12.3 | 6, 27.3 |
| `wso-1255` | 10, 348.4 | 11, 366.4 | 4, 33.8 | 7, 59.7 |

- **Radau IIA(3) beats every DIRK.** Against the best one it takes 0.55 and 0.41 of the time on van der Pol
  (`kc-esdirk-5`), and 0.33 and 0.65 on the heat problem (`wso-744`): one coupled step of order 5, L-stable and stiffly
  accurate, against seven or eight sequential stages. It is the fastest of all on the heat problem.
- **Gauss(3) only without a fast transient.** Van der Pol starts on its slow manifold ($y_2(0)$ the consistent value):
  nothing fast is excited, and Gauss's order 6 is the fastest (0.87 and 0.57 of Radau IIA's time). The heat problem
  starts off it ($u = 1$, not the source's equilibrium): $R(-\infty) = -1$ leaves that initial layer undamped, step after
  step, and Gauss needs 76 steps for $10^{-6}$, 36 times Radau IIA's time.
- **The DIRKs' limits are their stages.** `kc-esdirk-5` falls to its stage order on the stiff source (91 steps for
  $10^{-9}$); the weak-stage-order schemes keep their order there but run seven and twelve stages, and on van der Pol
  their simplified Newton (the Jacobian of $u^n$ from $E_i$) did not converge below 8 and 10 steps, where Radau IIA's
  did from 2.
- **A window costs more than a DIRK update, and fewer are needed.** Radau IIA ran 10 to 17 windows per step on van der
  Pol with the step's frozen Jacobian (each window three residuals and one transformed solve) against 7 to 12 updates
  per implicit stage for the DIRKs; on the heat problem 4 for both.

#19's 2.4: the four-stage schemes with SELAH's solve (two complex blocks per cell) on the same problems, with a third
target, $10^{-12}$ (job 1373972, gnode16, NVIDIA A30, driver 545.23.08, the same build and passes; time [ms] at the
first step count of the ladder that meets the target, the steps in brackets):

| Scheme | van der Pol, $10^{-6}$ | $10^{-9}$ | $10^{-12}$ | heat + source, $10^{-6}$ | $10^{-9}$ | $10^{-12}$ |
|---|---|---|---|---|---|---|
| `radau-iia-3` | 32.9 (3) | 70.5 (10) | 193.7 (38) | **3.9** (2) | 17.5 (10) | 168.7 (91) |
| `radau-iia-4` | 41.3 (2) | 48.9 (4) | 87.8 (10) | 5.0 (2) | **8.4** (4) | **43.3** (19) |
| `gauss-3` | **29.1** (2) | 40.1 (4) | 75.8 (11) | 143.7 (76) | 178.6 (108) | 299.7 (181) |
| `gauss-4` | 38.5 (2) | **38.5** (2) | **47.1** (3) | 141.5 (64) | 174.9 (76) | 210.0 (91) |
| `kc-esdirk-5` | 60.2 (3) | 169.4 (13) | 536.6 (54) | 16.1 (3) | 421.6 (91) | 4622 (1218) |
| `wso-744` | 145.6 (8) | 382.3 (32) | 1553 (181) | 12.2 (3) | 27.0 (6) | 149.5 (32) |
| `wso-1255` | 344.8 (10) | 362.9 (11) | 1744 (91) | 33.5 (4) | 59.1 (7) | 158.0 (19) |

- **Four stages pay from $10^{-9}$ on.** A four-stage step costs about 1.3 times a three-stage one (heat, 2 steps:
  5.0 against 3.9 ms, four windows each); order 7 against 5 (Radau IIA), 8 against 6 (Gauss) wins it back as soon as
  the step count matters: `radau-iia-4` takes 0.48 and 0.26 of `radau-iia-3`'s time on the heat problem at $10^{-9}$
  and $10^{-12}$, and 0.29 of `wso-744`'s, the best DIRK there; `gauss-4` reaches $10^{-12}$ on van der Pol in 3 steps,
  0.62 of `gauss-3`'s time and 0.09 of `kc-esdirk-5`'s.
- **At $10^{-6}$ the three-stage schemes stay ahead** (`gauss-3` on van der Pol, `radau-iia-3` on the heat problem, by
  27 to 32 %): two steps of either order already meet it.
- **Gauss's undamped layer does not depend on $s$.** $R(-\infty) = +1$ for `gauss-4` as $-1$ for `gauss-3`: the heat
  problem's initial layer needs 64 to 91 steps either way.

#17's G2: the stepper with the fully implicit form and SELAH's solve against the base of the night (`e523f5f`), jobs
1373861 (base) and 1373862 (the G2 tree, `b84e3e98165e`, the same library sources as the night's last tree), started
together on gnode01, `bench-stepper-nvf-oac`, the median of three passes: every one of the 51 operations within
1.05 % of the base (the gate: 3 %), from 0.994 (`cowell-4`) to 1.010 (`ab-3` dense output, 0.382 to 0.386 ms). The
same pair on gnode02 failed at its first device allocation, base and candidate alike, and the base alone there too
(jobs 1373843–1373854): the node, not the code.

#19's G2: the stepper with the four-stage solve and the interface sized by `FIRK_MAX_STAGES` against the base of the
night (`530bb68`), jobs 1373987 (base) and 1373988 (the night's library, tree `33bebc50e81c`), one after the other on
gnode16 (NVIDIA A30, driver 545.23.08), `bench-stepper-nvf-oac`, the median of three passes: every one of the 51
operations within 1.3 % of the base (the gate: 3 %), from 0.995 (`magnus` cf4-2 dense 5 × 5) to 1.013 (`newton_solver`
5 × 5 block update, components first).

## Audit base

#15's 1.1, the base of the GPU/HPC audit plan ([SELAH#15](https://github.com/szaghi/SELAH/issues/15)). The tree is
`1c41f97` with four new operations in `selah_bench_stepper` and the push and the dense Magnus step, both in each layout,
in `selah_bench_kernels`. Jobs 1372980 and 1372981 (two runs of `selah_bench_stepper`) and 1372982
(`selah_bench_kernels`) ran together on gnode05 (A30, driver 545.23.08); the logs are in `notes/gpu-audit-bench/`
and the method in `notes/gpu-audit-2026-12.md`. Each time below is the median over the passes of run 1.

- **Noise floor:** the two runs agree within 0.5 % on every operation. The 45 earlier operations are within 1.0 % of
  job 1371904, the section above.
- **The new operations**, each the base of a step of the plan:

| Operation | Accesses | Time [ms] | GB/s |
|---|---|---|---|
| lssp-5 in `FORM_LINEAR_SSP_2R`, a step | 32 | 1.937 | 693 |
| dopri-54 with `fsal=.true.`, an accepted step | 46 | 4.247 | 454 |
| ab-3 `dense_output` at θ = 1/2 | 11 | 0.695 | 664 |
| `newton_solver` 5 × 5 block, `LAYOUT_V_FIRST` | 9 | 1.653 | 228 |

- **Layout** (both layouts in the same job):

| Operation | `LAYOUT_V_FIRST` [ms] | `LAYOUT_V_LAST` [ms] | ratio |
|---|---|---|---|
| Boris push, 2^22 particles of 8 components (20 accesses each) | 1.344 | 0.824 | 1.63 |
| `newton_solver` 5 × 5 block | 1.653 | 1.165 | 1.42 |
| `magnus_stepper` cf4-2, dense, a step | 17.309 | 16.882 | 1.03 |

The layouts are chosen on these numbers (#15's 1.4). A GPU caller passes particles in `LAYOUT_V_LAST`
([Particles](./particles#two-level-pushers)), and fields in `LAYOUT_V_LAST` too, the Newton block included
([Kernels](./kernels#the-box)). The dense Magnus step shows no difference on the A30: its 1.03 is below the 1.1 that
#15 set as a difference worth stating.

- **Local memory** (ptxinfo, `--varset iac-ptxinfo`, job 1372975). Six of the library's kernels have a stack frame:
  - the dense Magnus kernels, 12,544 B;
  - the Newton block kernels, 2,176 B: their `m(16,16)` and `d(16)` per thread, indexed by the run-time block size;
  - the Nordsieck prediction and retraction kernels, 112 B: their `a(0:13)`.

## Fewer field passes in the stepper

#15's phase 2. Each step is timed against the audit base (the tree of 1.1), base and candidate started together on
one node. The time is the median over the passes; every operation the step does not target stays within 3 % of the
base. The logs are in `notes/gpu-audit-bench/`.

| Step | Operation | Accesses | Base [ms] | Step [ms] | Ratio | Jobs |
|---|---|---|---|---|---|---|
| 2.1 | lssp-5, the start in one pass | 32 → 29 | 1.923 | 1.759 | 0.915 | 1372990 / 1372991 |
| 2.1 | `alexander-3`, each derivative recovered in one pass | 89 → 83 | 10.143 | 9.713 | 0.958 | 1372990 / 1372991 |
| 2.1 | `kc-ark-3`, the same | 105 → 99 | 10.958 | 10.528 | 0.961 | 1372990 / 1372991 |
| 2.2 | dopri-54 `step_error`, its zero term not read | 8 → 7 | 1.436 | 0.929 | 0.647 | 1373007 / 1373008 |
| 2.2 | dopri-853 `step_error`, its 4 zero terms not read | 13 → 9 | 1.410 | 0.957 | 0.679 | 1373007 / 1373008 |
| 2.2 | dopri-54 `dense_output` (and `hermite_output`) | 9 → 8 | 0.716 | 0.533 | 0.744 | 1373007 / 1373008 |
| 2.2 | dopri-54 accepted step, `fsal=.true.` (row 7 and b through their lists) | 46 → 43 | 4.247 | 3.752 | 0.883 | 1373007 / 1373008 |
| 2.3 | the same, the FSAL copy replaced by swapping two registers' roles | 46 → 41 | 4.247 | 3.248 | 0.765 | 1373015 / 1373016 |
| 2.4 | ab-3 `dense_output`, one kernel instead of a copy and 3 `axpy` | 11 → 5 | 0.703 | 0.380 | 0.541 | 1373031 / 1373032 |
| 2.5 | ssp-43 two-register + estimate, `fused_start=.true.` (no copy of $q^n$) | 28 → 26 | 1.839 | 1.676 | 0.911 | 1373031 / 1373033 |

2.4 misses the plan's bound, 0.5 of the base. The copy and the `axpy` average 656 GB/s over their 11 accesses; the
fused kernel streams its 5 at 552, as the history kernel of the same shape does (`ab-3`'s step, 5 accesses, 0.421 ms).
The weights of each call reach the device in one small upload, and the ring slots of every phase stay resident.

The indexed kernels of 2.2 gain more than the accesses they save: dopri-54's `step_error` drops to 0.647 of its time for
7/8 of the accesses. The dense kernel ran at 234 GB/s, the indexed one at 316 GB/s, so its loop over the registers had
cost more than the bytes it moved.

## Solver kernels on the device

#15's phase 3, each against the audit base, started together on one node (`notes/gpu-audit-bench/`).

| Step | Operation | Base [ms] | Step [ms] | Ratio | Jobs |
|---|---|---|---|---|---|
| 3.1 | `newton_solver` 5 × 5 block, `LAYOUT_V_LAST` | 1.167 | 0.953 | 0.817 | 1373043 / 1373044 |
| 3.1 | the same, `LAYOUT_V_FIRST` | 1.662 | 1.171 | 0.705 | 1373043 / 1373044 |
| 3.2 | `nordsieck_stepper` Adams 12, a step | 7.318 | 3.146 | 0.430 | 1373043 / 1373044 |
| 3.2 | `nordsieck_stepper` Adams 5, a step | 2.456 | 1.636 | 0.666 | 1373043 / 1373044 |
| 3.4 | `stormer-8`, `cowell-4`, a step | 0.715, 1.029 | 0.710, 1.024 | 0.993, 0.995 | 1373043 / 1373044 |

- **3.1, the Newton block.** Each block width now has a kernel of its own: exact widths 1 to 5, and classes up to 8 and
  up to 16. The 5 × 5 kernel's private block shrinks from 2,176 B of local memory to 240 B, and the update runs at
  396 GB/s instead of 324. The plan asked for 0.9 of the diagonal update's 521 GB/s, that is 469, and 396 **misses**
  it (D5's second option, a team per cell, is not bitwise: the owner decides).
  - **Not tried in this step.** Without `!$acc loop seq` the compiler keeps the 5 × 5 block in registers, but it then
    spreads the elimination's inner loops over vector lanes, with a reduction: that is D5's B.
  - **Met since** by the preprocessor's unrolling ([below](#the-newton-block-unrolled)): 744 GB/s.
- **3.2, the Nordsieck form.** Its prediction and retraction keep the 14 columns in scalars, the Pascal updates
  unrolled under the order's guards in the same order. The local memory goes (112 B to 0 B), and Adams-12 runs 2.3
  times faster: the local array was the cause, as [3] supposed.
- **3.3, the fused inner products.** One kernel with up to 18 reduction scalars measured **slower** than one reduction
  per launch (job 1373040 against 1373039: Anderson 1.109, GMRES 1.036, Magnus Krylov 1.156). The change was not
  kept.
- **3.4, uploads.** Störmer's and Cowell's weights for every head of the ring are resident from `initialize`, and
  `initial_step_*` allocates nothing per call.
  - **The Krylov, Anderson and Magnus coefficients** are still uploaded per iteration. nvfortran 26.9 compiles a
    `firstprivate` 17-element array as an `update device` per launch, so passing them by value saves nothing.

### The Newton block unrolled

#17's §7 follow-up (2026-12-17). The block kernel's elimination and back substitution are now
`selah_kernel_newton_lu.INC`, the fully implicit kernels' elimination: in the exact-width instances every pivot
column and back-substitution row is unrolled by the preprocessor (#12 2.4's form), and every index of the private
block becomes a constant. The operations and their order are unchanged, so the results are bitwise the same: one
update per width and layout with its result compared bit for bit, gfortran and nvfortran, widths 1 to 5 (the golden
file did not call the block before v21). The A30 report (job 1374072) gives no stack frame at widths 1 to 5, where the loop
form kept 96 / 160 / 240 B at widths 3 to 5 ([the table above](#the-fully-implicit-solve)).

Base `ff138b4` (v0.8.0) and the unrolled tree, one node (gnode21), `selah_bench_stepper 256 3`, the median of three
passes:

| Operation | Base [ms] | Unrolled [ms] | Ratio | GB/s |
|---|---|---|---|---|
| `newton_solver` 5 × 5 block update, `LAYOUT_V_LAST` | 0.828 | 0.507 | 0.612 | 456 → 744 |
| the same, `LAYOUT_V_FIRST` | 1.052 | 0.561 | 0.533 | 362 → 672 |
| `alexander-3` step, 2 Newton 5 × 5 updates a stage | 7.642 | 5.737 | 0.751 | |
| `kc-ark-3` step, 2 Newton 5 × 5 updates a stage | 8.504 | 6.597 | 0.776 | |

- **#15 3.1's target is met.** That step asked for 0.9 of the diagonal update's rate (469 GB/s); the 5 × 5 update now
  streams at 744 GB/s, above the diagonal form's 518 of the same run.
- **The layouts move closer.** `LAYOUT_V_FIRST` costs 1.10 times `LAYOUT_V_LAST` (1.25 in the base run; 1.42 at the
  audit base).
- **Nothing else moves.** The other 47 operations of the benchmark lie within 3 % of the base (worst 1.016).
  Jobs 1374076 (base) and 1374077.

**Widths 6 to 8** (2026-12-17, the night after). The class "up to 8" gave way to exact instances of widths 6, 7 and 8,
the same unrolled elimination. The A30 report (job 1374087) gives no stack frame (the class kept 576 B) for 150,
186–198 and 224–226 registers, under the 255 of a thread. `src/bench/selah_bench_newton.F90` times one block update
per width and layout, the fields sized to about 2 GB at every width (`bench-newton-nvf-oac`, gnode23, the median of
7 trials of 20 updates; the bandwidth counts $8m(m + 4)$ bytes per cell):

| Width | `LAYOUT_V_LAST`: base → exact [ms] | GB/s | `LAYOUT_V_FIRST`: base → exact [ms] | GB/s |
|---|---|---|---|---|
| 5 | 2.852 → 2.852 | 789 | 2.811 → 2.808 | 801 |
| 6 | 8.551 → 3.004 | 260 → 740 | 9.830 → 2.748 | 226 → 809 |
| 7 | 11.730 → 2.902 | 188 → 758 | 12.667 → 2.789 | 174 → 789 |
| 8 | 13.746 → 3.250 | 159 → 671 | 15.617 → 3.044 | 140 → 717 |
| 12 | 26.470 → 26.448 | 81 | 28.308 → 28.277 | 75 |
| 16 | 36.591 → 36.578 | 58 | 39.178 → 39.103 | 54 |

- **Widths 6 to 8 run 2.8 to 5.1 times faster**, at the rate of the narrower widths. Widths 1 to 5 and the class 16
  are unchanged (within 1 %). Jobs 1374093 (base, d524e7d with the benchmark) and 1374094.
- **Rounding, not bitwise, outside gfortran.** With gfortran the exact instances give the class kernel's results bit for
  bit. nvfortran and ifx round the unrolled code and the class kernel's run-time loops differently (contraction and
  reassociation are on by default): at widths 6 to 8 at most 24 ulp (nvfortran) and 48 ulp (ifx) in one update.

**Widths 9 to 14** (2026-12-17, the third night). Two probes against the class 16 (base 1eba30b with the benchmark at
every width, job 1374097; all three on gnode23):

- **Exact instances 9 to 16** (job 1374098, the report job 1374096): width 9 still fits (0 B, 244 registers, against
  this section's earlier guess that it would not); width 10 spills 56 B; widths 11 to 14 spill 456 to 1,448 B of frame
  at constant offsets and still run 2 to 6 times faster than the class; widths 15 and 16 spill 3,800 and 4,416 B, more
  than the class's 2,176 B, and gain 5 % (15) or lose 6.5 % (16, `LAYOUT_V_LAST`).
- **One gang per cell** (job 1374100): the block in the gang's shared memory, the formation, the row swap, the
  elimination's rows and the update over the vector lanes, the same operations per element as the class kernel.
  **Slower at every width**, 2.8 times the class's time at width 9 and 1.07 at width 16: the pivot search and the back
  substitution stay on one lane, every vector phase ends in a barrier, and a gang's lanes read addresses a field
  apart. Not kept.

The exact instances now reach width 14; the class 16 serves 15 and 16 (job 1374105 against 1374097):

| Width | `LAYOUT_V_LAST`: class → exact [ms] | GB/s | `LAYOUT_V_FIRST`: class → exact [ms] | GB/s |
|---|---|---|---|---|
| 9 | 17.793 → 3.539 | 122 → 612 | 19.491 → 2.980 | 111 → 727 |
| 10 | 20.911 → 3.683 | 103 → 585 | 23.162 → 3.460 | 93 → 623 |
| 11 | 23.802 → 4.396 | 90 → 487 | 26.329 → 5.888 | 81 → 364 |
| 12 | 26.425 → 4.913 | 81 → 434 | 28.317 → 7.334 | 75 → 291 |
| 13 | 29.232 → 12.085 | 73 → 176 | 32.249 → 15.032 | 66 → 141 |
| 14 | 31.984 → 13.579 | 66 → 156 | 35.414 → 16.206 | 60 → 131 |
| 15 | 34.560 → 34.548 (class) | 61 | 39.481 → 39.226 (class) | 54 |
| 16 | 36.575 → 36.566 (class) | 58 | 39.137 → 39.080 (class) | 54 |

- **Widths 9 to 12 run 3.9 to 6.7 times faster, 13 and 14 2.1 to 2.4 times.** Widths 1 to 8, 15 and 16 are
  unchanged (within 1 %).
- **The same rounding story.** gfortran: the class kernel's results bit for bit. nvfortran and ifx: at widths 9 to 14 at
  most $3.9\cdot10^{-16}$ and $7.1\cdot10^{-14}$ of the update's largest value.
- **15 and 16 are left.** Their exact instances spill more than the class's array; a kernel of another shape (several
  threads per cell without the gang's barriers, or the block split across registers and shared memory) is what remains.

**Widths 15 and 16: shared memory is out of OpenACC's reach** (2026-12-17, the fourth night). The probe put the blocks
of a gang's cells in gang-private arrays laid out cell-first, `ms(c, v, w)`, one cell per vector lane, the class's
operations unchanged, so that the run-time indices would land in shared memory instead of each thread's local memory.
nvfortran 26.9 does not place them there:

- **A gang-private array goes to global memory, one copy per gang, or into every thread's frame.** In the library build
  the 16-cell variant got a 34,816 B frame per thread, and its benchmark failed with out-of-memory at launch (job
  1374132; its tests passed on small boxes, job 1374121).
- **`!$acc cache(ms, ds)` inside the gang loop asks for shared memory, below 16 KB a gang** (12 KB yes, 16 KB no, in a
  reproducer). With 6 cells a gang (12 KB) the compiler reports "CUDA shared memory used", but the kernel's PTX keeps a
  13,056 B local copy and caches only some accesses (57 local loads and 47 local stores against 20 shared loads and
  12 shared stores). The benchmark ran 16 to 18 times slower than the class at widths 15 and 16 (job 1374133 against
  1374131, gnode16).
- **The class is near what any memory gives.** A 16 × 16 elimination does about 1,365 multiply-adds, each reading two
  values and writing one: about 33 KB of traffic per cell wherever the block lives, about 27 GB over 822,272 cells,
  about 30 ms at the A30's bandwidth against the 36.6 ms measured. Only registers or shared memory remove that traffic:
  the registers overflow at these widths (the exact instances above), and shared memory needs CUDA Fortran, outside
  D4's OpenACC-only rule ([#12](https://github.com/szaghi/SELAH/issues/12)).

The class 16 stays for widths 15 and 16. In these runs the exact widths' times moved by up to 15 % between jobs at
width 13 (`LAYOUT_V_FIRST`, the same code), the spread of one node over an evening.

## Host OpenMP builds

#15's 4.1 and 4.2, on a medooza node (Ice Lake), host OpenMP, 64 blocks. The box kernels ran `collapse(5)`, which
neither gfortran 16.2 nor nvfortran 26.9 vectorises. They now run `collapse(4)` with an `!$omp simd` loop over the
contiguous index; the reduction loops keep `collapse(5)`.

| Kernel, 8 threads | gfortran, before → after [ms] | nvfortran, before → after [ms] |
|---|---|---|
| `selah_axpy` | 0.538 → 0.116 (4.6 times) | 0.507 → 0.114 (4.4 times) |
| `selah_stage_state`, 4 registers | 1.248 → 0.651 (1.9 times) | 1.185 → 0.482 (2.5 times) |

The jobs and the vectorisation reports are in `notes/gpu-audit-2026-12.md`. The device builds compile the same sources
as before.

## The caller's queue

#15's 4.3, on the A30 (gnode19). Launched on the caller's queue (`initialize(queue=)`), the step's kernels stop waiting
for each other:

| SSP(5,4) Butcher step | Synchronous [ms] | Queue 1 [ms] | Ratio | Job |
|---|---|---|---|---|
| NB = 2 (launch-bound) | 0.066 | 0.036 | 0.548 | 1373074 |
| NB = 256 | 2.683 | 2.653 | 0.989 | 1373073 |

Without a queue the change costs nothing. At NB = 256, none of the 49 operations of `selah_bench_stepper` is more
than 3 % slower than in the tree before the change (job 1373072 against 1373073).

## The audit's result

#15's G5: the final tree against the audit base on one A30 (gnode20). The jobs were 1373086 (base) and 1373087
(final) for `selah_bench_stepper`, and 1373088 and 1373089 for `selah_bench_kernels`, at NB = 256. 18 operations got
faster. None of the others moved by more than 3 %, ADAM's ops 1–11 included (0.994 to 1.000), and no kernel of
`selah_bench_kernels` moved by more than 3 %.

| Operation | Accesses, base → final | Base [ms] | Final [ms] | Final / base |
|---|---|---|---|---|
| SELAH stepper dopri-54 step_error, scalar tol | 8 -> 7 | 1.435 | 0.925 | 0.645 |
| SELAH stepper dopri-54 step_error, tol per comp | 8 -> 7 | 1.439 | 0.928 | 0.645 |
| SELAH stepper ssp-43 two-register + estimate | 28 -> 26 | 1.839 | 1.677 | 0.912 |
| SELAH stepper dopri-853 step_error (first) | 13 -> 9 | 1.411 | 0.953 | 0.675 |
| SELAH stepper dopri-853 step_error, second | 13 -> 9 | 1.410 | 0.952 | 0.675 |
| SELAH stepper dopri-54 dense_output | 9 -> 8 | 0.716 | 0.532 | 0.743 |
| SELAH stepper dopri-54 hermite_output | 9 -> 8 | 0.715 | 0.532 | 0.744 |
| newton_solver block 5x5 update | 9 -> 9 | 1.171 | 0.953 | 0.814 |
| nordsieck Adams 12, a step | 58 -> 58 | 7.317 | 3.145 | 0.430 |
| nordsieck Adams 5, a step | 30 -> 30 | 2.456 | 1.636 | 0.666 |
| SELAH stepper alexander-3, 2 Newton 5x5 / stage | 89 -> 83 | 10.155 | 8.342 | 0.821 |
| kernels alexander-3, the same by hand | 89 -> 89 | 10.150 | 8.795 | 0.867 |
| SELAH stepper kc-ark-3, 2 Newton 5x5 / stage | 105 -> 99 | 10.975 | 9.197 | 0.838 |
| kernels kc-ark-3, the same by hand | 105 -> 105 | 10.972 | 9.649 | 0.879 |
| SELAH stepper lssp-5 linear SSP 2R | 32 -> 29 | 1.950 | 1.762 | 0.904 |
| SELAH stepper dopri-54 step, fsal=.true. | 46 -> 41 | 4.246 | 3.247 | 0.765 |
| SELAH stepper ab-3 dense_output | 11 -> 5 | 0.699 | 0.380 | 0.544 |
| newton_solver block 5x5 update, V_FIRST | 9 -> 9 | 1.662 | 1.171 | 0.705 |
