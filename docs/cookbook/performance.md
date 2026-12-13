---
title: Performance
---

# Performance

[[toc]]

## Time a device kernel

A GPU launch returns before the kernel finishes. Time it with `system_clock` after an explicit wait, never with
`cpu_time` (CPU time of the host thread). Warm up first, take the median of several trials, and alternate the order
of the things you compare. The pattern of SELAH's benchmarks (`src/bench/selah_bench_stepper.F90`):

```fortran
do k=1, WARM                       ! warm-up launches, not timed
   call launch(op)
enddo
!$acc wait
do k=1, TRIALS
   call system_clock(c0, rate)
   do l=1, LAUNCHES
      call launch(op)
   enddo
   !$acc wait                      ! the kernels have finished
   call system_clock(c1)
   t(k) = real(c1 - c0, R8P) / real(rate, R8P) / LAUNCHES
enddo
ms = median(t) * 1.e3_R8P
```

The benchmarks also run one unreported pass of every operation before the timed passes: on the A30 the first
operations timed after the allocations ran up to 30% slow (notes/m3-bench.md).

## The paths that save memory traffic

An explicit integrator does almost no arithmetic per value: its speed is memory traffic. SELAH's design removes field
passes that ADAM's step makes:

| Path | How | Saving per SSP(5,4) step (field accesses) |
|---|---|---|
| stage states built from q | `begin_stage` sums from q and the residuals; no copy of q into the stage buffers | 10 |
| residuals written in place | the caller writes `rhs_register()`; no assign copy | 10 |
| step residual fused | `finish_step(dq=)` writes dq in the update's pass | 5 |
| stage 1 on q | `stages_on_q=.true.` | 2 |
| low-storage forms | 2 registers; few-stream kernels that reach a higher fraction of the bandwidth | memory: s − 1 registers |

On an A30 the stepper's SSP(5,4) step with dq takes 0.52 of ADAM FLUME's, and the stepper itself costs nothing
([Performance](/reference/performance)).

## Small fields: the caller's queue

A step on a small field is launch-bound: each kernel waits for the one before it to finish. With
`initialize(..., queue=q)` the step's kernels join your OpenACC queue and are launched without waiting
([Stepper: on the caller's queue](/reference/stepper#on-the-caller-s-queue)). On the A30 (#15 4.3, jobs 1373072 to
1373075), the SSP(5,4) Butcher step:

| Field | Synchronous [ms] | On queue 1 [ms] | Ratio |
|---|---|---|---|
| 2 blocks (launch-bound) | 0.066 | 0.036 | 0.55 |
| 256 blocks | 2.683 | 2.653 | 0.99 |

The 2 queued steps finish in 55 % of the time; at 256 blocks the difference is 1 %. With no queue, every other
operation of the benchmark stays within 3 % of its time before the change. Your stage loop must put its own kernels on
the same queue, or wait for it, before they read the stage state.

## Host builds

In a host OpenMP build (`-fopenmp`, nvfortran `-mp`) each box kernel collapses its four outer loops and vectorises
the contiguous one, dimension 1, with an `!$omp simd` (#15 4.2, `src/lib/selah_loop.H`). A `collapse(5)` loop is not
vectorised by gfortran 16.2 or nvfortran 26.9. On an Ice Lake node the prototype of this form ran the axpy 3.9 to 4.7
times faster and the 4-register stage state 2.4 to 3.1 times, at 1 and 8 threads
([`notes/gpu-audit-2026-12.md`](https://github.com/szaghi/SELAH/blob/main/notes/gpu-audit-2026-12.md), 4.1).

Two kinds of loop keep `collapse(5)`. The reduction loops (`step_error`, the solvers' sums) do, because `simd` would
reorder their sums. Device builds do too: their preprocessed sources are the same as before.

To profit, run a host build with OpenMP and enough threads; `OMP_NUM_THREADS` sets them. The vectorised loops reorder
no sum, and the reductions keep the order OpenMP gives them.
