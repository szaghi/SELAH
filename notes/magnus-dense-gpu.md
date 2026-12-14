# The dense Magnus action on the GPU: what binds it (#12, 1.1)

`magnus_stepper` with `MAGNUS_DENSE` advances each cell by a product of exponentials of its own small block
(`src/lib/selah_kernel_magnus_dense.INC`, one thread per cell, the exponential `selah_magnus_expm.INC` inlined).
Benchmark op 36 (`cf4-2`, $5 \times 5$ blocks, $h = 10^{-3}$, $2^{20}$ cells) ran at 17.149 ms a step in #6
(job 1371597), 29 GB/s of useful traffic, six times an `ssp-54` step. This note measures why. The library is
unchanged; the benchmark gains op 51.

## The runs

medooza, NVIDIA A30 (driver 575.51.03, 1440 MHz), nvfortran 26.9 with CUDA 12.9, gnode01, the tarball of the night's
tree (`selah_bench_stepper` with op 51, the library as at v0.7.0):

| Job | What |
|---|---|
| 1373540 | `bench-stepper-nvf-oac --varset iac-ptxinfo`: the benchmark, 3 passes, and the ptxinfo report in its build log |
| 1373541 | Nsight Compute on op 36's first timed launch (8 sections), SM clock locked to base by the profiler |
| 1373542 | the same on op 51's first launch |
| 1373551, 1373552 | `--set full --print-details all --clock-control none`, op 36 and op 51 |
| 1373553 | op 36: the FP64 instruction counts and local-memory instructions (`--metrics`) |

**Op 51** (new): op 36 on the same blocks at $h = 2.6$. The two exponentials of a `cf4-2` step have
$\|X\|_1 = 0.961h$ and $1.539h$ (the blocks $A_k = (w - v)(1 + k)/10$, the scheme's $a_{jk}$): 2.50 and 4.00 at
$h = 2.6$, two squarings each at degree 8 (one at degree 9 under the degree selection of `notes/magnus-expm.md`);
0.96e-3 and 1.54e-3 in op 36, no squaring. A skew-symmetric block keeps the state's norm at any $h$.

## Times (job 1373540, the median of three passes)

| Op | Time [ms] | Useful GB/s |
|---|---|---|
| 36, $\|X\|_1 \approx 10^{-3}$ | 17.167 (17.177, 17.167, 17.164) | 29.3 |
| 51, $\|X\|_1$ = 2.50, 4.00 | 19.781 (19.802, 19.779, 19.781) | 25.4 |

Op 36 is 1.001 times #6's 17.149 ms: the base reproduces. Op 51 costs 1.152 times op 36.

## The arithmetic, counted from the code

Per exponential of an $n \times n$ block with $n = 5$, two nodes, degree 8 and $s$ squarings, in multiply-adds (FMA)
and single operations:

| Part | FMA | other |
|---|---|---|
| $X = h \sum_k a_{jk} A_k$ | 50 | 25 mul |
| the 1-norm, the scaling | | 25 add, 25 mul |
| $X^2$, with $V$, $W$ started | 125 | 50 mul, 10 add |
| $X^4$, into $V$, $W$ | 175 | |
| $X^6$, into $V$, $W$ | 175 | |
| $X^8$, into $V$ | 150 | |
| $U = XW$ | 125 | |
| $N = V + U$, $D = V - U$ | | 50 add |
| LU with partial pivoting, $n$ right-hand sides | 80 | 10 div |
| back substitution | 50 | 25 div |
| $y \leftarrow F y$ | 25 | |
| each squaring | 125 | |
| **total, $s = 0$** | **955** | **220** |

Two exponentials a cell: 1910 FMA and 440 other operations, 4260 floating-point operations; over $2^{20}$ cells
4.47 GFLOP a step. At 17.167 ms that is 0.260 TFLOP/s, 5.0 % of the A30's 5.2 TFLOP/s in FP64 without its tensor
cores. Op 51 adds four squarings a cell (500 FMA): 1.26 times op 36's arithmetic, for 1.15 times its time.

## The compiler's report (ptxinfo, job 1373540)

| Kernel | Registers | Stack frame | Spills |
|---|---|---|---|
| `selah_magnus_dense_last` | 159 | 12,544 B | 0 |
| `selah_magnus_dense_first` | 154 | 12,544 B | 0 |

The stack frame is the thread's private work: six $16 \times 16$ matrices (12,288 B) and the two vectors `y`, `z`
(256 B), `MX_MAX = 16` whatever the block's size. Every matrix entry the loops touch is a load or a store to local
memory, not a register.

## The profile (Nsight Compute)

Op 36, job 1373541 (the SM clock locked at 930 MHz by the profiler, so 24.0 ms):

| Metric | Value |
|---|---|
| theoretical / achieved occupancy | 18.75 % / 18.0 % (11.5 warps of 64 per SM): 3 blocks of 128 threads, limited by the 159 registers |
| issue slots busy | 21.5 % (an instruction every 4.6 cycles per scheduler; 0.25 eligible warps of 2.9 active) |
| warp cycles per issued instruction | 13.4, of which 8.4 (62.8 %) stalled on the L1TEX scoreboard: local-memory loads |
| memory throughput | 262 GB/s (DRAM 28 % of peak, L1 hit rate 76 %, L2 87 %): nine times the 29 GB/s the step needs |
| executed instructions | 1.066e9 warp instructions a launch |
| compute (SM) throughput | 21.4 % |

Op 51 (job 1373542) has the same shape: 23.9 % of the issue slots, 55.7 % of the stall cycles on the L1TEX
scoreboard, 240 GB/s, 1.383e9 warp instructions (1.30 times op 36's, against 1.26 times the arithmetic).

With the real clocks (`--clock-control none`, 1.43 GHz), jobs 1373551 (op 36) and 1373552 (op 51), and the counts of
job 1373553:

| Metric | Op 36 | Op 51 |
|---|---|---|
| duration under the profiler | 17.06 ms | 19.57 ms |
| FP64 pipe cycles active | 7.13 % | 7.54 % |
| DFMA / DADD / DMUL thread instructions a launch (1373553) | 2.517e9 / 2.20e8 / 2.84e8 | |
| achieved FP64 work per cycle (roofline) | 206 DFMA operations, 9.0 DADD, 11.6 DMUL | |
| local-memory instructions (warp): loads / stores | 1.05e8 / 3.01e7 | |
| L1TEX hit rate, local loads / stores | 82.3 % / 62.4 % | 86.4 % / 65.1 % |
| DRAM read / written a launch (1373553) | 1.87 GB / 4.38 GB | |
| DRAM throughput | 39.3 % | 37.1 % |

**The count against the profile.** The code predicts 1910 FMA a cell, 2.003e9 a launch; the device executes 2.517e9
DFMA. The difference, 490 a cell, is the 70 divisions a cell (35 per exponential: 10 multipliers of the
elimination, 25 in the back substitution), each a reciprocal sequence of about 7 DFMA and 1 DMUL on the device (the
DMUL excess is 70 a cell too). The achieved FP64 rate is $(206 + 9.0 + 11.6) \times 1.43$ GHz = 0.324 TFLOP/s against
the code count's 4.47 GFLOP / 17.167 ms = 0.260 TFLOP/s, a division counted as one operation: 19.7 % apart, all of it
the division sequences. Either way the FP64 pipe is 7 % busy.

**Where the memory traffic goes.** A step reads and writes 12 fields, 0.50 GB; the device moves 6.25 GB to and from
DRAM, 4.38 GB of it written. The thread frames total 12.5 KB × $2^{20}$ = 13 GB, against an L2 of 40 MB: the local
stores that miss L1 (37.6 %) are written back to DRAM, and read again. Nsight Compute also flags the local accesses as
using 1 of each 32-byte sector's bytes per thread.

## What binds the kernel

**Latency of the local-memory accesses, at an occupancy too low to hide it.** Neither throughput is near its limit:
the FP64 pipe is 7 % busy, DRAM 39 % of its bandwidth, the issue slots a fifth busy. Each
warp waits on the L1TEX scoreboard for most of its cycles, and with 159 registers only 3 warps per scheduler are
resident, of which a quarter is ever eligible. The stack frame is the cause of both. It turns every matrix entry the
loops read into a local-memory load: 1.066e9 warp instructions, about 3.4e10 thread instructions, for 4.47e9
floating-point operations (2.0e9 of them FMA), 7.6 instructions per operation. The registers that address it keep
the occupancy at 18.75 %.

The docs' claim that the dense action "is bound by its arithmetic" was wrong, and so was their "seven products": the
code makes five ($X^2$, $X^4$, $X^6$, $X^8$, $U$), plus the elimination and the squarings.

## Consequences for the decisions of #12

- **D1** (degree from the norm): at op 36's norms degree 3 needs 2 products instead of 5, and fewer work matrices.
  Fewer instructions and fewer local-memory accesses both cut the time, since the kernel is latency-bound.
- **D2** (the mapping): A (the work arrays cut and sized per block class) attacks the stack frame directly. At
  $n \le 8$, six $8 \times 8$ matrices are 3 KB, a quarter of today's; at $n \le 4$ the work fits in registers. B
  (cooperative) is the fallback if the frame stays in local memory.
- **D3** (the targets): op 36 at 17.167 ms and op 51 at 19.781 ms are the bases.
