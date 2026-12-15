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

## Phase 2: the kernel (#12 2.1-2.3)

The decisions D1-D3, taken on the owner's behalf as the plan recommended (the profile above supports D2 = A: the
stack frame is the binding resource): D1 = B (the degree from the norm), D2 = A then B, D3 = A (op 36 <= 4.0 ms, op
51 <= 0.5 of its 1.1 time). Each candidate against the base (the tree of #18 1.4, the library as at 1.1) in two jobs
started together on gnode01, the median of three passes (`notes/magnus-bench/`, `cmp-2.*.txt`):

| Step | Jobs (base, candidate) | Op 36 [ms] | Op 51 [ms] | Others | Dense kernel (ptxinfo, n <= 8 / 16) |
|---|---|---|---|---|---|
| 1.1 (base) | 1373540 | 17.167 | 19.781 | | 12,544 B stack, 159 registers |
| 2.1 degree from the norm | 1373563, 1373564 | 17.176 -> 10.337 (0.602) | 19.786 -> 18.135 (0.917) | worst 1.007 | 12,544 B, 204 registers |
| 2.2 work sized per class, X^8 unstored | 1373565, 1373566 | 17.165 -> 10.238 (0.596) | 19.808 -> 17.369 (0.877) | worst 1.012 | 2,688 B / 10,496 B (n <= 4: 704 B, 0 spills), 192-195 registers |
| 2.3 cooperative (not adopted) | 1373567, 1373568 | 17.167 -> 42.765 (2.491) | 19.795 -> 52.774 (2.666) | worst 0.999 | 0 B stack, 161 registers |

- **2.1** takes op 36 from five products to two (degree 3 at $\|X\|_1 \approx 10^{-3}$): 0.602 of the base. The plan's
  gate was 0.6: missed by 0.002, inside the run-to-run noise (0.5 %, #15's audit). Op 51 takes degree 9 with one
  squaring: 0.917 (gate: within 10 %).
- **2.2** cuts the frame to a fifth for the 5 x 5 blocks (class 8: 2,688 B, gate <= 3,136) and to 704 B with no spill
  for n <= 4, the golden values unchanged bit for bit against 2.1 (22762 of 23008, the order of the arithmetic kept);
  but op 36 moves only from 10.34 to 10.24 ms. The frame was not the whole bound: the registers (192-195 a thread)
  still hold the occupancy near 3 blocks of 128 threads an SM, and each thread's chain of dependent loads remains.
- **2.3** (D2 = B): one gang of 32 lanes per cell, the matrix entries across the lanes, the work gang-private
  (`notes/magnus-dense-coop/`, the include files as measured; not built). It passed `selah_test_magnus` on the RTX
  4070 (every degree and block-class check, 34 cooperative launches), but on the A30 it is 2.5 times slower than the
  base and 4.2 times slower than 2.2: 25 of 32 lanes busy at most, a synchronisation after every matrix step, and
  the scalar steps (the norm, the degree, the pivot search) gang-redundant. On the RTX it was 4 times slower than 2.2
  too.
- **D3 was not met by 2.2** (superseded by 2.4 below). The dense action stood at 10.24 ms (0.596 of the base) against
  the 4.0 ms target. What is left
  for the owner: accept it; option C of D2 (batched over cells, each matrix operation a kernel over the cells, which
  the plan estimated at about 6 ms of traffic before any arithmetic for n = 5); or a hand-written CUDA kernel with
  the matrices in shared memory and a register limit for that kernel alone (`-gpu=maxregcount` applies to the whole
  compilation, every other kernel of the library included).

## 2.4: the block size a compile-time constant (OpenACC, D4)

D4 (the owner, 2026-12-14): OpenACC only, behind `DEV_OAC`; CUDA is not an option, option C of D2 not pursued (about
6.9 GB a step of intermediates through memory, 8-9 ms). 2.4 instantiates the dense kernel for an exact block size, a
macro `MX_EXACT`: `mx_n` and the components' count are named constants, so every loop bound is one.

**Making the matrices registers.** A first version (A30 jobs 1373644 base, 1373645) unrolled most loops: op 36 10.19 ->
8.07 ms, op 51 17.34 -> 10.73 ms; but the 5 x 5 kernel kept a 624-byte frame at 255 registers, and Nsight Compute
(1373646, 1373647) still showed 62-66 % of the stall cycles on the L1TEX scoreboard at 12.5 % occupancy. The PTX
(`-gpu=keep`) showed what stayed in local memory, an array with a dynamic index each time:
- X, written inside the entries' loops that held the run-time loop over the nodes (`do k=1, nk`): the outer loops
  were not unrolled. Fixed: the nodes' loop outermost, X accumulated with the entries' loops inside (the same sums in
  the same order).
- V and F, through the elimination: its loop over the pivot columns was not unrolled (inner bounds depending on the
  column, a pivot branch). Fixed: the columns unrolled by the preprocessor (`selah_magnus_expm_lu.INC` included for
  `MX_L` = 1 .. n - 1), and the back substitution's rows the same way (`selah_magnus_expm_bs.INC`), the pivot search
  keeping the largest |entry| in a scalar, the row swap predicated.
- X itself was also kept live through the powers: formed again from the blocks before U = X W (the same operations),
  one 5 x 5 matrix fewer at the peak.

ptxinfo (A30, job 1373652, `--varset iac-ptxinfo`; the RTX 4070 gives the same frames):

| Instance | Stack frame | Spill stores / loads | Registers |
|---|---|---|---|
| n = 2 | 0 B | 0 / 0 | 146 |
| n = 3 | 0 B | 0 / 0 | 182 |
| n = 4 | 0 B | 0 / 0 | 236 |
| n = 5 | 56 B | 56 / 60 B | 255 |
| n = 6 | 624 B | 1,900 / 1,672 B | 255 |
| n = 7 | 1,248 B | 4,356 / 4,356 B | 255 |
| n = 8 | 2,184 B | 6,932 / 7,276 B | 255 |

**The result.** Jobs 1373651 (base = 2.2) and 1373652 (exact sizes 2 .. 8): op 36 10.215 -> 1.538 ms, op 51 17.366 ->
2.095 ms. On the final tree (exact sizes 2 .. 5), jobs 1373657 (base) and 1373659, gnode24, the median of three passes
(the two ran one after the other on the node, not side by side): op 36 10.193 -> **1.520 ms** (0.149), op 51 17.344 ->
**2.108 ms** (0.122), every other operation within 0.8 %. Against the 17.17 ms before #12, op 36 is 11.3 times faster.
D3 (op 36 <= 4.0 ms, op 51 <= 9.9 ms) is met.

**Which sizes.** From n = 6 the cell's matrices no longer fit in 255 registers and spill kilobytes, while the class
kernels have no spill; their speed was not measured (the benchmark's fields have 5 components). The kernels for exact
sizes are kept for n = 2 .. 5 only; 6 .. 16 take the class kernels, and the host and OpenMP offload builds take them
for every size. The compile time of `selah_magnus.F90` (nvfortran -acc, -O3) goes from 12.7 s to 24.4 s, its object
from 0.88 MB to 1.44 MB (with n up to 8: 44.2 s, 2.44 MB).
