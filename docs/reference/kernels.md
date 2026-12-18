---
title: Kernels
icon: kernels
---

# Kernels

SELAH's L1 layer holds the kernels: pointwise stage operations over the caller's arrays. They own no memory, call
nothing back, and touch nothing outside the cells they are given.

## The box

The box kernels take a field as a rank-5 array (components, three cell indices with ghost cells, blocks), the view
of a field of any rank from 1 to 5 ([below](#fields-of-rank-1-to-4)), in one of two layouts:

| Layout | Index order | Contiguous | Used by |
|--------|-------------|------------|---------|
| `LAYOUT_V_FIRST` | `(v, i, j, k, b)` | the components of a cell | ADAM's CPU fields |
| `LAYOUT_V_LAST`  | `(b, i, j, k, v)` | the same cell of every block | ADAM's FNL (device) fields |

A `box` holds the lower bounds of the allocation (`lb`, ghosts included), the range the kernels loop over (`lo:hi`)
and the layout. `box_interior(layout, nv, ni, nj, nk, ngc, blocks_number)` gives the interior cells of the active
blocks. The pool may hold more blocks than are active, and the kernels never touch the slots past `blocks_number`.
`box_components(bx, v1, v2)` restricts a box to the components of one partition of a splitting scheme.
`component_dim(bx)` is the dimension that holds the components in the rank-5 view: 1 for `LAYOUT_V_FIRST`, 5 for
`LAYOUT_V_LAST`.

A box is passed at every call, never stored, because the active blocks change at every regrid.

### Where the kernels run, on which queue

Two more components say how a device build launches the box's kernels:

| Component | Default | Effect |
|---|---|---|
| `queue` | `-1` (`acc_async_sync`) | the OpenACC queue the kernels join: `async(bx%queue)` on every library kernel (#15 4.3) |
| `on_device` | `.true.` | `.false.` runs the kernels on the host, on host arrays: `if(bx%on_device)` (OpenACC), `if(target: bx%on_device)` (OpenMP offload) (#15 5.1) |

`box_on(bx, on_device=, queue=)` returns a copy of `bx` with them set. A host build ignores both. OpenMP offload stays
synchronous: `queue` changes nothing there.

The default queue is synchronous, as before. On another queue the kernels return before they finish:
- A kernel with a reduction (`step_error`, the solvers' sums and norms) waits for its queue before it returns the
  value: a step's accept/reject decision always sees the finished sum.
- An upload of coefficients waits for the queue first, so a kernel still running reads the old values.
- `destroy` waits for every queue before it frees a buffer.
- Your own kernels are your business. Put them on the same queue (`async(queue)`), or `!$acc wait(queue)` (or
  `call box_wait(bx)`) before they read what SELAH wrote, and before you read it on the host.

Results are bitwise the same with and without a queue: the same kernels in the same order
(`selah_test_stepper_options`, 10 ssp-54 steps).

**The device layout is `LAYOUT_V_LAST`.** A device kernel runs one thread per cell value. In `LAYOUT_V_LAST` the
threads of a warp read consecutive blocks of the same cell: contiguous addresses. A kernel that works per cell, on all
the components of the cell (the Newton block, the dense Magnus exponential), behaves differently. It runs one thread
per cell, and in `LAYOUT_V_FIRST` the cell index is dimension 2, so neighbouring threads are `nv` values apart. Measured
on the A30 ([Performance](./performance#audit-base), jobs 1372980 and 1372982):

| Per-cell kernel | `LAYOUT_V_FIRST` / `LAYOUT_V_LAST` time |
|---|---|
| `newton_solver` 5 × 5 block update | 1.42; 1.10 since its elimination is unrolled ([Performance](./performance#the-newton-block-unrolled), jobs 1374076 and 1374077) |
| `magnus_stepper` dense exponential, 5 × 5 | 1.03: no difference on the A30 (29 GB/s in both: its time is not in its field loads, [#12](https://github.com/szaghi/SELAH/issues/12)) |

**The fully implicit step** (`newton_firk_update`, `stepper%solve_iteration`; #17, 2.2) is a per-cell kernel too: one
thread per cell reads the $s$ increments, the $s$ residuals and the $m \times m$ block of the cell, forms the
transformed right-hand sides, eliminates one real and one complex $m\times m$ block (`complex(R_P)`, #17's D4) with
partial pivoting, and writes the $s$ corrections. With four stages (#19, 2.2) there are two complex blocks and no
real one: the kernel keeps $-J$ in registers, read once, and forms the two blocks from it one after the other in the
same private array, each eliminated before the next (#19's D3 = A), so that what is live is three stages' $m^2 + 2m^2$
reals. Like the Newton block (exact widths 1 to 14, the class 16 above), whose elimination it shares
(`selah_kernel_newton_lu.INC`), it has one instance per layout and exact width, up to 10 with 2 stages and up to 8
with 3 and 4 (every loop bound a constant, the elimination's columns and rows unrolled by the preprocessor as #12's
exact-size exponential), and the class 16 above, per stage count (2, 3 or 4), with the same operations in every
instance ([Performance](./performance#beyond-width-5)).

### Fields of rank 1 to 4

A field of lower rank is a rank-5 field with singleton dimensions, so the kernels and the stepper keep one rank-5
implementation. Dimension d of the field is dimension d of the rank-5 view when its first dimension holds the
components, and d + 1 when the field is scalar (`box_dim(bx, d)`):

| Field | As rank 5 `(v, i, j, k, b)` |
|-------|-----------------------------|
| `(i)`, scalar | `(1, i, 1, 1, 1)` |
| `(v, i)` | `(v, i, 1, 1, 1)` |
| `(v, i, j)` | `(v, i, j, 1, 1)` |
| `(v, i, j, k)` | `(v, i, j, k, 1)` |
| `(i, j)`, `(i, j, k)`, `(i, j, k, b)`, scalar | `(1, i, j, 1, 1)`, `(1, i, j, k, 1)`, `(1, i, j, k, b)` |

There are two constructors. Both take the `components` flag explicitly, so the mapping is never guessed:
- `box_interior(lb, ub, ngc, components)` gives the interior of a field allocated `lb:ub`, ghosts included. It drops
  `ngc` cells off each end of every dimension except the components, and keeps all the components.
- `box_range(lb, lo, hi, components)` takes any loop range `lo:hi` of a field whose lower bounds are `lb`.

`lb`, `ub`, `lo` and `hi` have the rank of the field. Fields of rank below 5 use `LAYOUT_V_FIRST`. The kernels take
the rank-5 view: pass a lower-rank field to the stepper, which takes it at its own rank
([Stepper](./stepper#fields-of-rank-1-to-4)).

## Operations

| Generic | Operation |
|---------|-----------|
| `selah_copy`                | y = x |
| `selah_axpy`                | y = y + α x |
| `selah_lincomb`             | y = α x + β y |
| `selah_lincomb_to`          | z = α x + β y, out of place: `selah_lincomb` after a copy of y into z, in one pass and with the same expression (box only, #15) |
| `selah_axpy_to`             | z = y + α x, out of place: `selah_axpy` after a copy of y into z, in one pass (box only, #15) |
| `selah_scale_to`            | z = α x, out of place: the copy then `selah_lincomb(0, x, α, z)` of the linear-SSP start, in one pass, equal for a finite x (box only, #15) |
| `selah_stage_state`         | u = q + Σₖ Δt coef(k) regs(k): the state of a stage of a Butcher form (n = 0: a copy); with `masked_q`, u = q in the inactive cells, in the same pass |
| `selah_step_update`         | q = q + Δt Σₖ coef(k) regs(k), with the step residual dq = Σₖ coef(k) regs(k) when asked |
| `selah_step_error`          | the scaled error of an embedded pair, Δt Σₖ coef_e(k) regs(k) over atol + rtol max(\|q\|, \|q + Δt Σₖ coef(k) regs(k)\|), reduced to its max and its sum of squares over the box (box only; nothing written); `atol` and `rtol` scalars, or device-resident arrays with one value per component counted from the component dimension's lower bound |
| `selah_step_error_acc`      | the same reductions of an error e accumulated during the stages (the two-register form of a pair), over atol + rtol max(\|q⁰\|, \|q\|), q⁰ = qⁿ and q = qⁿ⁺¹ both in memory (box only; nothing written); scalar or per-component tolerances |
| `selah_shu_osher_2r_stage`  | q = a q⁰ + b q + Δt c r: a stage of a two-register Shu–Osher form |
| `selah_shu_osher_2r_stage_err` | q = a q⁰ + b q + Δt c r and e = e + Δt w r (w = b_k − b̂_k; at the first stage e = Δt w r, e not read): the stage of a two-register form that carries its pair's error estimate, the residual read once (box only) |
| `selah_kcl_stage` | x = q + Δt a r (+ t, 3R), t = Δt c r (3R), q = q + Δt b r, e = e + Δt w r: a stage of Kennedy, Carpenter & Lewis's 2R+ and 3R+ forms (#14), the residual read once; at the first stage t and e are not read; masked, the inactive cells' x take q (box only) |
| `selah_rkc_stage` | y = c₀ y₀ + μ yₘ₁ + ν yₘ₂ + Δt (μ̃ r + γ̃ r₀): a stage of the Runge–Kutta–Chebyshev form (#14), out of place or over yₘ₂; masked, the inactive cells take y₀ (box only) |
| `selah_ketcheson_3s_stage` | s₂ = s₂ + δ q, q = γ₁ q + γ₂ s₂ + γ₃ s₃ + Δt β r, e = e + Δt w r (a pair): a stage of the 3S* form (#14), the residual read once; at the first stage s₂ and e are not read (box only) |
| `selah_williamson_2n_stage` | ΔQ = A ΔQ + Δt r; q = q + B ΔQ: a stage of a Williamson 2N form |
| `selah_stage_current`       | y = (h − Σₖ<ₙ coef(k) regs(k)) / coef(n): the stage current of a charge-conserving scheme (box only, no mask) |
| `selah_leapfrog_step`       | w = h + 2Δt r; d = ν/2 (h − 2q + w); h = q + α d; q = w + (α − 1) d: a leapfrog step with its filter, in place (ν = 0: h = q, q = w, bitwise the plain leapfrog) |
| `selah_history`             | q = c₀ q + Σₘ coef(m) regs(slot(m)) + Δt Σₘ coef(m) regs(slot(m)), the old q first stored in regs(ws): a multistep update through the ring slots of its levels, each sum in the order of the list (box only) |
| `selah_history_stage`       | regs(sout) = c₀ q + Σₘ coef(m) regs(slot(m)) + Δt Σₘ coef(m) regs(slot(m)): a stage state of the multistep form (box only) |

Each name is generic. The box form takes the box first and an optional mask. The flat form works on whole rank-1
arrays with no ghosts and no mask, for particle data or perfectly-matched-layer slabs.

**Mask.** With `mask` present, a cell is active where `mask(…, mask_comp) < 0`. This is ADAM's immersed-boundary
distance, negative in the fluid. `mask_comp` defaults to the last component, ADAM's all-solids summary. Inactive
cells are left untouched, except the step residual, which is 0 there.

**Host loops.** A host OpenMP build runs each box kernel as `collapse(4)` over the outer indices plus an
`!$omp simd` loop over dimension 1, the contiguous one (#15 4.2). Device builds, and the reduction loops in every
build, keep `collapse(5)`.

**Summation order.** A sum over registers is formed privately and stored once, as ADAM's FNL kernels do. The results
are therefore bitwise those of ADAM's device path (see Verification).

**Terms listed by their registers.** `selah_stage_state`, `selah_step_update` and `selah_step_error` take an optional
`slot` (#15 2.2): term m then reads `regs(slot(m))` with `coef(m)` (and `coef_e(m)`), m = 1..n, in the order of the
list. The stepper lists the nonzero terms of each row of an explicit Butcher tableau that has a zero (rk4's rows 3 and
4, dopri-54's last row, its b and its dense weights). A register with a zero coefficient is then not read at all, and
every finite result stays bitwise the same: a skipped term is ±0. A row without a zero keeps the dense kernel, so the
rows of ADAM's SSP schemes take the same path as before. In a device build `slot` is device-resident, as `coef` is.

**Rules the kernels do not check.**
- **No aliasing.** An output must not alias an input: `selah_axpy(bx, a, y, y)` is undefined. The kernels are
  written for distinct arrays.
- **Bounds.** A box kernel's arrays must have the box's lower bounds, `bx%lb` (`regs` with its slots on dimension 6,
  from 1). A flat kernel loops over the size of its output, so every array must have at least that size.
- **Contiguity on a device.** A device kernel receives its arrays by address (`deviceptr`), so they must be contiguous
  device memory, the coefficient arrays included. On the host a strided section such as `bt%a(s,:)` works. On a GPU,
  pass a contiguous copy: the stepper keeps the transpose of A for this reason.
- **`mask_comp` without `mask`** is ignored.

**Two shortcuts.** `selah_stage_state` with `n = 0` is a copy, which runs at the speed of a copy. The 2N stage with
`a = 0` (the first stage of every 2N scheme) writes $\Delta Q = \Delta t\, r$ without reading $\Delta Q$: its
previous content, NaN included, cannot reach the step.

**Backends.** One source serves the host (plain loops, or OpenMP with `-fopenmp`) and OpenACC,
through FUNDAL's `fundal.H` macros in the directive style of ADAM's FNL kernels. Each loop body is an `.INC` file,
compiled once per variant (unmasked, masked once per layout, with or without the step residual, ...), and each variant
is a private procedure of its own, made by a `selah_kernel_<name>_proc.INC` wrapper under a name given by the macro
`SELAH_PROC`: the public kernels only dispatch. One procedure per variant is a rule, not a style: AMD's flang (AFAR 23.2
and 24.4) pairs the host launch of an OpenMP target region with the device kernel of another one when several regions
of one procedure come from the same line of an included file, so a call ran the wrong variant on the GPU (ADAM issue
\#155). OpenMP offload has the directives but no build mode yet ([Installation](/guide/installation#backends)).

## Verification

| What | Case |
|---|---|
| every kernel, cell by cell: values in the box, every other cell bitwise untouched (348 checks) | [C3](/verification/contracts/stage-contract) |
| ADAM's FNL kernels bitwise, ADAM's CPU loops within 4 ε (1.00 ε measured) | [C1](/verification/contracts/adam-equivalence) |
| on an NVIDIA A30 | [C5](/verification/contracts/device) |
| pinned values | [C4](/verification/contracts/golden) |
| timings against ADAM | [Performance](./performance) |
