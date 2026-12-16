---
title: Stepper
icon: stepper
---

# Stepper

SELAH's L2 layer is the stepper (`type(stepper)`): one time step that the caller drives one stage at a time. The stepper
owns the registers and the coefficients. The caller owns the solution, the time loop, the ghost cells and the residual.
The stepper never calls back.

## A step

```fortran
use selah
type(stepper) :: st

call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
! ... every step:
call st%begin_step(bx, q)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   ! the stage state: q itself when st%stage_state_is_q(k), else st%stage_state()
   ! fill its ghost cells (exchange, seams, boundaries), then write its residual into st%rhs_register()
   call st%end_stage(k, bx, dt, q)
enddo
call st%finish_step(bx, dt, q)        ! the Butcher form can also return the step residual: dq=...
! ... at the end:
call st%destroy
```

<SelahStageContract />

Every call takes the box (see [Concepts](/guide/concepts#the-box)), and all four step calls take an optional `mask` and
`mask_comp`. Pass the same mask to all four. A splitting also needs its two partitions (`partitions=`), and for each
flow `stage_partition(k)` says which partition to compute the residual of. The rules the two sides keep are the
[stage contract](/guide/concepts#the-stage-contract).

### On the caller's queue

Initialise the stepper with your OpenACC queue, `call st%initialize(..., queue=q)`, and the step's kernels join it:
they are launched without waiting. The stepper gives its queue to the box of every call; a box that carries a queue
already (`box_on(bx, queue=q)`, [Kernels: where the kernels run](./kernels#where-the-kernels-run-on-which-queue))
does the same for a stepper initialised without one. A companion (`initialize_companion`) and the start-up pair of an
IMEX multistep scheme take the field's queue. Your stage loop must then
order its own kernels after SELAH's, on the same queue or with `!$acc wait(q)` before it fills the ghost cells and
computes the residual. The stepper waits wherever it reads a result on the host (`step_error`, the solvers' sums), so
an adaptive step's decision is the synchronous one, bit for bit.

### A stepper on the host in a device build

A few particles beside device fields (ADAM's sink particles, at most 64) cost more to move to the device and back each
step than to advance on the host. `call st%initialize(..., on_device=.false.)` gives such a stepper host memory for its
registers and coefficients, and its kernels run on the host (`if(bx%on_device)` on every kernel, the box's
`on_device` set by the stepper): pass it host arrays, and fill the ghost cells and write the residual with host loops.
No byte crosses to the device and nothing is allocated there. A device stepper in the same program is unaffected
(`selah_test_host_instance`, [C5](/verification/contracts/device)). A host build ignores the argument. Only the stepper runs on the host: the
objects that keep their own memory on the device (`anderson_mixing`, `newton_krylov`, `magnus_stepper`,
`nordsieck_stepper`, `nystrom_stepper`, `stormer_stepper`) stop with an error when given a host box, and `newton_solver`,
which keeps none, follows the box. An implicit stage of a host stepper is then yours to solve, or solved by its
fixed-point stages.

## Procedures

| Procedure | What it does | Preconditions and notes |
|---|---|---|
| `initialize(scheme, form, lb, ub [, partitions] [, registers] [, stages_on_q] [, components] [, masked_q] [, nu, alpha] [, iterations] [, fsal] [, fused_start] [, queue] [, on_device])` | sets the scheme and form for a field of rank `size(lb)` (1 to 5); allocates `registers_needed(scheme, form)` registers with the bounds `lb:ub` through FUNDAL (device memory in a device build), or takes the caller's | stops if the scheme has no such form, or a splitting comes without `partitions`. `partitions(:,p)` = `(v1, v2)`, the components of partition `p`. `components` is required below rank 5 ([fields of rank 1 to 4](#fields-of-rank-1-to-4)). `registers` (see below), for rank 5 only. `masked_q`: the [mask policy](#masks). `nu`, `alpha`: the [leapfrog](#leapfrog)'s filter, that form only. `iterations`: the [fixed-point stages](#fixed-point-stages) of an implicit multistep scheme, a [DIRK](#implicit-runge–kutta-stages) or an [IMEX pair](#imex-stages), the implicit schemes only; 0 for a DIRK or a pair: you solve each implicit stage. `fsal`: [residuals already in their register](#residuals-already-in-their-register), a first-same-as-last scheme in the Butcher form, or an RKC2 scheme in the RKC form (its estimate, [Diffusion with RKC](/cookbook/diffusion-rkc)), only. `fused_start` (default `.false.`, `FORM_SHU_OSHER_2R` only): no copy of $q^n$ at `begin_step`, the first stage's kernel stores it (2 field accesses less per step, bitwise the same while the caller leaves `q`'s interior alone in stage 1's window; #15 2.5). `queue` (default `-1`, synchronous): the OpenACC queue of the step's kernels ([on the caller's queue](#on-the-caller-s-queue); #15 4.3). `on_device` (default `.true.`; a device build only): `.false.` keeps the registers and coefficients in host memory and runs the step's kernels on the host ([a stepper on the host](#a-stepper-on-the-host-in-a-device-build)). Calls `destroy` first, so a stepper can be re-initialised |
| `begin_step(bx, q [, mask, mask_comp])` | opens a step: the two-register and Ketcheson forms keep a copy of $q^n$ (the two-register form initialised with `fused_start=.true.`: its first `end_stage` stores it instead, in the same pass as the stage, #15 2.5) | with `fused_start`, `q` must stay as `begin_step` saw it until `end_stage(1)`: a caller that writes `q`'s interior in stage 1's window changes $q^n$ |
| `begin_stage(k, bx, dt, q [, mask, mask_comp] [, decay])` | opens stage `k`: the Butcher form builds its state into its register (unless `stage_state_is_q(k)`) | `k` from 1 to `stages()`, in order; `decay`: [a decay integrated exactly](#a-decay-integrated-exactly), an explicit scheme's |
| `stage_state()` | pointer to the stage state, with the field's bounds | Butcher form, the multistep form and `FORM_IMEX_LOW_STORAGE`; **null** on a stage evaluated on `q`, and always null in the other forms (their state is `q`). **Null** outside a stage window (before `begin_stage`, after `end_stage`) |
| `rhs_register()` | pointer to the register the caller writes the residual of the active stage into, with the field's bounds | write the cells of the box; for a splitting, the components of `stage_partition(k)`. **Null** outside a stage window (before `begin_stage`, after `end_stage`) |
| `stage_state(i)`, `rhs_register(i)` | a fully implicit scheme: $Y_i$ and the register of $R(Y_i)$, inside an iteration window | null outside a window and for every other scheme ([fully implicit stages](#fully-implicit-stages)) |
| `begin_iteration(it, bx, q [, mask, mask_comp])`, `end_iteration(it)` | open and close iteration window `it` of a fully implicit scheme: `begin_iteration` builds every $Y_i = q + Z_i$ | `it` = 1, 2, … in each step, after `begin_step`; any rank; the fully implicit schemes only |
| `stage_increment(i)` | a fully implicit scheme's $Z_i = Y_i - q^n$, which your solver updates | from `begin_step` to `finish_step`; null for every other scheme |
| `stage_state_view(u)`, `rhs_register_view(r)` | the same two pointers at the field's rank: `u` and `r` are pointers of rank 1 to 5 | null exactly when `stage_state()` and `rhs_register()` are; the rank must be the field's |
| `rhs_implicit_register()`, `rhs_implicit_register_view(r)` | an [IMEX pair](#imex-stages): the register of the active stage's implicit residual $R^{\mathrm I}$ (rank 5, rank k) | null outside a stage window and for every scheme that is not a pair |
| `end_stage(k, bx, dt, q [, mask, mask_comp])` | closes stage `k`: the two-register, 2N, Ketcheson and splitting forms advance `q` here, `FORM_IMEX_LOW_STORAGE` at the end of each row; an implicit stage you solved has its derivative recovered here | |
| `step_error(bx, dt, q, atol, rtol, emax, esum, ncells [, mask, mask_comp] [, second])` | after the last `end_stage` and before `finish_step`, for an embedded pair (with `second=.true.`, its second estimate, $b - \hat b_2$, for `dopri-853` and `bs-54`): the scaled error $\Delta t \sum_k (b_k - \hat b_k) R_k / (\mathrm{atol} + \mathrm{rtol}\max(|q^n|, |q^{n+1}|))$, its largest magnitude `emax` and sum of squares `esum` over the `ncells` cells visited; nothing written. `atol` and `rtol` are scalars, or arrays with one value per component (counted from the field's first component, one for a scalar field), copied to the device when they change; uniform arrays give the scalars' result (emax bitwise on the host with gfortran and ifx, to rounding otherwise: the two kernels may contract their products differently, and the estimate's terms cancel) | Butcher form and a scheme with `b_hat`, or the two-register form of `ssp-43` (its error accumulated during the stages; there `q` is already $q^{n+1}$), the KCL and 3S* pairs, or an RKC2 scheme in the RKC form with `fsal=.true.` (Sommeijer, Shampine & Verwer's $\frac45(Y_0 - Y_s) + \frac25\Delta t\,(F(Y_0) + F(Y_s))$, $F(Y_s)$ the residual of its stage $s + 1$), after the last stage, else the program stops; see [An adaptive step](/cookbook/adaptive-step) |
| `dense_output(theta, bx, dt, q, u [, mask, mask_comp])` | after `finish_step`, the solution at $t^n + \theta\,\Delta t$ from the step's continuous extension: $u = q^{n+1} + \Delta t \sum_i (b_i(\theta) - b_i) R_i$, the residuals still in their registers until the next `begin_step`; $\theta$ within 64 ε past 0 or 1 (an output time's rounding) is that end | Butcher form, a scheme with `b_dense` (`dopri-54`), not after `decay=`; the multistep form of `ab-k`: its interpolant of order k from the residual history; [Dense output](/cookbook/dense-output) |
| `hermite_output(theta, bx, dt, q, u [, r_end] [, mask, mask_comp])` | after `finish_step`, Hermite's cubic through $q^n$, $q^{n+1}$ and the residuals at both ends: $u = q^{n+1} + \Delta t (-h_{00}(\theta) \sum_i b_i R_i + h_{10}(\theta) R_1 + h_{11}(\theta) R_{end})$ | Butcher form, any explicit scheme and a DIRK whose first row is explicit (stage 1's residual is $R(q^n)$), not an IMEX pair; `r_end` = $F(t^{n+1}, q^{n+1})$ unless the scheme is first-same-as-last; [Dense output](/cookbook/dense-output#hermite-s-cubic-for-any-scheme) |
| `reject_step(bx, q [, mask, mask_comp])` | after `step_error` rejects a step, before it starts again: puts $q^n$ back into `q` in the two-register form, which advanced `q` in place (from its copy of $q^n$); nothing to do in the Butcher form, which never wrote `q` | the forms `step_error` takes; a loop that calls it on every rejection runs either form unchanged |
| `step_constraint(bx, dt, q, constraints, ratio)` | after the last `end_stage`, before `finish_step`: the smallest ratio of the step keeping each constrained component of $q^{n+1}$ admissible along the straight path from $q^n$ (1 when it is; 0 when $q^n$ is not), nothing written; `constraints(v)` is `CONSTRAINT_NONE`, `CONSTRAINT_NONNEGATIVE`, `CONSTRAINT_POSITIVE`, `CONSTRAINT_NONPOSITIVE` or `CONSTRAINT_NEGATIVE` | Butcher form; reduce `ratio` (a minimum) over the boxes and ranks; [An adaptive step](/cookbook/adaptive-step#constraints) |
| `finish_step(bx, dt, q [, dq] [, mask, mask_comp] [, decay])` | closes the step: the Butcher form computes $q^{n+1}$, and `dq` $= \sum_k b_k F_k$ in the same pass if asked | `dq` with any form other than Butcher stops the program; `dq` is 0 where the mask is inactive |
| `stage_state_is_q(k)` | the state of stage `k` is `q` itself: evaluate its residual on `q` | true for every stage of the forms that keep the state in `q` (`state_aliases_q()`); in the Butcher form, the zero rows of A with `stages_on_q`; in the multistep form, stage 1 |
| `stage_needs_residual(k)` | the residual of stage `k` must be evaluated: false when it is already in its register | stage 1 of the Butcher form: a step begun again, and with `fsal` the step after an accepted one ([residuals already in their register](#residuals-already-in-their-register)), writing it anyway gives the same step; and every implicit stage you solve (`iterations=0`): its derivative is recovered ([implicit Runge–Kutta stages](#implicit-runge–kutta-stages)) |
| `stage_needs_explicit_residual(k)` | an [IMEX pair](#imex-stages): the explicit residual $R^{\mathrm E}$ of stage `k` must be written into `rhs_register()` (`stage_needs_residual(k)` then says it of $R^{\mathrm I}$) | for any other scheme, `stage_needs_residual(k)` |
| `stage_residual_is_downwind(k)` | a [downwind scheme](#downwind-stages): write the downwind residual $\tilde F$ of stage `k`, not $F$, into `rhs_register()` | true on the stages with $b_k < 0$ (stage 3 of `ssp-downwind-75`, 5 of `-85` and `-95`); false on every stage of every other scheme |
| `first_same_as_last()` | the scheme's last stage is the next step's first: explicit, $a_{s,:} = b$, $c_s = 1$ | `dopri-54`, `calvo-65` |
| `invalidate_residuals()` | forget the residuals kept for the next step | after changing `q` between steps, or abandoning a step |
| `rkc_set_stages(s)` | the RKC form with `s` stages from the next step on: the typed coefficients of `rkc<kind>-<s>` replace the current ones, the 5 registers and a kept $F(q^n)$ stay | the RKC form, $2 \le s \le$ `RKC_MAX_STAGES`, between steps; `s` from `rkc_stages(kind, rho dt)` ([Diffusion with RKC](/cookbook/diffusion-rkc)) |
| `initial_step_norms(bx, q, atol, rtol, parts, ncells [, mask, mask_comp])`, `initial_step_probe(bx, h0, q [, mask, mask_comp])`, `initial_step_difference(bx, h0, q, atol, rtol, dmax, dsum, ncells [, mask, mask_comp])` | the starting step's norms of $q^0$ and $F^0$, its probe $q^0 + h_0 F^0$ as the stage state (its residual into `rhs_register()`), the norm of $(F^1 - F^0)/h_0$ | Butcher form, two stages or more, after stage 1 of the first step: [Step control: the starting step](./step-control#the-starting-step) |
| `stages()` | the stages of a step (the flows of a splitting) | |
| `stage_time(k)` | the fraction of the step at which the residual of stage `k` is evaluated: the abscissa $c_k$ | for a splitting, the fractions of the other partition's flows before flow `k`: see [Time-dependent residuals](#time-dependent-residuals) |
| `stage_weight(k)` | the effective Butcher weight $b_k$; for a splitting, the fraction of the step of flow `k` | in every Runge–Kutta form, the low-storage ones included |
| `stage_time_implicit(k)`, `stage_weight_implicit(k)` | an [IMEX pair](#imex-stages): $c^{\mathrm I}$ and $b^{\mathrm I}$ of stage `k`'s row, the time and the weight of its implicit residual | `stage_time(k)` and `stage_weight(k)` for any other scheme |
| `stage_partition(k)` | the partition flow `k` advances (1 or 2) | 0 for a Runge–Kutta form |
| `stage_euler_fraction(k)` | the forward-Euler step stage `k`'s residual takes, as a fraction of `dt`: $f_k = \max_i \beta_{ik}/\alpha_{ik}$ of the scheme's Shu–Osher form | the step a limiter must make admissible: see [Limiters](#limiters-and-forward-euler-steps). 0 when the scheme is not SSP; a splitting's flow: $c_k$ (0 if negative) |
| `imag_axis_bound()`, `real_axis_bound()` | the largest $\beta$ with $\lvert R(iy)\rvert \le 1$ on $[0, \beta]$ and with $\lvert R(-x)\rvert \le 1$ on $[0, \beta]$: a mode of frequency $\omega$ (a gyration, a wave) is stable for $\omega\,\Delta t \le$ `imag_axis_bound()`, a decay of rate $\lambda$ for $\lambda\,\Delta t \le$ `real_axis_bound()` | from the stability polynomial of the tableau; 0 for a splitting. euler and ssp-22 have no imaginary-axis interval (0) |
| `ssp_coefficient()` | the SSP coefficient $C$ of the scheme, from its Shu–Osher form; for a [downwind scheme](#downwind-stages), the one with $\tilde F$ on its stages of negative weight, computed from its tableau (`downwind_ssp_coefficient`) | 0 when the scheme is not SSP, and for a splitting; $\max_k f_k = 1/C$ (a downwind scheme: $f_k = 0$) |
| `requires_downwind()` | the scheme needs your downwind residual $\tilde F$: `ssp_coefficient()` holds only if you write it where `stage_residual_is_downwind(k)` asks | true for `ssp-downwind-75`, `-85`, `-95` only |
| `state_aliases_q()` | the form keeps the stage state in `q` (every form but Butcher, multistep and `FORM_IMEX_LOW_STORAGE`) | the per-stage `stage_state_is_q(k)` generalises it |
| `lookahead(k, bx, dt, q, u)` | in the window of stage `k`, after its residual: $u = q + \Delta t \sum_{r\le k} a_{k+1,r} R_r$ ($b_r$ at the last stage), the state of stage `k+1` (the step's result at the last stage) | Butcher form, an explicit scheme (a DIRK or an IMEX pair stops), any rank; see [Charge-conserving stage currents](/reference/particles#charge-conserving-stage-currents) |
| `stage_current(k, bx, h, jr, jk)`, `stage_current_in_place(k, bx, jr)`, `stage_current_admissible()` | $J_k = (H - \sum_{r<k} a_{k+1,r} J_r)/a_{k+1,k}$ ($b$ at the last stage): the stage current whose weighted sum with the earlier ones (`jr`, the caller's registers) is `h` (in place: `h` in `jr(..., k)` on entry, $J_k$ there on exit, bitwise the same, #15 5.2); whether every $a_{k+1,k}$ and $b_s$ is non-zero | Butcher form, an explicit scheme, rank 5; stops on an inadmissible scheme; `stage_current_admissible()` is false for a DIRK and an IMEX pair, which `stage_current` refuses |
| `initialize_companion(field, lb, ub [, partitions] [, registers] [, components])` | a stepper of the scheme, form and stages on q of the stepper `field`, for another state that advances with the field | see [Companion states](#companion-states) |
| `history([level])`, `history_view(h [, level])` | a level of [the history](#the-history), with the field's bounds (rank 5, rank k); level 1 by default (the [leapfrog](#leapfrog)'s filtered $U^{n-1}$) | null outside the history forms and past `history_levels()` |
| `history_levels()` | the levels of the history: $m_s$ solution levels, then $m_r$ residual levels | 0 outside the history forms |
| `history_is_ready()`, `restart_history()`, `resume_history(dt)`, `resume_history(dts)` | whether the next step is the scheme's own (not a start-up step); forget the history (the next steps are start-up steps); declare the history written back valid for steps of `dt` (or made with the steps `dts`, the newest first) | history forms (leapfrog, multistep) |
| `history_step(j)` | $\Delta t_{n-j}$, the step that made level $j$ of a multistep scheme (a variable-step scheme's checkpoint saves them) | 0 outside the multistep form |
| `stage_gamma(k)` | the coefficient of the implicit term of stage `k`, as a fraction of `dt`: a [fixed-point stage](#fixed-point-stages)'s state approximates the solution of $U = E + \gamma R(U)$, $\gamma = \Delta t$ `stage_gamma(k)` | $a_{ii}$ on the implicit stages of a [DIRK or an IMEX pair](#implicit-runge–kutta-stages) (stage 1 too when its row is implicit); 0 for every explicit stage (every stage of the explicit schemes, an explicit first row, a multistep scheme's stage 1 and start-up step) |
| `explicit_part()`, `explicit_part_view(e)` | the explicit part $E$ of an implicit stage, with the field's bounds (rank 5, rank k) | a DIRK or an IMEX pair: $E_i$, rebuilt at every `begin_stage(k)`; an implicit multistep step: made at `begin_stage(2)` (at `finish_step` for a one-stage step), valid until `finish_step`; null for the explicit schemes |
| `destroy()` | frees what the stepper owns | no finalizer: call it |

## Fields of rank 1 to 4

`initialize` takes the bounds of a field of any rank from 1 to 5. Below rank 5 it also takes `components`: whether
the field's first dimension holds its components. The field is then viewed as rank 5 with singleton dimensions
([the box](./kernels#fields-of-rank-1-to-4)). The four step procedures are generic over the rank of `q`, and `dq` and
`mask` have `q`'s rank. The box must be built at the field's rank:

```fortran
real(R_P), pointer :: q(:), u(:), r(:)        ! a scalar 1-D field q(0:n+1), one ghost cell each side
type(box)          :: bx

bx = box_interior(lb=[0], ub=[n+1], ngc=1, components=.false.)
call st%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[0], ub=[n+1], components=.false.)
call st%begin_step(bx, q)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   if (st%stage_state_is_q(k)) then ; u => q ; else ; call st%stage_state_view(u) ; endif
   call st%rhs_register_view(r)
   call residual(u, r)                       ! yours
   call st%end_stage(k, bx, dt, q)
enddo
call st%finish_step(bx, dt, q)
```

- **No copy.** A lower-rank `q` reaches the rank-5 procedures as the rank-5 array it is in memory, through an
  explicit-shape dummy, with no copy when it is contiguous. In a device build every array of a front (`q`, the mask,
  `dq`, `decay`, `u`, `r_end`) must be contiguous: a strided section is copied in and out on the host, which on
  device data reads and writes device memory from the host. A front that receives a strided array in a device build
  stops. nvfortran 26.9 does not let it get that far: it copies a strided actual into a contiguous temporary at the call
  of any assumed-shape dummy, even one with the `target` attribute, so the copy, and with device data the crash, comes
  from the caller's own call (#15 1.2). A host build keeps the copy, which is legal there.
- **Checked at every call:** the box and the stepper have `q`'s rank, and `q` has the bounds given to `initialize`.
- **The views.** `stage_state()` and `rhs_register()` keep their rank-5 result. A function cannot be generic on the
  rank of its result, so the rank-k pointers are the subroutines `stage_state_view(u)` and `rhs_register_view(r)`,
  with the field's bounds.
- **The stage contract is unchanged at every rank.** Its clauses apply to the cells of the box, whatever the rank.
- **Caller registers** (`registers=`) are for rank-5 fields only.

## The caller's registers

`initialize(..., registers=pool)` takes the registers from the caller instead of allocating them. The stepper checks
two things and stops on a mismatch:
- the array is rank 6 and contiguous, with the field's bounds `lb:ub` on dimensions 1–5;
- its slots are numbered from 1 on dimension 6, and there are at least `registers_needed(scheme, form)` of them.

It cannot check the rest:
- the actual must be a pointer or a target;
- in a device build it must be device memory;
- two steppers in use at the same time need two pools.

The stepper never frees a caller's pool, and does not need it zeroed: no form reads a register before writing it
([C3](/verification/contracts/stage-contract)).

## Stages on q

The state of a stage whose row of A is zero is `q` itself: the first stage of every explicit scheme (in SELAH's
catalogue, the only one). By default the Butcher form still copies it into its stage-state register. With
`stages_on_q=.true.` it does not:

```fortran
call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q), ub=ubound(q), stages_on_q=.true.)
! ...
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   if (st%stage_state_is_q(k)) then
      u => q                ! stage 1: fill the ghost cells of q, evaluate the residual on q
   else
      u => st%stage_state()
   endif
   ! ... ghost fill and residual of u into st%rhs_register()
   call st%end_stage(k, bx, dt, q)
enddo
```

During such a stage `stage_state()` is null, so a caller that does not ask `stage_state_is_q(k)` fails at once
instead of reading a stale register. The caller then writes the ghost cells of `q` at stage 1 (contract clause 3),
which the plain Butcher form leaves alone. The solution is bitwise that of the plain Butcher form. On the A30 the option
takes 6% off the integrator's SSP(5,4) step ([Performance](./performance)).

## Downwind stages

In Ruuth & Spiteri's downwind-biased SSP schemes (`ssp-downwind-75`, `ssp-downwind-85`, `ssp-downwind-95`,
[Schemes](/reference/schemes#downwind-ssp)) each stage evaluates either your residual $F$ or its downwind counterpart
$\tilde F$: the same derivative with the upwinding reversed, for which $u - \Delta t\,\tilde F(u)$ is contractive
up to the forward-Euler step. On the stages where `stage_residual_is_downwind(k)` is true, those whose weight $b_k$
is negative (their whole column of $A$ is $\le 0$), write $\tilde F$ instead of $F$ into the same `rhs_register()`;
nothing else changes: the Butcher form's $s + 1$ registers, its kernels, the stage window. Building $\tilde F$ is
yours, as $F$ is.

<<< @/examples/snippets/downwind-stages.F90{fortran}

The three schemes, their flags and their coefficient with $\tilde F$, then SSP(8,5) on the advection of a square wave
and a bump at $\Delta t = C\,\Delta x$, with $\tilde F$ on its fifth stage and with $F$ on every stage
(`docs/examples/src/downwind.F90`):

<<< @/examples/snippets/downwind-query.F90{fortran}

<<< @/examples/output/downwind.txt{text}

These schemes run in the Butcher form only, and `initialize` stops on a downwind tableau with a column of both signs
(`one_sign_columns`, the condition of Ruuth & Spiteri 2004, Eq. (2.3)). Writing $F$ where $\tilde F$ is asked keeps
the order (the tableau is of order 5 either way) but loses the strong stability.

`requires_downwind()` is true for these schemes, and `ssp_coefficient()` is then the SSP coefficient with $\tilde F$
($C = 1.1785$, $1.8757$, $2.6958$; [P2](/verification/properties/ssp-coefficients#the-downwind-ssp-schemes)):
the forward-Euler step of $F$ and the backward one of $\tilde F$ that bound $\Delta t \le C\,\Delta t_{FE}$ are
both yours. `stage_euler_fraction(k)` is $1/C$ on every stage. These schemes store no Shu–Osher form. At $r = C$
their canonical one, $\beta = |K|(I + C|K|)^{-1}$, $\alpha = C\beta$, is nonnegative (that is what $C$ means), and
every ratio $\beta_{ik}/\alpha_{ik}$ is $1/C$. A limiter then makes $Y_k + (\Delta t/C)\,F(Y_k)$ admissible on a
stage of $F$, and $Y_k - (\Delta t/C)\,\tilde F(Y_k)$ on a stage of $\tilde F$
([Limiters](#limiters-and-forward-euler-steps)).

## Residuals already in their register

Two of the Butcher form's stage-1 residuals are known before their stage, and `stage_needs_residual(k)` says so:

- **A step begun again.** After a rejected step (its stages and `step_error` done, no `finish_step`), `begin_step`
  opens the step again on the same `q`. Stage 1, whose row of A is zero, has the same state and time whatever the new
  `dt`: its residual is still in its register. Every scheme whose first row is explicit (not an SDIRK, whose stage 1
  is implicit), no option.
- **First same as last** (`fsal=.true.`, `first_same_as_last()` schemes: `dopri-54`, `calvo-65`). The last stage's
  state is $q^{n+1}$ and its time $t^{n+1}$: its residual is the next step's first. `begin_step` swaps the roles of
  stage 1's register and the last stage's instead of copying (#15 2.3): the stage states, the update, the estimates
  and the dense outputs read their residuals through the lists of the [kernels](./kernels) for the current parity,
  and `rhs_register()` points where the active stage's residual goes. `decay=` and `step_constraint`, whose kernels
  have no lists, first put the registers back in order (one copy, or a swap through the stage-state register after
  the last stage). `selah_test_fsal`: the swapped registers give, bitwise, the step of a caller that copies the last
  residual into stage 1's register itself, over 12 steps with 4 rejections and the dense outputs. Without the option
  the stepper keeps nothing across steps.
- **The RKC2 estimate** (`fsal=.true.` in `FORM_RKC`). The step has $s + 1$ stages, the last evaluating $F(Y_s)$ on
  $q^{n+1}$ for the estimate; its register becomes the next step's $F(Y_0)$, by index, with no copy. A step begun
  again after a rejection keeps $F(q^n)$ too. `selah_test_rkc`: $1 + \sum_n s_n$ evaluations over a run whose $s$
  changes every step, bitwise a fresh stepper per step.

```fortran
call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=lbound(q), ub=ubound(q), fsal=.true.)
! ...
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   if (st%stage_needs_residual(k)) then
      ! ... ghost fill and residual of the stage state into st%rhs_register()
   endif
   call st%end_stage(k, bx, dt, q)
enddo
```

The stepper cannot see `q` change between steps. A caller that changes it (a limiter after the step, a regrid, another
flow of a splitting, a step abandoned) calls `invalidate_residuals()` first, and stage 1 is evaluated again. A caller
that does not ask `stage_needs_residual` writes the residual anyway and gets the same step: bitwise for a step begun
again, and to rounding for the first-same-as-last stage, whose state and $q^{n+1}$ the kernels sum in the same order
(bitwise with gfortran). Not with `decay=`. `selah_test_fsal`: 6 and 8 evaluations per step for `dopri-54` and `calvo-65` instead of
7 and 9, the solution after 100 steps bitwise that of the run evaluating every stage; $s - 1$ evaluations for a step
begun again, bitwise a fresh step.

## Companion states

A state that advances with the field in the same step, its residual built inside the field's at each stage (particles
pushed by the fields of each stage, the auxiliary fields of a perfectly matched layer), is the same scheme applied to
another state. A **companion** is a second stepper with the field stepper's scheme, form and stages on q, driven by
the same calls in the same stage window:

```fortran
call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb, ub)                      ! the field
call sp%initialize_companion(st, lb=[1, 1], ub=[8, np_max], components=.true.) ! the particles, (8, np_max)
! each step, n particles active, components 1:6 evolving
bp = box_range(lb=[1, 1], lo=[1, 1], hi=[6, n], components=.true.)
call st%begin_step(bx, q) ; call sp%begin_step(bp, p)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q) ; call sp%begin_stage(k, bp, dt, p)
   ! the residuals of both: the particles' from the stage fields, the field's from the stage particles
   call st%end_stage(k, bx, dt, q) ; call sp%end_stage(k, bp, dt, p)
enddo
call st%finish_step(bx, dt, q) ; call sp%finish_step(bp, dt, p)
! then what the caller does on the final state: particle wrap and migration
```

The companion's bounds are a **capacity**; the box of each call is the active part: the particles `1..n` of a pool
whose `n` changes between steps, the components that evolve (charge and mass, components 7:8, stay as they are). The
kernels never touch the rest. A layout with the particles first, `(np, 8)` (the device's), is a rank-2 field with
`components=.false.` whose box ranges over `1:n` and `1:6`. Re-initialise the companion when its shape changes (a
regrid): between steps its registers are scratch. Stepped together, field and companion are bitwise the two stepped as
one state (`selah_test_companion`, every form). The stage window of the two must coincide: a companion's stage state
and residual register are, like the field's, null outside it.

## A decay integrated exactly

For a state $\psi' = g - \lambda\psi$ with $\lambda \ge 0$ per element and constant in time, the auxiliary fields of
a perfectly matched layer (PML) above all, the decay is often far stiffer than the rest: $\lambda\Delta t$ beyond the
scheme's real-axis bound makes the explicit stages blow up. Pass the rate as `decay` (an array of the state's shape) at
every `begin_stage` and at `finish_step`, and write the source $g$ alone as the residual:

```fortran
call sp%begin_stage(k, bp, dt, psi, decay=lambda)   ! psi: a companion of the field stepper
! ... the residual: g = (sigma/kappa^2) d_n F only, without -lambda psi
call sp%finish_step(bp, dt, psi, decay=lambda)
```

With $z = -\lambda\Delta t$ the state of stage $i$ is $e^{c_i z}\psi^n + \varphi_1(c_i z)\,\Delta t\sum_j a_{ij} g_j$
and the step $e^{z}\psi^n + \varphi_1(z)\,\Delta t\sum_j b_j g_j$, $\varphi_1(z) = (e^z - 1)/z$: exponential Euler on
the Runge–Kutta-averaged source, the Runge–Kutta analogue of the convolutional PML of Roden & Gedney (2000). It is exact
for a source frozen over the step and for static equilibria at any $\lambda\Delta t$, stable for any $\lambda\Delta t$,
second order with a varying source (whatever the scheme's order), and bitwise the explicit step where $\lambda = 0$
(nvfortran's optimised build: within a few ulp for the 13- and 14-stage schemes, [P5](/verification/properties/decay)).
The Butcher form only, no mask, no `dq`.

The source is stiff too ($g \propto \hat\sigma$): inside a stiff layer the coupled field–ψ system has a smaller
stable step than either part alone. Take the time step from the coupled limit, not from a CFL condition and a
$\lambda\Delta t$ condition separately (`notes/companions-pushers-pml.md` §5 has the coupled limits of the catalogue).

## Masks

With `mask` present the kernels update the active cells only: a cell is active where `mask(..., mask_comp) < 0`
(ADAM's immersed-boundary distance, negative in the fluid; `mask_comp` defaults to the last component). The masked
cells of `q` keep their values through the step, in every form.

The stage state is another matter. The forms other than Butcher keep it in `q`, so its masked cells hold $q^n$. The
Butcher form builds it in a register, and a masked cell of that register is left as it was: the previous stage's,
the previous step's, or the register's initial value. A caller whose residual reads masked cells (an immersed
boundary extrapolating from the solid side, a stencil that reaches into a solid block) asks for the **mask policy**
at initialisation:

```fortran
call st%initialize(scheme, FORM_BUTCHER, lb, ub, masked_q=.true.)
```

and the masked cells of every stage state then hold $q^n$, written by the stage-state kernel in the same pass that
builds the active cells (no extra pass over the field). This is the Runge–Kutta solution of $u' = 0$ in the masked
cells. Bitwise, it is what a caller gets by copying $q^n$ into the masked cells of the stage state itself after
`begin_stage` (ADAM's adapter did so before szaghi/adam#134; `selah_test_stepper_options`). Default `.false.`: the
register's masked cells are left untouched. A caller whose masked cells must evolve within the step (ghost values of
an immersed boundary rebuilt from the fluid at every stage) still writes them itself, between `begin_stage` and its
residual.

## Time-dependent residuals

A residual that depends on time (boundary conditions, sources, forcing) is evaluated at
`t + st%stage_time(k)*dt`:

```fortran
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   ! ... the residual of the stage state at time t + st%stage_time(k)*dt into st%rhs_register()
   call st%end_stage(k, bx, dt, q)
enddo
call st%finish_step(bx, dt, q)
t = t + dt
```

In a Runge–Kutta form `stage_time(k)` is the abscissa $c_k$. A splitting needs a definition: its sub-flows are
explicit Euler steps of one partition, exact only when that partition's residual does not depend on its own variables.
Time is a variable with $t' = 1$, so it advances with the flows of the partition whose residual does **not** depend
on $t$ (those flows stay exact), and it is frozen through the flows of the other one (which stay exact too, their
residual taken at a fixed time). `stage_time(k)` is therefore the sum of the fractions of the *other* partition's flows
before flow $k$. Strang, partition 1 first, flows $(1, \tfrac12), (2, 1), (1, \tfrac12)$: `stage_time` is
$0, \tfrac12, 1$. If partition 2 depends on time, its flow sees $t + \Delta t/2$; if partition 1 does, its flows see
$t$ and $t + \Delta t$. Either way the composition keeps its order (measured: `selah_test_nonautonomous`).

When **both** partitions' residuals depend on time, no sub-flow is exact and no stage time gives the composition's
order: split the problem so that one partition's residual is autonomous.

## Limiters and forward-Euler steps

A strong-stability-preserving (SSP) scheme is a convex combination of forward-Euler steps. In its Shu–Osher form,
stage $i$ is

$$Y_i = \sum_{k<i} \alpha_{ik} \left( Y_k + \Delta t\, \frac{\beta_{ik}}{\alpha_{ik}} F(Y_k) \right),
\qquad \alpha_{ik} \ge 0,\ \beta_{ik} \ge 0,\ \textstyle\sum_k \alpha_{ik} = 1 ,$$

so the residual of stage $k$ enters forward-Euler steps of $\Delta t\, \beta_{ik}/\alpha_{ik}$ from $Y_k$. A
limiter that makes $Y_k + \tau F(Y_k)$ admissible (positive density and pressure, a bound) for $\tau = f_k \Delta t$,
with $f_k$ = `stage_euler_fraction(k)` $= \max_i \beta_{ik}/\alpha_{ik}$, makes it admissible for every
$0 \le \tau \le f_k \Delta t$ ($Y_k + \tau F$ is then a convex combination of $Y_k$ and that state, and the set
is convex). Every later stage and the step are then convex combinations of admissible states (Zhang & Shu 2010;
Gottlieb, Ketcheson & Shu 2011). The limiter's step is $f_k \Delta t$, not $\Delta t$:

```fortran
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   ! ... the residual of the stage state into st%rhs_register()
   tau = st%stage_euler_fraction(k) * dt
   ! ... the limiter: the state of stage k plus tau times its residual admissible (a source term time-centred within
   !     that forward-Euler step at tau/2)
   call st%end_stage(k, bx, dt, q)
enddo
```

| Scheme | $f_k$ | $C$ |
|---|---|---|
| `euler`, `ssp-22`, `ssp-33` | 1 every stage | 1 |
| `ssp-54` | 0.3918, 0.6631, 0.6631, 0.6631, 0.5844 | 1.508 |
| `ssp-104` | 1/6 every stage | 6 |
| `ssp-downwind-75`, `-85`, `-95` | $1/C$ every stage (0.8485, 0.5331, 0.3709), the step $Y_k - f_k \Delta t\,\tilde F(Y_k)$ on a stage of $\tilde F$ | 1.179, 1.876, 2.696 with $\tilde F$ |
| `rk4`, `lsrk-33`, `lsrk-54` | 0 (not SSP: no positivity guarantee) | 0 |

Taking $\Delta t$ for every stage is exact for euler, ssp-22 and ssp-33, and over-limits ssp-54 and ssp-104: it
enforces a forward-Euler step longer than the scheme takes. Taking less than $f_k \Delta t$ loses the guarantee
(`selah_test_stage_euler`: the decay $u' = -\lambda u$ at $\lambda \Delta t = 20$, limited with $f_k \Delta t / 2$,
goes negative; with $f_k \Delta t$ it does not). $f_k$ is the same in every storage form of a scheme: the stages are
the same. The time step itself is bounded by $\Delta t \le C\,\Delta t_{FE}$, `ssp_coefficient()` times the
forward-Euler limit of the residual.

## Leapfrog

`FORM_LEAPFROG` ([schemes](./schemes#leapfrog)) is the one form whose registers are not scratch after `finish_step`:
its history, the filtered $U^{n-1}$, carries over to the next step. Item 5 of the stage contract holds for every
other register.

- **Start-up.** The first step after `initialize` or `restart_history()` has no $U^{n-1}$. It is one `ssp-22` step in
  the two-register form: `stages()` is 2 for that step (`stage_time` 0 and 1) and 1 afterwards, so ask `stages()` at
  every step, as the loop above does. The start-up keeps the global order 2 and excites the computational mode at
  $O(\Delta t^4)$ on an oscillation.
- **A constant step.** A leapfrog step with a `dt` other than the start-up's stops the program. When `dt` changes (a CFL
  limit), call `restart_history()`: the next step is a start-up with the new `dt`.
- **What `q` holds.** After `finish_step`, `q` is the singly filtered $U^{n+1}$, offset from the solution by
  $(\alpha-1)d = O(\nu(1-\alpha)\Delta t^2)$ ([schemes](./schemes#leapfrog)); the history is the doubly filtered $U^n$.
  Both are the state: a checkpoint saves both, as they are.
- **Checkpoints.** Save `q` and `history()` (`history_view(h)` below rank 5) after `finish_step`; to restart, write both
  back and call `resume_history(dt)`. The run continues bitwise.
- **Regrids.** Prolong the history with `q` and call `resume_history(dt)`, or call `restart_history()`.
- **Queries.** `stage_time` 0; `stage_weight` 0 (the filtered step is not a weighted sum of residuals, so a flux
  register cannot telescope it); `stage_euler_fraction` 0 (1 on the start-up's stages); `ssp_coefficient` 0;
  `imag_axis_bound` and `real_axis_bound` those of the filter.
- **Not with the leapfrog.** `decay=`, `dq`, `lookahead` and `stage_current` are the Butcher form's. A mask works as in
  the other forms; a masked cell's history is left untouched. A companion (`initialize_companion`) takes the field's
  filter.

## The history

`FORM_MULTISTEP` runs the linear multistep schemes ([schemes](./schemes#linear-multistep-schemes)): `ab-<k>`. A step
of a $k$-step scheme reads earlier levels: $m_s$ solution levels $U^{n-1}, \dots, U^{n-m_s}$ and $m_r$ residual levels
$R^{n-1}, \dots, R^{n-m_r}$ (`lmm_history`). The stepper keeps them in two rings of registers, which survive
`finish_step` and are part of the solution's state, as the leapfrog's history is.

- **One stage, one residual.** Stage 1 is evaluated on `q` ($U^n$, at `stage_time` 0); its residual, written into
  `rhs_register()`, is $R^n$ at the head of the residual ring. A multistep-multistage scheme (`msrk-ssp-*`) has more
  stages: stage $k \ge 2$ is built at `begin_stage` in the stage-state register (`stage_state_is_q(k)` false) from the
  levels and the stage residuals of this step, its residual written into its own register. `finish_step` forms
  $U^{n+1} = \sum_j a_j U^{n+1-j} + \Delta t\sum_j b_j R^{n+1-j}$ in one pass over the box, writing $U^n$ into the
  solution ring as it goes, and the rings turn by one index. Nothing is copied, and no residual is evaluated twice
  (FOODIE's Adams–Bashforth evaluated all $k$ of them at every step).
- **The order of the sums** is the order of the levels, newest first, whatever slot the ring puts each level in: the
  slots of every phase of the rings are tabulated at `initialize` (on the device in a device build), and the kernel
  `selah_history` reads them. So a run restarted from a checkpoint, whose rings start at another phase, is bitwise
  the uninterrupted run.
- **The levels.** `history_levels()` is $m_s + m_r$; level $j \le m_s$ is $U^{n-j}$, level $m_s + j$ is $R^{n-j}$,
  with $U^n$ the state `q` holds (after `finish_step`, the history of the next step). `history_view(h, level)` gives
  each at the field's rank and bounds. `ab-<k>`: $k - 1$ residual levels, no solution level.
- **Start-up.** The first steps after `initialize` or `restart_history()` have no history. Until the history holds
  every level, each step is a step of the built-in start-up scheme, `multistep_starter(scheme)`: the catalogue's
  explicit Runge–Kutta scheme of fewest stages with order $\ge p - 1$ (`starter_for_order`: `euler`, `ssp-22`,
  `ssp-33`, `rk4` or `ssp-54` when SSP, `cash-karp-54`, `calvo-65`, `feagin-108` up to order 10), which keeps the
  global order $p$. `stages()` is the starter's for those steps (ask it at every step), `stage_time` its abscissae,
  `stage_euler_fraction` its fractions; its stages past the first have their state in the stage-state register
  (`stage_state_is_q(k)` false, `state_aliases_q()` false for this form). The residual of each starting state, its
  stage 1, enters the residual ring as it is evaluated: no residual is evaluated twice. `ab-<k>` takes $k - 1$ such
  steps, with the starter's stage registers on top of the rings in `registers_needed` (`ab-5`: `rk4`, 5 + 4
  registers). Past order 11 (`ab-12` to `ab-16`) no starter has the order: the caller writes the history, each level
  through `history_view`, then `resume_history(dt)` ([Checkpoint](/cookbook/checkpoint) shows two `ssp-33` steps
  doing it by hand), and a step before that stops the program. Either way the start-up steps keep one `dt`.
- **A constant step.** A step with a `dt` other than the history's stops the program (D7 of #10: the coefficients are
  those of a constant step). When `dt` changes, `restart_history()`, and a new history. The variable-step SSP
  schemes (`lmm-ssp-vss-*`) are the exception: they keep the steps that made their levels and recompute their
  coefficients from the step ratios at every step (one small device copy when they change, none at a constant step);
  `ssp_coefficient()` and `stage_euler_fraction(1)` follow.
- **Checkpoints.** Save `q` and every level after `finish_step`; to restart, write them back into a new stepper and call
  `resume_history(dt)`. The run continues bitwise. A variable-step scheme also saves its steps,
  `history_step(j)` for $j = 1, \dots, k - 1$ ($\Delta t_{n-j}$, the newest first), and resumes with
  `resume_history(dts)`.
- **Regrids.** Prolong `q` and every level, then `resume_history(dt)` ([AMR](/cookbook/amr)); or `restart_history()`.
- **Queries.** `stage_weight` 0 (the step is not a weighted sum of this step's residuals: no flux telescoping);
  `stage_euler_fraction` 0 and `ssp_coefficient` 0 for `ab-<k>`, $b_1/a_1$ and $C$ for the SSP schemes; `imag_axis_bound` and `real_axis_bound` from the
  root condition (`lmm_imag_axis_bound`, `lmm_real_axis_bound`).
- **Not in this form.** `decay=`, `dq`, `lookahead` and `stage_current` are the Butcher form's. A mask works as in the
  other forms: a masked cell's levels are left untouched. The leapfrog's own form, `FORM_LEAPFROG`, keeps its history
  with the same calls (one solution level, rings of length 1) and its own filtered step.

## Fixed-point stages

The implicit multistep schemes ([schemes](./schemes#the-implicit-multistep-schemes): `am-<k>`, `abm-<k>`, `bdf-<k>`) advance

$$U^{n+1} = E + \gamma R(U^{n+1}),\qquad E = \sum_j a_j U^{n+1-j} + \Delta t \sum_{j\ge1} b_j R^{n+1-j},\qquad \gamma = \Delta t\,b_0,$$

by $m$ fixed-point iterations $U \leftarrow E + \gamma R(U)$, each one a stage with the caller's residual, as FOODIE
does (D9 of #10): no callback, the stage contract unchanged.

- **The stages.** Stage 1 is on `q` ($U^n$, at `stage_time` 0); its residual $R^n$ is the residual ring's head and also
  the first iteration's residual, as the iterations start from $U^n$. `begin_stage(2)` makes $E$ once, one pass over
  the levels into its register, and the first iterate $E + \gamma R^n$. Every later stage's state is
  $E + \gamma R(Y_{k-1})$, made in place over that residual by `selah_lincomb` (two registers, by turns state and
  residual: 3 streams per iteration). `finish_step` writes $q = E + \gamma R(Y_m)$, $U^n$ into the solution ring. So
  `stages()` $= m$ and $m$ residuals per step; no residual of the history is evaluated again (FOODIE's defect F4).
  Every iterate is at $t^{n+1}$ (`stage_time` 1). A predictor-corrector (`abm-<k>`) has one more stage: stage 2's
  state is the predictor's step (`multistep_predictor`), the iterations start from it, `stages()` $= m + 1$.
- **The iterations**, `initialize(..., iterations=m)`: by default `multistep_iterations(scheme)`, the fewest that keep
  the scheme's order. From $U^n$ each iteration gains one order, so `am-<k>` (order $k + 1$) takes $k + 1$ and
  `bdf-<k>` (order $k$) $k$;
  `abm-<k>` starts from a prediction of its order and takes 1. FOODIE's
  default is 1, a first-order step for every `am-<k>`; `iterations=1` reproduces it.
- **Where they converge.** The iterations contract where $\lvert\gamma\lambda\rvert < 1$ for the eigenvalues
  $\lambda$ of the residual's Jacobian; a stiff problem diverges, as FOODIE's does. `imag_axis_bound()` and
  `real_axis_bound()` are those of the step the $m$ iterations make (`fixed_point_imag_axis_bound` and
  `fixed_point_real_axis_bound` of [Schemes](./schemes#the-implicit-multistep-schemes)), not the converged scheme's:
  `am-1` (the trapezoid rule, A-stable) iterated twice is Heun's method, real-axis bound 2, imaginary 0.
- **A solver of your own** (D9 of #10). `stage_gamma(k)` is $b_0$ for the fixed-point stages ($\gamma = \Delta t$
  `stage_gamma(k)`; 0 for stage 1 and every explicit stage), `explicit_part()` (`explicit_part_view(e)`) is $E$
  from `begin_stage(2)` to `finish_step`. A caller who solves $U = E + \gamma R(U)$ by its own Newton iteration
  writes the solution into `stage_state()` of a fixed-point stage before evaluating the residual there; with
  `iterations=2`, stage 2 is the last one, and the update $E + \gamma R(U)$ returns $U$ to its rounding. The solver
  stays the caller's (P2): [A step of your own](/cookbook/own-step#an-implicit-step-with-your-own-solver).
- **Solvers for that stage** (#11, D1: objects the caller drives inside the stage, the stage contract unchanged):
  `newton_solver` (Newton cell by cell, for terms that couple the components of one cell),
  `anderson_mixing` (Anderson's acceleration of the iterations $U \leftarrow E + \gamma R(U)$: no Jacobian, one
  residual and one reduction per iteration, converging where they diverge), `newton_krylov` (Newton–GMRES,
  matrix-free, for terms that couple the cells far beyond the explicit bound) ([Stiff terms](/cookbook/stiff)).
- **Registers.** Two stage registers and $E$ on top of the rings: `am-1`, 4 (`registers_needed`). The start-up, the
  history, checkpoints and a change of `dt` are those of [the history](#the-history).

## Implicit Runge–Kutta stages

A DIRK's stage $i$ solves $Y_i = E_i + h\,a_{ii}\,R(t^n + c_i h, Y_i)$, with $E_i = q^n + h\sum_{j<i} a_{ij} K_j$ and
$K_j$ the stage derivatives of the earlier stages. It is the equation of a [fixed-point stage](#fixed-point-stages),
one per row of the tableau, and SELAH poses it the same way (D1): the stepper builds $E_i$, the caller solves, the
stepper never calls back.

![An implicit stage with the caller's solver](/guide/conv-implicit.png)

*An implicit stage with your solver: the stepper builds $E_i$, you solve the stage in place, the stepper recovers
$K_i$ (`docs/scripts/make_convention_figures.py`).* Each implicit stage runs in one of two modes, chosen at `initialize` by `iterations`:

- **Your solver** (`iterations=0`). Stage $i$ is one stage of the step. `begin_stage` writes $E_i$ into
  `stage_state()` (the solver's initial guess) and into `explicit_part()`; `stage_gamma(k)` is $a_{ii}$. Your solver
  (`newton_solver`, `anderson_mixing`, `newton_krylov`, or your own) solves $U = E + \gamma R(U)$,
  $\gamma = \Delta t$ `stage_gamma(k)`, and writes the solution into `stage_state()`. No residual is written:
  `stage_needs_residual(k)` is false, and `end_stage` recovers $K_i = (Y_i - E_i)/(\Delta t\,a_{ii})$ (D2), which
  satisfies the stage equation the solver met, without amplifying the solver's error by the stiffness
  (`notes/dirk-imex.md`, §2).
- **Fixed-point iterations** (`iterations=m`, $m \ge 1$, the default $m = p$): stage $i$ is $m$ stages of the step,
  each a fixed-point iteration $U_l = E_i + \gamma R(U_{l-1})$ from $U_0 = E_i$, each with your residual in
  `rhs_register()`, as the implicit multistep schemes do (D6). They converge where $\lvert\gamma\lambda\rvert < 1$ for
  the eigenvalues $\lambda$ of the residual's Jacobian: a non-stiff default that needs no solver. Every stiff use goes
  through your solver.

A stage with $a_{ii} = 0$ (the explicit first stage of an ESDIRK) is an explicit stage in both modes: its state is
$E_i$, its residual is evaluated, `stage_gamma(k)` is 0.

| Query, stage `k` | your solver (`iterations=0`) | fixed-point iterations (`iterations=m`) |
|---|---|---|
| `stages()` | $s$ | the explicit stages, plus $m$ per implicit stage |
| `stage_state()` after `begin_stage(k)` | $E_i$, to be overwritten by the solved $Y_i$ | $U_{l-1}$ |
| `stage_gamma(k)` | $a_{ii}$ | $a_{ii}$ |
| `explicit_part()` | $E_i$, from `begin_stage(k)` to `end_stage(k)` | $E_i$, over row $i$'s iterations |
| `stage_needs_residual(k)` | false on an implicit stage | true |
| `stage_time(k)` | $c_i$ | $c_i$ on every iteration of row $i$ |
| `stage_weight(k)` | $b_i$ | $b_i$ on row $i$'s last iteration (its residual is $K_i$), 0 on the earlier ones |

The Butcher form keeps $s + 2$ registers: the stage state, $s$ stage derivatives and $E_i$, which the recovery needs
until `end_stage` and which is rebuilt for every stage. A flux register that refluxes the stage fluxes needs the flux
at the solved $Y_i$: with your solver, evaluate it there (the residual is not needed for the step, only for the
register).

## Fully implicit stages

A fully implicit scheme (`FIRK_SCHEMES`: Gauss, Radau IIA, Lobatto IIIC, [Schemes](./schemes#fully-implicit-runge–kutta-schemes))
couples its stages: $Y_i = u^n + Z_i$, $Z_i = \Delta t\sum_j a_{ij} R(t^n + c_j\Delta t, Y_j)$ for every $i$ at once.
No stage follows from the ones before it, so there is no stage window: the stepper runs them in
`FORM_FULLY_IMPLICIT`, with $3s$ registers (the increments $Z_i$, the residuals $R(Y_i)$, the stage states $Y_i$),
and you iterate the coupled system in **iteration windows** (#17, D2):

```fortran
call st%initialize('radau-iia-3', FORM_FULLY_IMPLICIT, lb=lbound(q), ub=ubound(q), iterations=0_I4P)
call st%begin_step(bx, q)                        ! Z_i = 0, the first guess
do it=1, max_iterations
   call st%begin_iteration(it, bx, q)            ! the stepper builds every Y_i = q + Z_i
   do i=1, st%stages()
      y => st%stage_state(i)                     ! yours: fill its ghost cells, evaluate R at t^n + c_i dt
      call residual(y, st%rhs_register(i))
   enddo
   call newton_update(st)                        ! yours: update every Z_i through st%stage_increment(i)
   call st%end_iteration(it)
   if (converged) exit                           ! yours: the norm over your boxes and ranks
enddo
call st%finish_step(bx, dt, q)                   ! q + sum_i d_i Z_i
```

- **Your solver** (`iterations=0`). The equation is $Z - \Delta t\,(A\otimes I)R(u^n + Z) = 0$; a simplified Newton
  iteration with your Jacobian $J$ frozen at the step's start (D3) solves
  $(I - \Delta t\,A\otimes J)\,\Delta Z = -Z + \Delta t\,(A\otimes I)R$, per cell or across cells; the number of windows and
  the convergence test are yours, as for every implicit stage in SELAH.
- **SELAH's solve** (`iterations=m`, $m \ge 1$; #17, 2.2), when $R$'s stiff part couples only the components of a cell
  (a relaxation, a chemical source): you write the block Jacobian once per step, `jac(cell, v, w)` $= \partial R_v/\partial
  y_w$ shaped like `selah_newton`'s `NEWTON_BLOCK` (the field with one more dimension of the components, device
  resident in a device build), and in each window, after the residuals, `solve_iteration(bx, dt, jac, dmax)` makes
  the simplified Newton step in place. Per cell it is one real $m\times m$ solve, $(\gamma/\Delta t - J)$, for the real
  eigenvalue of $A^{-1}$ (three stages) and one complex one, $((\alpha_k - i\beta_k)/\Delta t - J)$, per pair (one for two
  and three stages, two for the four-stage schemes of #19), through the
  scheme's typed transformation $T^{-1}A^{-1}T = \Lambda$ (Butcher 1976; [Schemes](./schemes#fully-implicit-runge–kutta-schemes)),
  not one $sm\times sm$ solve. `dmax` is the box's largest $|\Delta Z|/(\mathrm{atol} + \mathrm{rtol}\,|Y|)$ (optional
  `atol`, `rtol`; defaults $10^{-12}$, $10^{-10}$): reduce it over your boxes and ranks; at most $m$ windows per step (an
  error stop past them), every window and `finish_step` with the same `dt`:

  ```fortran
  call st%initialize('radau-iia-3', FORM_FULLY_IMPLICIT, lb=lbound(q), ub=ubound(q), iterations=10_I4P)
  call st%begin_step(bx, q)
  call jacobian(q, jac)                          ! yours: dR_v/dy_w per cell, frozen for the step
  do it=1, 10
     call st%begin_iteration(it, bx, q)
     do i=1, st%stages()
        call residual(st%stage_state(i), st%rhs_register(i))
     enddo
     call st%solve_iteration(bx, dt, jac, dmax)  ! SELAH: Z updated per cell
     call st%end_iteration(it)
     call reduce_max(dmax)                       ! yours: over boxes and ranks
     if (dmax <= 1._R_P) exit
  enddo
  call st%finish_step(bx, dt, q)
  ```

  The same step is `newton_firk_update` in `selah_newton`, for a caller that keeps its own registers.
- **The update** is $q^{n+1} = q^n + \sum_i d_i Z_i$ with $d = A^{-T}b$, so that it equals $\Delta t\sum_j b_j R(Y_j)$ once the
  stages are solved, without multiplying a residual by $\Delta t$ (the stiff-safe form of #13's D2): exactly
  $q^n + Z_s$ for the stiffly accurate schemes (Radau IIA, Lobatto IIIC).
- **The first guess** is $Z = 0$; `stage_increment(i)` is valid from `begin_step` to `finish_step`, so you may set
  another (an extrapolation of the previous step's) before the first window.

| Query | Fully implicit stages |
|---|---|
| `stages()` | $s$ |
| `stage_state(i)`, `rhs_register(i)` | $Y_i$ and its residual's register inside a window; **null** outside one |
| `stage_state()`, `rhs_register()` (no index) | **null**: there is no stage window |
| `stage_increment(i)` | $Z_i$, from `begin_step` to `finish_step` |
| `stage_time(i)`, `stage_weight(i)` | $c_i$ and $b_i$, the weight of $R(Y_i)$ in the converged step (a flux register's) |

`begin_stage` and `end_stage` stop the program on a fully implicit scheme; `begin_iteration` on any other; windows are
numbered 1, 2, … in each step; `finish_step` stops inside an open window or before the first. Not with `dq=`,
`decay=`, companions, `lookahead`, stage currents, `step_error`, dense output or the starting-step calls.
`selah_test_firk_window` checks the contract and the update against each family's Padé approximant
([C3 Stage contract](/verification/contracts/stage-contract)).

## IMEX stages

An implicit–explicit (additive) pair integrates $y' = R^{\mathrm E} + R^{\mathrm I}$ with an explicit tableau on
$R^{\mathrm E}$ and a DIRK on $R^{\mathrm I}$, on the same stages (D3). Stage $i$ solves
$Y_i = E_i + h\,a^{\mathrm I}_{ii}R^{\mathrm I}(Y_i)$ with
$E_i = q^n + h\sum_{j<i}(a^{\mathrm E}_{ij}K^{\mathrm E}_j + a^{\mathrm I}_{ij}K^{\mathrm I}_j)$, then evaluates
$K^{\mathrm E}_i = R^{\mathrm E}(Y_i)$; the step is
$q^{n+1} = q^n + h\sum_i(b^{\mathrm E}_iK^{\mathrm E}_i + b^{\mathrm I}_iK^{\mathrm I}_i)$. The implicit part is a
DIRK's stage, posed the same way ([Implicit Runge–Kutta stages](#implicit-runge–kutta-stages)): the stepper builds
$E_i$, the caller solves, nothing is called back.

- `rhs_register()` takes the explicit residual $R^{\mathrm E}$, and `rhs_implicit_register()` the implicit one
  $R^{\mathrm I}$ (`rhs_implicit_register_view(r)` for a field of rank below 5); it is null outside a stage window and
  for every scheme that is not a pair.
- `stage_needs_residual(k)` says whether $R^{\mathrm I}$ is to be written, `stage_needs_explicit_residual(k)` whether
  $R^{\mathrm E}$ is (for any other scheme it is `stage_needs_residual(k)`).
- With your solver (`iterations=0`) you solve the stage for $R^{\mathrm I}$, write the solved $Y_i$ into `stage_state()`
  and then $R^{\mathrm E}(Y_i)$ into `rhs_register()`; $K^{\mathrm I}_i$ is recovered as for a DIRK. With fixed-point
  iterations each iteration stage takes $R^{\mathrm I}$, and the last of row $i$ also $R^{\mathrm E}$, at its state
  $U_{m-1}$, as its $R^{\mathrm I}$ (the step keeps the order $\min(p, m)$).
- `stage_time(k)` is $c^{\mathrm E}_i$ and `stage_time_implicit(k)` $c^{\mathrm I}_i$: evaluate each term at its own
  time. They differ in the pairs of Pareschi and Russo.
- `stage_weight(k)` is $b^{\mathrm E}_i$ and `stage_weight_implicit(k)` $b^{\mathrm I}_i$ (D7), on the stage whose
  residuals are the row's derivatives (as `stage_weight` for a DIRK), equal where the pair shares its weights.
- `stage_gamma(k)` is $a^{\mathrm I}_{ii}$, `explicit_part()` is $E_i$, `real_axis_bound()` and `imag_axis_bound()`
  are the explicit tableau's (the bound on $R^{\mathrm E}$'s eigenvalues).
- Registers, Butcher form: $2s + 2$, the stage state, $K^{\mathrm E}_j$ and $K^{\mathrm I}_j$ interleaved (so that
  $E_i$ is one pass over $2(i-1)$ registers) and $E_i$. A pair of depth 2 or 3 also runs in `FORM_IMEX_LOW_STORAGE`,
  $2r$ registers whatever its stages ([Forms](#forms)).

| Query, stage `k` of row $i$ | your solver (`iterations=0`) | fixed-point iterations (`iterations=m`) |
|---|---|---|
| `stage_needs_residual(k)`: $R^{\mathrm I}$ | false on an implicit row | true |
| `stage_needs_explicit_residual(k)`: $R^{\mathrm E}$ | true | on row $i$'s last iteration (and an explicit row) |
| `stage_time(k)`, `stage_time_implicit(k)` | $c^{\mathrm E}_i$, $c^{\mathrm I}_i$ | the same on every iteration of row $i$ |
| `stage_weight(k)`, `stage_weight_implicit(k)` | $b^{\mathrm E}_i$, $b^{\mathrm I}_i$ | on row $i$'s last iteration, 0 on the earlier ones |

Not with `decay=`, companions, `lookahead`, stage currents, the starting-step calls or `hermite_output` (two residuals
per stage). A rejected step begun again keeps stage 1's two residuals when row 1 is zero in both tableaux.

## Forms

| Form | Registers | Schemes |
|------|-----------|---------|
| `FORM_BUTCHER` | $s + 1$; $s + 2$ for a DIRK, $2s + 2$ for an IMEX pair | every Runge–Kutta scheme, the IMEX pairs included |
| `FORM_SHU_OSHER_2R` | 2 (3) | `euler`, `ssp-22`, `ssp-33`; `ssp-43` with its error accumulator |
| `FORM_WILLIAMSON_2N` | 2 | `lsrk-33` to `lsrk-144` |
| `FORM_KETCHESON_2R` | 2 | `ssp-104` |
| `FORM_SPLITTING` | 1 | every splitting |
| `FORM_LEAPFROG` | 2 | `leapfrog`, `leapfrog-raw` |
| `FORM_LINEAR_SSP_2R` | 2 | `lssp-<s>`, `lssp-<s>-1` |
| `FORM_RKC` | 5 for every $s$ | `rkc1-<s>`, `rkc2-<s>`, $2 \le s \le 16$ ([Schemes: RKC](./schemes#rkc)); $s$ changes between steps (`rkc_set_stages`) |
| `FORM_MULTISTEP` | $m_r + 1 + m_s$ (+ the stages, the start-up's or the scheme's; + 3 for the implicit ones) | `ab-<k>`, `lmm-ssp-*`, `lmm-ssp-vss-*`, `msrk-ssp-*`, `am-<k>`, `abm-<k>`, `bdf-<k>` |
| `FORM_FULLY_IMPLICIT` | $3s$ | the fully implicit schemes, `FIRK_SCHEMES` ([fully implicit stages](#fully-implicit-stages)) |
| `FORM_IMEX_LOW_STORAGE` | $2r$: 4 or 6 | the IMEX pairs of depth $r = 2, 3$ (`imex_low_storage_depth`), 19 of the 27: the `cb-*` pairs, `cn-rkw3` and the shorter `ars-*` and `pr-*` pairs ([C2](/verification/contracts/forms#the-low-storage-imex-form-13)) |

What each register holds, and where each form does its work: [Concepts](/guide/concepts#storage-forms).

The Nordsieck form, variable-step Adams and BDF, is an object of its own, `nordsieck_stepper`, with the same stage
contract and $q_{max} + 4$ registers ([Schemes: the Nordsieck form](./schemes#the-nordsieck-form)). The Nyström form,
Runge–Kutta–Nyström schemes for $y'' = f(t, y)$, is another: `nystrom_stepper`, $s + 1$ registers, the position and
the velocity advanced together ([Second-order systems](/cookbook/second-order)).

## Exponential stages: the Magnus form

A linear non-autonomous system $y' = A(t)\,y$ (a rotation at a varying rate, a driven quantum system in real form, a
linear wave operator with time-dependent coefficients) is advanced by a commutator-free Magnus scheme, a product of
exponentials (#6):

$$y^{n+1} = e^{B_J} \cdots e^{B_1}\, y^n,\qquad B_j = h \sum_{k=1}^{K} a_{jk}\, A(t^n + c_k h),$$

with the $c_k$ the Gauss nodes of the step and $B_1$ applied first ([Schemes](./schemes#commutator-free-magnus-schemes)).
A stage of this kind is an evaluation of the operator, not of a residual, and its update is the action of an
exponential, not a linear combination: it is an object of its own, `magnus_stepper` (`selah_magnus`), driven by its
caller through requests, as `newton_krylov` is ([Stiff terms](/cookbook/stiff)). The library never sums over boxes or
ranks: what needs a global sum is asked of the caller.

| Procedure | What it does |
|---|---|
| `initialize(scheme, lb, ub, action [, ncomp] [, m] [, tol] [, skew])` | the scheme (`MAGNUS_SCHEMES`), the field's bounds (rank 5), the action of the exponentials: `MAGNUS_DENSE`, `MAGNUS_KRYLOV` or `MAGNUS_CALLER`; `ncomp`, the block size of the dense action ($\le$ `MAGNUS_MAX_BLOCK` = 16); `m`, the largest Krylov space ($\le$ `MAGNUS_MAX_KRYLOV` = 16, default 16); `tol`, the Krylov action's error per unit step, relative to $\lVert y\rVert$ (default 1000 ε); `skew`, the operator is skew-symmetric (the Lanczos structure imposed) |
| `nodes()`, `exponentials()`, `node_time(k)`, `weight(j, k)` | $K$, $J$, $c_k$, $a_{jk}$ |
| `begin_step(bx, h, q)` | a step of `h` on the caller's state `q` (a pointer with the field's bounds, updated in place); the first request |
| `request()` | the pending request (below), `MAGNUS_DONE` when `q` is $y^{n+1}$ |
| `advance(bx)` | the request answered: on to the next |
| `node()`, `block_register()` | `MAGNUS_NODE`: the node $k$; the dense action's register, `blk(cell, v, w)` = $A_{vw}(t^n + c_k h)$, the components $v$, $w$ of the box (the component dimension first or last, as `newton_solver`'s blocks) |
| `exponential()`, `apply_in()`, `apply_out()` | `MAGNUS_APPLY`: `apply_out()` $= \sum_k a_{jk} A(t^n + c_k h)$ `apply_in()`, $j$ = `exponential()`; `MAGNUS_ACTION`: `q` $\leftarrow e^{h \sum_k a_{jk} A_k}$ `q` by the caller |
| `sums(1:nsums)` | `MAGNUS_REDUCE`: the partial sums to add over the boxes and ranks |
| `krylov`, `reductions`, `reorthogonalisations`, `applications`, `substeps` | the Krylov action's counts in the step: iterations, `MAGNUS_REDUCE` requests (iterations + reorthogonalisations + 1), second Gram–Schmidt passes, `MAGNUS_APPLY` requests, sub-steps ($J$ at least) |
| `destroy()` | frees the registers |

**The requests.**

- `MAGNUS_NODE`, $K$ times at the step's start, $k$ = `node()`: whatever $A(t^n + c_k h)$ needs (the dense action:
  the blocks into `block_register()`; the other actions: the caller's own data at that time, or nothing).
- `MAGNUS_APPLY` (Krylov): the operator of exponential $j$ applied to a vector. One per Krylov iteration.
- `MAGNUS_REDUCE` (Krylov): a sum over the boxes and ranks. One per Krylov iteration (the inner products with the
  basis and the new vector's own, fused), one more when the new vector is reorthogonalised, one per step for
  $\lVert y^n\rVert$.
- `MAGNUS_ACTION` (the caller's action): exponential $j$ = `exponential()` applied to `q` in place, $J$ times in order.

**The registers.** Dense: `ncomp` $\times K$ of the field's size (the blocks at the nodes); every exponential of a cell is
made and applied in one kernel (the diagonal Padé approximant of degree 3, 5, 7 or 9 from the block's 1-norm, by
Higham's backward-error thresholds for the working precision, then degree 9 with scaling and squaring; every degree
orthogonal for a skew-symmetric block, so the norm is kept to rounding; #12, `notes/magnus-expm.md`). With OpenACC on
the device, blocks of 2 to 5 components take a kernel compiled for their exact size, the cell's matrices in registers
(#12 2.4: 6.7 times faster than the generic kernel on 5 × 5 blocks); the other sizes, the host and the OpenMP offload
build take the generic one, sized to 4, 8 or 16. Krylov: $m + 1$ (the basis). The caller's action: none.

**The Krylov action.** Exponential $j$'s operator $M_j = \sum_k a_{jk} A(t^n + c_k h)$ builds the Arnoldi basis
$V_i$ and $H_i$ from $v_1 = q/\lVert q\rVert$, one `MAGNUS_APPLY` and one `MAGNUS_REDUCE` per iteration (classical
Gram–Schmidt: the $i + 1$ inner products fused; a second pass, one more reduction, when the new vector keeps less than a
tenth of its norm). After each iteration Saad's estimate $h\,h_{i+1,i}\,\lvert[e^{\tau h H_i}]_{i,1}\rvert$ (relative to
$\lVert q\rVert$) is compared with `tol` $\tau$, $\tau$ the part of the exponential still to do: below it, $q \leftarrow
\lVert q\rVert V_i e^{\tau h H_i} e_1$ and the exponential is done; at $i = m$ the same space serves a shorter sub-step
($\tau$ halved until the estimate passes), and the next sub-step restarts from the new $q$. The small exponential is
the dense action's Padé approximant, its degree from the norm too, on the host. With `skew=.true.` the skew-tridiagonal (Lanczos) structure is
imposed on $H_i$, so $e^{\tau h H_i}$ is orthogonal and $\lVert q\rVert$ is carried exactly, to the orthogonality of the
basis. `selah_test_magnus`: a 1-D advection of 64 cells, `cf4-2`, 100 steps, within $4.8\cdot 10^{-13}$ of the dense
64 × 64 exponentials (`notes/magnus-reference.py`, 30 digits), the norm within $1.9\cdot 10^{-15}$, 8.8 iterations per
exponential, no reorthogonalisation.

### The three loops this contract serves

A rotation at a varying rate, per cell (`MAGNUS_DENSE`, `ncomp = 2`, the components first):

```fortran
call mg%initialize('cf4-2', lb, ub, MAGNUS_DENSE, ncomp=2)
call mg%begin_step(bx, h, q)
do while (mg%request() /= MAGNUS_DONE)
   select case (mg%request())
   case (MAGNUS_NODE)                     ! A = omega(t) [[0, -1], [1, 0]] in every cell
      blk => mg%block_register() ; t = time + mg%node_time(mg%node()) * h
      blk(1,:,:,:,:,1) = 0._R_P ; blk(1,:,:,:,:,2) = -omega(t)
      blk(2,:,:,:,:,1) = omega(t) ; blk(2,:,:,:,:,2) = 0._R_P
   endselect
   call mg%advance(bx)
enddo
```

A driven two-level system in real form, per cell (`MAGNUS_DENSE`, `ncomp = 4`): the same loop, the block
$\begin{pmatrix} 0 & H \\ -H & 0 \end{pmatrix}$, $H = \tfrac{\omega_0}{2}\sigma_z + f(t)\,\sigma_x$, written at each node.

A coupled operator by Krylov (`MAGNUS_KRYLOV`, `skew=.true.`): a 1-D advection $u_t = -c(t)\,u_x$ by a centred
derivative, the boxes and ranks the caller's:

```fortran
call mg%initialize('cf4-2', lb, ub, MAGNUS_KRYLOV, skew=.true.)
call mg%begin_step(bx, h, q)
do while (mg%request() /= MAGNUS_DONE)
   select case (mg%request())
   case (MAGNUS_APPLY)                    ! out = sum_k a_jk A(t_k) in = -(sum_k a_jk c(t_k)) D in
      w = 0._R_P
      do k=1, mg%nodes()
         w = w + mg%weight(mg%exponential(), k) * speed(time + mg%node_time(k) * h)
      enddo
      x => mg%apply_in() ; y => mg%apply_out()
      call exchange_ghosts(x)              ! the caller's halo exchange
      call centred_derivative(bx, -w, x, y)
   case (MAGNUS_REDUCE)
      call mpi_allreduce(MPI_IN_PLACE, mg%sums, mg%nsums, MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
   endselect                              ! MAGNUS_NODE: nothing to prepare
   call mg%advance(bx)
enddo
```

Each loop uses only the procedures above; the global sum is the caller's `mpi_allreduce` (nothing to do with one box
on one rank), and `scripts/check_separation.py` keeps MPI out of the library.

## Verification

| What | Case |
|---|---|
| every explicit scheme reaches its order in every form, through the stepper | [A3](/verification/accuracy/stepper-orders) |
| the DIRK stages: each scheme's order, its embedded estimate, your solver and the fixed-point stages; the order a stiff problem leaves | [A11](/verification/accuracy/dirk), [P7](/verification/properties/order-reduction), `selah_test_dirk` |
| the IMEX stages: each pair's order on split problems and PDEs, its stiff limit, the low-storage form against the Butcher form | [A12](/verification/accuracy/imex), [C2](/verification/contracts/forms#the-low-storage-imex-form-13), `selah_test_imex` |
| the stage contract, stages on q, masks, caller registers, the error stops | [C3](/verification/contracts/stage-contract) |
| the forms agree with the Butcher form to round-off | [C2](/verification/contracts/forms) |
| `stage_weight` telescopes the stage fluxes to the mass change | [P4](/verification/properties/conservation) |
| `stage_euler_fraction` and `ssp_coefficient` against the literature; a limiter with them keeps positivity | [P2](/verification/properties/ssp-coefficients) |
| a companion stepped with the field is the coupled Runge–Kutta step, bitwise, in every form | [C8](/verification/contracts/companion) |
| `decay=`: exact for a frozen source and for static equilibria, stable at any $\lambda\Delta t$, second order | [P5](/verification/properties/decay) |
| `lookahead` and `stage_current`: Gauss's law at every stage and step | [C9](/verification/contracts/stage-currents) |
| `FORM_LEAPFROG` with its start-up, every filter: orders and stability bounds; the filter's damping and the data it leaves alone | [A9](/verification/accuracy/leapfrog), [P6](/verification/properties/leapfrog) |
| `FORM_MULTISTEP`: checkpoint and restart bitwise for `ab-1` to `ab-6`, a regrid by injection, the ghost cells; the built-in start-up (its table of orders; within each scheme's own error of an exact history) | `selah_test_history` |
| the fixed-point stages: `am-1` converged to the closed-form trapezoid step (1e-14), the contraction $\lvert\gamma\lambda\rvert$ per stage (1e-12), a caller's Newton step, the bounds of 1, 2, 3 iterations; `bdf-1` to `bdf-6` at $\lambda\Delta t = -100$: a caller's Newton step = the closed form (1e-12), the fixed point diverging | `selah_test_fixed_point` |
| the stepper on an A30 | [C5](/verification/contracts/device) |
| the stepper's own cost: none (0.999 of the same kernels called directly) | [Performance](./performance) |
