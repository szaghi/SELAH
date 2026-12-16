!< SELAH, L2: the stepper, a time step the caller drives one stage at a time.

#include "fundal.H"
#include "selah_loop.H"

module selah_stepper
!< SELAH, L2: the stepper, a time step the caller drives one stage at a time.
!<
!< The stepper owns the registers and the coefficients; the caller owns the solution `q`, the time loop, the ghost
!< cells and the residual. One step of any scheme is the same sequence of calls:
!<
!<```fortran
!< call st%begin_step(bx, q)
!< do k=1, st%stages()
!<    call st%begin_stage(k, bx, dt, q)                  ! builds the state of stage k
!<    ! fill the ghost cells of the stage state (q itself when st%stage_state_is_q(k), else st%stage_state())
!<    ! write its residual into st%rhs_register() (the components of st%stage_partition(k) for a splitting)
!<    call st%end_stage(k, bx, dt, q)
!< enddo
!< call st%finish_step(bx, dt, q)
!<```
!<
!< **The stage contract.**
!<
!< 1. Between `begin_stage(k)` and `end_stage(k)` the stage state holds the state of stage k in the cells of the box:
!<    `q` itself when `stage_state_is_q(k)` (every stage of every form but the Butcher one, where `state_aliases_q()`
!<    is true; in the Butcher form the stages whose row of A is zero, when the stepper was initialised with
!<    `stages_on_q=.true.`), else `stage_state()`.
!< 2. The stepper never writes a ghost cell, of any register or of `q`.
!< 3. The caller may write the ghost cells of the stage state during that window (ghost exchange, seam fill, physical
!<    boundaries).
!< 4. `rhs_register()` is written by the caller only, in the cells of the box, and is distinct from the stage state.
!<    Both `rhs_register()` and `stage_state()` are null outside that window (before `begin_stage(k)`, after
!<    `end_stage(k)`): a caller that keeps them across stages fails at once instead of writing a register that is no
!<    longer the one of the active stage.
!< 5. After `finish_step` the registers are scratch, except the leapfrog form's history (below).
!<
!< `stage_weight(k)` is the effective Butcher weight b_k of stage k in every Runge–Kutta form (the weight a flux
!< register needs to accumulate the step's boundary fluxes); for a splitting it is the fraction of the step of flow k.
!<
!< **Stage time.** `stage_time(k)` is the fraction of the step at which the residual of stage k is evaluated: the
!< abscissa c_k in every Runge–Kutta form. For a splitting, time is a variable with t' = 1, and a sub-flow is exact only
!< when its partition's residual does not depend on its own variables; so time advances with the flows of the partition
!< whose residual does not depend on t, and stays frozen through the other's. `stage_time(k)` is then the sum of the
!< fractions of the flows of the other partition before flow k: the time flow k needs when its own residual is the one
!< that depends on t, whichever partition that is (the composition keeps its order). When both residuals depend on t no
!< sub-flow is exact, and the composition gives no order guarantee for the time dependence.
!<
!< **Forward-Euler steps.** `ssp_coefficient()` is the SSP coefficient C of the scheme, from its Shu–Osher form (0 for a
!< scheme that is not SSP, and for a splitting); for a downwind scheme (`requires_downwind()`, "Downwind stages" below)
!< the one with F~ on its stages of negative weight, computed from its tableau (selah_tableaux
!< `downwind_ssp_coefficient`), its fractions 1/C (below). `stage_euler_fraction(k)` is the largest forward-Euler step, as a
!< fraction of dt, that the residual of stage k enters in the Shu–Osher form: f_k = max_i beta_ik / alpha_ik
!< (selah_tableaux `euler_step_fractions`; max_k f_k = 1/C). A limiter that makes the state of stage k plus
!< f_k dt times its residual admissible (positive, bounded) keeps every later stage and the step admissible. A downwind
!< scheme has no stored Shu-Osher form: its fractions are those of the canonical form at r = C (beta = |K| (I + C|K|)^-1,
!< alpha = C beta, nonnegative there by the definition of C), every ratio beta/alpha = 1/C, so f_k = 1/C on every stage
!< whose residual enters the step, the step on a stage of F~ being u - f_k dt F~(u) (#16 follow-up). For a
!< splitting, flow k is a forward-Euler step of fraction c_k on its partition (0 for a backward flow).
!<
!< **Mask policy.** With `mask` present, the kernels update the active cells only. With `masked_q=.true.` at
!< initialisation, the masked cells of every stage state hold q^n: the Butcher form writes q^n into them as it builds
!< the stage state (in the same pass); the RKC form always writes u^n into the masked cells of its stage states (they
!< are registers); the other forms keep the stage state in q, whose masked cells no update touches.
!< A caller whose residual reads masked cells (an immersed boundary extrapolating from the solid side) then sees q^n
!< there at every stage. Default `.false.`: the Butcher register's masked cells are left untouched (v0.1.0 behaviour).
!<
!< **Companion states.** A state that advances with the field in the same step, its residual built inside the field's
!< (particles pushed by the fields of each stage, a perfectly matched layer's auxiliary fields), is the same scheme
!< applied to another state: a companion is a second stepper, `initialize_companion(field, lb, ub, ...)`, with the
!< field stepper's scheme, form and stages on q, driven through the same calls in the same stage window (begin_stage
!< of both, the residuals of both, end_stage of both). Its bounds are a capacity: the box of each call is the active
!< part (particles 1..n of a pool, the components that evolve), and the kernels never touch the rest. Re-initialise it
!< when its shape changes (a regrid). Stepped together, field and companion are bitwise the two stepped as one state.
!<
!< **A decay integrated exactly.** For a state psi' = g - lambda psi (lambda >= 0 per element, constant in time: the
!< auxiliary fields of a perfectly matched layer), `decay=lambda` at every begin_stage and at finish_step makes the
!< caller's residual the source g alone and integrates the decay exactly (selah_kernels_exp: exponential Euler on the
!< Runge–Kutta-averaged source): exact for a frozen source and for static equilibria at any lambda dt, stable for any
!< lambda dt, second order with a varying source; bitwise the explicit step where lambda = 0. Butcher form, no mask,
!< no dq. The stiff source coupling still lowers the stable step inside a stiff layer (notes/companions-pushers-pml.md
!< §5): the caller's step limit is the coupled one.
!<
!< **Charge-conserving stage currents.** A field whose divergence must track a charge (Maxwell's Gauss law in a
!< particle-in-cell solver) stays consistent at every stage if the weighted sum of the stage currents,
!< sum_{r<=k} a_{k+1,r} J_r, is the current that moves the charge from q^n to the state of stage k+1. Within the window
!< of stage k, after the particles' residual, `lookahead(k, bx, dt, q, u)` (a companion's) gives that state, u = q^n +
!< dt sum_{r<=k} a_{k+1,r} R_r (b at the last stage: the step's result); the caller deposits the charge-conserving
!< current H of the displacement q^n -> u; `stage_current(k, bx, h, jr, jk)` (the field's) gives J_k = (H - sum_{r<k}
!< a_{k+1,r} J_r) / a_{k+1,k}, the current of the field's residual at stage k. Then sum_{r<=k} a_{k+1,r} J_r = H at every
!< stage and sum_k b_k J_k = H(q^n -> q^{n+1}) at the step. It needs a_{k+1,k} /= 0 and b_s /= 0
!< (`stage_current_admissible()`); the individual J_k are amplified (up to 25 times for ssp-104), only their weighted
!< sums are physical. Butcher form.
!<
!< **The leapfrog.** `FORM_LEAPFROG` (schemes `leapfrog`, `leapfrog-raw`: selah_leapfrog) is a two-step method:
!< U^{n+1} = U^{n-1} + 2 dt R(t^n, U^n), one stage at t^n, then the Robert–Asselin–Williams filter (`nu`, `alpha` of
!< `initialize`, defaults from the scheme). Its two registers are the history (the filtered U^{n-1}), which survives
!< `finish_step` and is part of the solution's state, and the residual. The first step after `initialize` or
!< `restart_history()` has no U^{n-1}: it is one `ssp-22` step in the two-register form (`stages()` = 2 for that step,
!< 1 afterwards; the caller asks `stages()` at every step), after which the history holds U^0. The step must stay the
!< same: a leapfrog step with a dt other than the start-up's stops; call `restart_history()` when dt changes. A
!< checkpoint saves q and `history()` (or `history_view(h)`); a restart writes both back and calls `resume_history(dt)`.
!< With a filter, q after `finish_step` is the singly filtered U^{n+1}, offset from the solution by O(nu (1-alpha) dt^2)
!< (selah_leapfrog).
!< A regrid prolongs the history with q, then `resume_history(dt)`, or calls `restart_history()`. `stage_weight` is 0
!< (the filtered step is not a weighted sum of residuals: no flux telescoping), the stage's Euler fraction 0 (1 for the
!< `ssp-22` start-up stages), the SSP coefficient 0; the axis bounds are those of the filter (selah_leapfrog: 1 and 0
!< unfiltered, 0.4371 and 0.1988 for `leapfrog-raw`). `decay=`, `dq`, `stage_current` and `lookahead` are the Butcher
!< form's; a mask works as in the other forms (the history of a masked cell is left untouched).
!<
!< **The history.** `FORM_MULTISTEP` (schemes `ab-<k>`, `lmm-ssp-*`, `msrk-ssp-*`: selah_lmm) keeps the levels a step
!< reads besides U^n and R^n, ms solution levels U^{n-1} .. U^{n-ms} and mr residual levels R^{n-1} .. R^{n-mr}
!< (`lmm_history`), in two rings of registers that survive `finish_step`: the residual ring (mr + 1 slots, its head
!< R^n, the `rhs_register()` of stage 1, evaluated on q at `stage_time` 0) and the solution ring (ms slots).
!< `finish_step` forms U^{n+1} = sum_j a_j U^{n+1-j} + dt sum_j b_j R^{n+1-j} in one pass (selah_history), storing U^n
!< into the solution ring's oldest slot as it goes, and the rings turn by one index: no copy, no residual evaluated
!< twice. The sums run in the order of the levels, newest first; the slots of every phase of the rings are tabulated
!< at `initialize` (device resident), so a run restarted at another phase is bitwise the uninterrupted one.
!< `history_levels()` = ms + mr; level j <= ms is U^{n-j}, level ms + j is R^{n-j} (`history(level)`, `history_view(h,
!< level)`), U^n being the state q holds. The first step after `initialize` or `restart_history()` needs the history
!< written by the caller, then `resume_history(dt)`; a step of another dt stops (the coefficients are those of a
!< constant step). Checkpoints and regrids save, prolong and write back every level with q. `stage_weight` 0,
!< `stage_euler_fraction` and `ssp_coefficient` 0 (the SSP schemes: b_1/a_1 and C), the axis bounds from the root
!< condition (selah_lmm). The variable-step SSP schemes (lmm-ssp-vss-*) take a dt that changes: they keep the steps
!< that made their levels (`history_step(j)`), recompute their coefficients from the step ratios at every step
!< (selah_lmm lmm_ssp_vss; the device copy refreshed only when they change) and resume from a checkpoint with
!< `resume_history(dts)`. The multistep-multistage SSP schemes (msrk-ssp-*: selah_lmm msrk) have stages: stage 1 on q,
!< stages 2..s in the stage-state register, each a sum over the levels and this step's earlier stage residuals
!< (selah_history_stage); each residual is evaluated once, the past ones kept in the ring. The leapfrog form keeps its
!< history with the same bookkeeping (one solution level, rings of length 1) and its own filtered step.
!<
!< **Fixed-point stages.** The implicit multistep schemes (`am-<k>`, `abm-<k>`, `bdf-<k>`: selah_lmm) advance U^{n+1} = E + gamma R(U^{n+1}),
!< gamma = dt b_0, E = sum_j a_j U^{n+1-j} + dt sum_{j>=1} b_j R^{n+1-j} the explicit part, by m fixed-point
!< iterations U <- E + gamma R(U) (`iterations=` at `initialize`, default the fewest that keep the order:
!< selah_lmm multistep_iterations), each one a stage with the caller's residual: no callback. Stage 1 is on q = U^n,
!< its residual R^n the ring's head and the first iteration's residual (the iterations start from U^n); then
!< `begin_stage(2)` makes E once (one pass over the levels, into its register) and the first iterate E + gamma R^n;
!< each later stage's state is E + gamma R(the previous state), made in place over that residual (selah_lincomb: two
!< registers, by turns state and residual); `finish_step` writes q = E + gamma R(the last state), U^n into the
!< solution ring. So `stages()` = m and m residuals per step, none of the history evaluated twice (FOODIE's defect
!< F4). Every iterate is at t^{n+1} (`stage_time` 1, stage 1 at 0). `stage_gamma(k)` is b_0 for the fixed-point
!< stages (0 for stage 1 and for every explicit stage), `explicit_part()` (`explicit_part_view(e)`) is E, from
!< `begin_stage(2)` to `finish_step`: a caller that solves U = E + gamma R(U) by its own Newton iteration writes its
!< solution into `stage_state()` of a fixed-point stage before evaluating the residual there (P2: the solver is the
!< caller's), and with that stage the last one (iterations=2) the update returns it, to the rounding of E + gamma R.
!< The iterations contract only where |gamma lambda| < 1 for the eigenvalues lambda of the residual's Jacobian: a
!< stiff problem diverges, as FOODIE's does; the stepper's axis bounds are those of the step the m iterations make
!< (selah_lmm fixed_point_*_axis_bound), the scheme's own (`lmm_*_axis_bound(lmm(name))`) those of a converged
!< solve. Start-up, history, checkpoints and the change of dt are the explicit multistep schemes'.
!<
!< **Implicit Runge–Kutta stages** (#13). A diagonally implicit tableau (DIRK_SCHEMES, `is_explicit` false) runs in the
!< Butcher form with s + 2 registers: stage i solves Y_i = E_i + dt a_ii R(Y_i), E_i = q + dt sum_{j<i} a_ij K_j, a
!< fixed-point stage per row. With `iterations=0` the caller solves it in the stage state (E_i its first guess,
!< `explicit_part()` E_i, `stage_gamma(k)` a_ii) and writes no residual (`stage_needs_residual` false): end_stage
!< recovers K_i = (Y_i - E_i)/(dt a_ii), which does not multiply the solve's error by the stiffness. With
!< `iterations=m` (default the order) a row is m fixed-point stages U_l = E_i + dt a_ii R(U_{l-1}), U_0 = E_i, the
!< last one's residual being K_i: a non-stiff default. A row with a_ii = 0 is an explicit stage. Not with decay=,
!< companions, lookahead, stage currents or the starting-step calls.
!<
!< **IMEX stages** (#13). An additive pair (IMEX_SCHEMES, `is_additive`) integrates y' = R^E + R^I, its explicit
!< tableau on R^E and its implicit one (a DIRK, a_im) on R^I, on the same stages, in the Butcher form with 2s + 2
!< registers: K^E_j in slot 2j, K^I_j in slot 2j + 1 (E_i one pass over 2(i - 1) of them), E_i in the last. The implicit
!< part is a DIRK's (the caller's solve, K^I_i recovered, or fixed-point stages); the caller writes R^E into
!< rhs_register() (`stage_needs_explicit_residual(k)`: at the solved stage, at an explicit row, on a row's last
!< iteration) and R^I into rhs_implicit_register() (`stage_needs_residual(k)`), each at its own time (`stage_time(k)`
!< c^E, `stage_time_implicit(k)` c^I); `stage_weight` and `stage_weight_implicit` give b^E and b^I (D7). The axis
!< bounds are the explicit tableau's. Not with hermite_output either.
!<
!< **Fully implicit stages** (#17). A fully implicit tableau (FIRK_SCHEMES, `is_fully_implicit`: Gauss, Radau IIA,
!< Lobatto IIIC) couples its s stages, Y_i = u^n + Z_i, Z_i = dt sum_j a_ij R(t^n + c_j dt, Y_j) for every i at once,
!< so no stage follows from the ones before it: it runs in FORM_FULLY_IMPLICIT, with 3s registers (the increments Z_i,
!< the residuals R_i, the stage states Y_i), not in the Butcher form, and with no begin_stage or end_stage. Between
!< begin_step (Z = 0: the first guess, which the caller may overwrite through `stage_increment(i)`) and finish_step,
!< the caller iterates the coupled system in windows: `begin_iteration(it, bx, q)` builds every Y_i = q + Z_i;
!< inside the window `stage_state(i)` is Y_i (the caller fills its ghost cells), `rhs_register(i)` where R(t^n + c_i dt,
!< Y_i) goes, `stage_increment(i)` Z_i, which the caller updates (its own solver: a Newton iteration on
!< Z - dt (A x I) R(Y) = 0, per cell or across cells, D3 of #17 its Jacobian); `end_iteration(it)` closes the window.
!< With `iterations=0` the number of windows and the convergence test are the caller's. With `iterations=m >= 1`
!< (#17, 2.2) SELAH solves: inside each window, after every R(Y_i), `solve_iteration(bx, dt, jac, dmax)` makes one
!< simplified Newton step with the caller's frozen block Jacobian (jac(cell, v, w) = dR_v/dy_w, written once per step,
!< D3), per cell one real and one complex m x m solve through the scheme's typed T^-1 A^-1 T = Lambda (Butcher 1976;
!< firk_transformation, newton_firk_update), and returns the box's largest scaled correction for the caller to reduce:
!< converged, it closes the window and calls finish_step; otherwise it opens the next, at most m per step (an error
!< stop past m). finish_step adds sum_i d_i Z_i to q, d = A^-T b: the stiff-safe update (no residual multiplied by dt,
!< #13's D2), exactly Z_s for the stiffly accurate schemes (Radau IIA, Lobatto IIIC: d = e_s). stages() is s,
!< stage_time(i) c_i and stage_weight(i) b_i (the weight of R(Y_i) in the converged step). Not with dq=, decay=,
!< companions, lookahead, stage currents, step_error, dense output or the starting-step calls.
!<
!< **The low-storage IMEX form** (#13, 4.1). A pair of depth r = 2 or 3 (imex_low_storage_depth: a_ij = b_j for
!< j < i - r + 1 in both tableaux, Cavaglieri & Bewley's [rR]) runs in FORM_IMEX_LOW_STORAGE with 2r registers: the
!< stage state, E_i, and a ring of r - 1 pairs K^E, K^I; q holds q^n + dt sum_{j<i} (b^E_j K^E_j + b^I_j K^I_j) and
!< advances at the end of each row, E_i = q + dt sum over the ring of (a_ij - b_j) K_j. The stage queries are the
!< Butcher form's; no step_error, reject_step or dense output.
!<
!< **Stages on q.** The state of a stage whose row of A is zero (the first stage of every explicit scheme) is q itself.
!< With `stages_on_q=.true.` the Butcher form does not copy q into its stage-state register for such a stage: the
!< caller evaluates the residual on q, and `stage_state()` is null during that stage, so that a caller that does not
!< ask `stage_state_is_q(k)` fails at once instead of reading a stale register. Default `.false.`: every stage of the
!< Butcher form has its register (v0.1.0 behaviour).
!<
!< **Downwind stages** (#16). In a downwind-biased SSP scheme (`ssp-downwind-75`, `-85`, `-95`: Ruuth & Spiteri 2004)
!< each stage evaluates either the residual F or its downwind counterpart F~, the same derivative with the upwinding
!< reversed (for which u - dt F~(u) is contractive up to the forward-Euler step), never both. On the stages where
!< `stage_residual_is_downwind(k)` is true, those whose weight b_k is negative (their whole column of A is <= 0), the
!< caller writes F~ instead of F into the same rhs_register(); nothing else changes (registers, kernels, the Butcher
!< form's s + 1 registers). The query is false on every stage of every other scheme. Such a scheme runs in the Butcher
!< form only, and initialize stops on one whose tableau has a column of both signs (one_sign_columns).
!< A caller that writes F where F~ is asked keeps the order but loses the strong stability.
!<
!< **Residuals already in their register.** `stage_needs_residual(k)` is false when the residual of stage k is in its
!< register before the stage: the caller skips its evaluation (writing it anyway gives the same result). Two cases, both
!< stage 1 of the Butcher form: a step begun again without finish_step (a rejected step: q is still q^n, and stage 1,
!< whose row of A is zero, has the same state and time whatever dt), and, with `fsal=.true.` at initialize, a step that
!< follows an accepted one of a first-same-as-last scheme (a(s,:) = b, c_s = 1: the last stage's state is q^{n+1}, its
!< residual is the next step's first, copied into stage 1's register by begin_step). A caller that changes q between
!< steps (a limiter, a regrid, another flow of a splitting) calls `invalidate_residuals()` first. Not with `decay=`.
!<
!< **The starting step.** The Butcher form, two stages or more, measures what the starting-step rule needs
!< (selah_step_control): after stage 1 of the first step (its residual F^0 = F(t^0, q^0) written), `initial_step_norms`
!< gives the parts of ||q^0|| and ||F^0||; `initial_step_probe(bx, h0, q)` builds the probe q^0 + h0 F^0 as the stage
!< state, the caller writing its residual F^1 into rhs_register() (stage 2's register); `initial_step_difference` gives
!< the parts of ||F^1 - F^0|| / h0. Every norm is scaled by atol + rtol |q^0| and reduced by the caller (max, sums, as
!< step_error's). The step is then begun again with the step chosen: F^0 is still stage 1's (stage_needs_residual).
!<
!< **An error estimate in low storage.** A pair with a two-register form (`ssp-43`) runs in it with a third register,
!< which accumulates dt sum_k (b_k - b_hat_k) R_k stage by stage (the stage and the accumulation fused, the residual
!< read once); `step_error` reduces it, scaled by q^n (register 1) and q^{n+1} (q: this form advances q in place).
!< A rejected step calls `reject_step(bx, q)`, which puts q^n back; in the Butcher form, which never writes q before
!< finish_step, reject_step does nothing.
!<
!< **Storage.** `registers_needed(scheme, form)` field-sized buffers, allocated through FUNDAL (device memory in a
!< device build) or passed by the caller (`registers`, a contiguous rank-6 array with the field's bounds and enough
!< slots; rank-5 fields only).
!<
!< **Fields of rank 1 to 4.** `initialize` takes the bounds of a field of rank k = size(lb) and, below rank 5, the
!< `components` flag (selah_box: the field viewed as rank 5 with singleton dimensions). `begin_step`, `begin_stage`,
!< `end_stage` and `finish_step` are generic over the rank of q (dq and mask have q's rank); the box must have the
!< field's rank (`box_interior(lb, ub, ngc, components)`). The field reaches the one rank-5 implementation through an
!< explicit-shape dummy, with no copy when it is contiguous; it must be contiguous in a device build. The stage state
!< and the residual register of a rank-k field are `stage_state_view(u)` and `rhs_register_view(r)`: rank-k pointers
!< with the field's bounds, null when `stage_state()` and `rhs_register()` are (the functions keep their rank-5
!< result).
use selah_mem, only : mem_alloc, mem_free, mem_assign, mem_copy
use penf, only : I4P, I8P, R8P
use selah_kind_parameters, only : R_P
use selah_tableaux
use selah_schemes
use selah_splittings
use selah_leapfrog
use selah_lmm
use selah_storage
use selah_box
use selah_kernels
use selah_kernels_exp, only : stage_state_exp_box, step_update_exp_box
use selah_schemes_firk_transform, only : FIRK_MAX_STAGES, firk_transformation
use selah_newton, only : newton_firk_update
use selah_kernels_constraint, only : step_constraint_box
use selah_kernels_box, only : axpy_chain_box, shu_osher_2r_start_box, shu_osher_2r_start_err_box, &
                              stage_current_inplace_box
implicit none
private
public :: stepper

integer(I4P), parameter :: REF_STAGE = 1_I4P    !< A term reads R(Y_l) of this step (l = 1: the residual ring's head).
integer(I4P), parameter :: REF_RESIDUAL = 2_I4P !< A term reads the residual level R^{n-j}, j >= 1.
integer(I4P), parameter :: REF_SOLUTION = 3_I4P !< A term reads the solution level U^{n-j}, j >= 1.
integer(I4P), parameter :: REF_FIXED = 4_I4P     !< A term reads a fixed register slot (the fixed-point stages').
integer(I4P), parameter :: REF_IMPLICIT = 5_I4P  !< A term reads R^I_{n-j}, j >= 0, in the implicit ring (#14 2.6).
integer(I4P), parameter :: REF_BASE = 1000_I4P  !< A reference is kind * REF_BASE + index.
integer,      parameter :: RB = R8P             !< A DIRK's axis bounds' kind (as selah_tableaux's): R8P in every build.
real(R_P),    parameter :: THETA_SLACK = 64._R_P * epsilon(1._R_P) !< dense_output's theta past [0, 1] taken as the end.

type :: stepper
   !< A time step driven stage by stage.
   character(:), allocatable   :: scheme                  !< Scheme name.
   character(:), allocatable   :: form                    !< Storage form.
   integer(I4P)                :: nstages = 0_I4P         !< Stages (flows for a splitting).
   integer(I4P)                :: k_active = 0_I4P        !< Stage between begin_stage and end_stage, else 0.
   integer(I4P)                :: lb(5) = 1_I4P           !< Lower bounds of the field, as rank 5.
   integer(I4P)                :: ub(5) = 1_I4P           !< Upper bounds of the field, as rank 5.
   integer(I4P)                :: rank = 5_I4P            !< Rank of the field.
   logical                     :: components = .true.     !< The field's first dimension holds its components.
   integer(I4P)                :: lbk(5) = 1_I4P          !< Lower bounds of the field, rank k (the first rank values).
   integer(I4P)                :: ubk(5) = 1_I4P          !< Upper bounds of the field, rank k (the first rank values).
   integer(I4P)                :: part(2,2) = 0_I4P       !< Component ranges of the two partitions (splitting).
   type(butcher_tableau)       :: bt                      !< Butcher tableau (every RK form).
   type(shu_osher_2r_form)     :: r2                      !< Two-register form.
   type(williamson_2n_form)    :: w2n                     !< 2N form.
   integer(I4P)                :: k2_n = 0_I4P            !< Ketcheson 2R: n of SSPRK(n^2,3), 0 for ssp-104.
   integer(I4P)                :: k2_m = 0_I4P            !< Ketcheson 2R: the stage after which q2 = q.
   integer(I4P)                :: k2_kc = 0_I4P           !< Ketcheson 2R: the combining stage.
   real(R_P)                   :: k2_r = 0._R_P           !< Ketcheson 2R: the Euler steps' dt/r.
   integer(I4P)                :: kcl_d = 0_I4P           !< KCL forms (#14): 2 (2R) or 3 (3R), 0 for another form.
   real(R_P), allocatable      :: kcl_a(:)                !< KCL: a_{k+1,k} (0 at the last stage).
   real(R_P), allocatable      :: kcl_c(:)                !< KCL 3R: a_{k+2,k} - b_k (0 at the last two stages).
   type(ketcheson_3s_form)     :: k3s                     !< Ketcheson's 3S* form (#14).
   type(rkc_form)              :: rc                      !< Runge-Kutta-Chebyshev coefficients (#14, phase 3).
   integer(I4P)                :: rc_r0 = 3_I4P           !< RKC: the register of F(Y_0) (3 or 2; the other is the residual's).
   type(splitting_composition) :: sc                      !< Splitting.
   real(R_P), pointer, contiguous :: regs(:,:,:,:,:,:) => null() !< Registers (contiguous: the rank-k views remap them).
   integer(I4P)                :: queue = -1_I4P          !< The OpenACC queue of its kernels (#15 D7; -1: the box's).
   logical                     :: on_device = .true.      !< Registers, coefficients and kernels on the device (#15 D6).
   real(R_P), pointer          :: at_d(:,:) => null()     !< Transposed A (column k = row k), device resident.
   real(R_P), pointer          :: b_d(:) => null()        !< Weights b, device resident.
   real(R_P), pointer          :: be_d(:) => null()       !< Error weights b - b_hat of an embedded pair, device resident.
   real(R_P), pointer          :: be2_d(:) => null()      !< Second error weights b - b_hat2 (two estimates), device resident.
   real(R_P), pointer          :: dense_d(:) => null()    !< Output weights b(theta) - b of the last call, device resident.
   ! #15 2.2: the nonzero terms of an explicit Butcher tableau (one tableau), each list in the order of its row
   logical,      allocatable   :: ix_row(:)               !< Stage k's state through its list (row k of A has a zero).
   integer(I4P), allocatable   :: ix_n(:)                 !< Terms of row k.
   real(R_P),    pointer       :: ix_c_d(:,:) => null()   !< Their coefficients (column k), device resident.
   integer(I4P), pointer       :: ix_s_d(:,:) => null()   !< Their registers (column k), device resident.
   logical                     :: ix_b = .false.          !< The update through its list (b has a zero).
   integer(I4P)                :: ix_nb = 0_I4P           !< Terms of b.
   real(R_P),    pointer       :: ix_b_d(:) => null()     !< Their weights, device resident.
   integer(I4P), pointer       :: ix_bs_d(:) => null()    !< Their registers, device resident.
   logical                     :: ix_e(2) = .false.       !< Estimate e through its list (b_k = b_k - b_hat_k = 0 for some k).
   integer(I4P)                :: ix_ne(2) = 0_I4P        !< Terms of estimate e.
   real(R_P),    pointer       :: ix_eb_d(:,:) => null()  !< Their weights b (column e), device resident.
   real(R_P),    pointer       :: ix_ee_d(:,:) => null()  !< Their error weights (column e), device resident.
   integer(I4P), pointer       :: ix_es_d(:,:) => null()  !< Their registers (column e), device resident.
   integer(I4P), pointer       :: dense_s_d(:) => null()  !< The registers of the dense outputs' nonzero weights, device.
   ! #15 2.3: FSAL by re-indexing; with fs_odd, logical residual 1 is in register s+1 and logical s in register 2
   logical                     :: fs_odd = .false.        !< The parity of the accepted FSAL steps.
   logical                     :: so_fused = .false.      !< FORM_SHU_OSHER_2R: u^n copied by the first stage (#15 2.5).
   real(R_P),    pointer       :: is_w_d(:) => null()     !< initial_step's weights 0, 0, 1, resident (#15 3.4).
   real(R_P),    pointer       :: is_e_d(:) => null()     !< initial_step's (-1/h0, 1/h0), uploaded per call (#15 3.4).
   integer(I4P), pointer       :: ix_s2_d(:,:) => null()  !< ix_s_d with the odd parity's registers, device resident.
   integer(I4P), pointer       :: ix_bs2_d(:) => null()   !< ix_bs_d with the odd parity's registers, device resident.
   integer(I4P), pointer       :: ix_es2_d(:,:) => null() !< ix_es_d with the odd parity's registers, device resident.
   real(R_P),    pointer       :: ab_c_d(:) => null()     !< ab-k's dense output: dt w_j of the last call, device (#15 2.4).
   integer(I4P), pointer       :: ab_s_d(:) => null()     !< Their ring slots at each phase (k per phase), device.
   logical                     :: dense_ready = .false.   !< A Butcher step is finished: its residuals give output.
   real(R_P), pointer          :: atol_d(:) => null()     !< step_error's absolute tolerance per component, device resident.
   real(R_P), pointer          :: rtol_d(:) => null()     !< step_error's relative tolerance per component, device resident.
   real(R_P), allocatable      :: tol_h(:,:)              !< Host copies of atol_d and rtol_d (columns 1 and 2).
   integer(I4P), pointer       :: cons_d(:) => null()     !< step_constraint's constraint per component, device resident.
   integer(I4P), allocatable   :: cons_h(:)               !< Its host copy.
   real(R_P), allocatable      :: lssp_a(:)               !< The linear-SSP weights alpha of the chain's states.
   real(R_P), allocatable      :: be_lo(:)                !< Error weights b - b_hat of a pair in a low-storage form.
   real(R_P)                   :: lssp_theta = 1._R_P     !< The linear-SSP Euler step's fraction of dt.
   integer(I4P)                :: k_last = 0_I4P          !< The last stage closed in this step (0 after begin_step).
   logical                     :: step_open = .false.     !< A step is begun and not finished.
   logical                     :: fsal = .false.          !< First-same-as-last reuse asked (fsal=.true., Butcher form).
   logical                     :: fsal_ready = .false.    !< The last stage's residual is the next step's first.
   logical                     :: reuse1 = .false.        !< Stage 1's residual is in its register for this step.
   logical                     :: owned = .false.         !< The registers are the stepper's.
   logical, allocatable        :: on_q(:)                 !< Stage k's state is q itself.
   real(R_P), allocatable      :: ef(:)                   !< Forward-Euler fraction of each stage (Shu–Osher form).
   real(R_P)                   :: cssp = 0._R_P           !< SSP coefficient of the Shu–Osher form, 0 if none.
   logical                     :: masked_q = .false.      !< The masked cells of every stage state are q^n.
   type(leapfrog_filter)       :: lf                      !< Leapfrog filter.
   real(R_P)                   :: lf_imag = 0._R_P        !< Imaginary-axis bound of a history form (leapfrog, multistep).
   real(R_P)                   :: lf_real = 0._R_P        !< Real-axis bound of a history form (leapfrog, multistep).
   ! the history of FORM_LEAPFROG and FORM_MULTISTEP: two rings of registers, rotated by index (see "The history")
   integer(I4P)                :: hs_ms = 0_I4P           !< Solution levels kept: U^{n-1} .. U^{n-ms}.
   integer(I4P)                :: hs_mr = 0_I4P           !< Residual levels kept: R^{n-1} .. R^{n-mr}.
   integer(I4P)                :: hs_need = 0_I4P         !< Steps of history the scheme's own step needs.
   integer(I4P)                :: hs_filled = 0_I4P       !< Steps of history made since the last restart (<= hs_need).
   integer(I4P)                :: hs_phase = 0_I4P        !< Steps done, modulo the period of the rings.
   integer(I4P)                :: hs_period = 1_I4P       !< The period of the rings: lcm of their lengths.
   integer(I4P)                :: hs_base_r = 0_I4P       !< First slot of the residual ring (mr + 1 slots).
   integer(I4P)                :: hs_base_s = 0_I4P       !< First slot of the solution ring (ms slots).
   real(R_P)                   :: hs_dt = 0._R_P          !< The step the history was made with (the last one).
   real(R_P),    allocatable   :: hs_dts(:)               !< The steps that made the levels: dt_{n-1}, dt_{n-2}, ...
   logical                     :: ms_ssp = .false.        !< An SSP linear multistep scheme (coefficients per step).
   logical                     :: ms_vss = .false.        !< Its variable-step variant (dt may change).
   integer(I4P)                :: ms_k = 0_I4P            !< Its steps.
   integer(I4P)                :: ms_p = 0_I4P            !< Its order.
   ! the multistep form's operations (stage states k >= 2, then the update): lists of terms in the levels' order
   integer(I4P)                :: ms_ops = 0_I4P          !< Operations.
   integer(I4P), allocatable   :: ms_n(:)                 !< Terms of each operation.
   integer(I4P), allocatable   :: ms_na(:)                !< Terms of its first sum (solution levels, not times dt).
   real(R_P),    allocatable   :: ms_c0(:)                !< Weight of q in each operation.
   integer(I4P), allocatable   :: ms_ref(:,:)             !< What term m of operation o reads (REF_* codes).
   real(R_P),    allocatable   :: ms_coef(:,:)            !< Weight of term m of operation o.
   real(R_P),    pointer       :: ms_coef_d(:,:) => null() !< The weights, device resident.
   integer(I4P), pointer       :: ms_slot_d(:,:,:) => null() !< Slot of term m of operation o at each phase, device.
   real(R_P),    allocatable   :: ms_c(:)                 !< Stage abscissae.
   integer(I4P)                :: ms_main = 0_I4P         !< Operations of the scheme's own step (its stages).
   character(:), allocatable   :: st_scheme               !< The start-up scheme ('' if none: the caller's history).
   integer(I4P)                :: st_stages = 0_I4P       !< Its stages.
   real(R_P),    allocatable   :: st_c(:)                 !< Its abscissae.
   real(R_P),    allocatable   :: st_ef(:)                !< Its stages' forward-Euler fractions.
   ! the fixed-point stages of an implicit multistep scheme (see "Fixed-point stages" above)
   logical                     :: fp = .false.            !< An implicit scheme, run by fixed-point stages.
   integer(I4P)                :: fp_m = 0_I4P            !< Iterations: fixed-point applications per step.
   integer(I4P)                :: fp_np = 0_I4P           !< 1 with a predictor stage (`abm-<k>`), else 0.
   real(R_P)                   :: fp_b0 = 0._R_P          !< b_0: gamma = dt b_0.
   integer(I4P)                :: fp_e = 0_I4P            !< Slot of the explicit part E.
   integer(I4P)                :: fp_s(2) = 0_I4P         !< The two stage registers, by turns state and residual.
   logical                     :: il = .false.            !< An IMEX multistep scheme (#14 2.6).
   logical                     :: il_solve = .false.      !< IMEX multistep: the caller solves the implicit stage.
   integer(I4P)                :: il_ri = 0_I4P           !< IMEX multistep: the implicit ring's first slot, 0 if none.
   integer(I4P)                :: il_st = 0_I4P           !< IMEX multistep: the start-up pair's first register.
   type(stepper), pointer      :: starter => null()       !< IMEX multistep: the start-up pair (a pointer: nvfortran
                                                          !< 26.9 rejects a recursive allocatable component).
   ! a diagonally implicit Runge–Kutta scheme in the Butcher form (#13; see "Implicit Runge–Kutta stages" above)
   logical                     :: dk = .false.            !< An implicit (DIRK) tableau.
   integer(I4P)                :: dk_m = 0_I4P            !< Fixed-point iterations per implicit row, 0: the caller solves.
   integer(I4P)                :: dk_e = 0_I4P            !< Slot of E_i, the explicit part of the implicit stage.
   integer(I4P)                :: dk_nv = 0_I4P           !< Stages of a step.
   integer(I4P), allocatable   :: dk_row(:)               !< The tableau row of each stage of the step.
   integer(I4P), allocatable   :: dk_it(:)                !< Its iteration: 0 an explicit row, -1 the caller's solve,
                                                          !< 1..m a fixed-point iteration.
   real(R_P),    allocatable   :: dk_a(:,:)               !< The implicit tableau: A of a DIRK, a_im of an IMEX pair.
   ! an IMEX (additive) pair in the Butcher form (#13; see "IMEX stages" above): K^E_i in slot 2i, K^I_i in slot 2i+1
   logical                     :: im = .false.            !< An additive pair (is_additive).
   integer(I4P)                :: nk = 0_I4P              !< Stage-derivative registers summed: s, or 2s for a pair.
   ! a pair in the low-storage IMEX form (#13, 4.1; see "Forms" above): slot 1 the stage state, 2 E_i, then K^E and K^I
   ! of the last r - 1 stages, a ring of pairs; q advances at the end of each row
   logical                     :: ls = .false.            !< The low-storage IMEX form.
   integer(I4P)                :: ls_r = 0_I4P            !< Its depth r (imex_low_storage_depth).
   real(R_P),    pointer       :: ls_c_d(:,:) => null()   !< E_i's coefficients over the ring, per row, device.
   real(R_P),    pointer       :: ls_w_d(:,:) => null()   !< The update's weights [b_i, b_i], per row, device.
   ! a fully implicit scheme in FORM_FULLY_IMPLICIT (#17; see "Fully implicit stages" above): slots 1..s the increments
   ! Z_i, s+1..2s the residuals, 2s+1..3s the stage states Y_i
   logical                     :: fi = .false.            !< A fully implicit scheme.
   integer(I4P)                :: fi_it = 0_I4P           !< The open iteration window, 0 when none is open.
   integer(I4P)                :: fi_last = 0_I4P         !< The last window closed in the step, 0 before the first.
   real(R_P),    pointer       :: fi_w_d(:) => null()     !< The update's weights d = A^-T b over the Z_i, device.
   integer(I4P)                :: fi_m = 0_I4P            !< SELAH's solve: windows allowed per step; 0: the caller's.
   real(R_P)                   :: fi_t(FIRK_MAX_STAGES,FIRK_MAX_STAGES) = 0._R_P !< T of T^-1 A^-1 T = Lambda (firk_transformation).
   real(R_P)                   :: fi_ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES) = 0._R_P !< T^-1.
   real(R_P)                   :: fi_gam = 0._R_P         !< Lambda's real eigenvalue (3 stages).
   real(R_P)                   :: fi_alp(FIRK_MAX_STAGES/2) = 0._R_P !< Lambda's complex pairs alp +- i bet.
   real(R_P)                   :: fi_bet(FIRK_MAX_STAGES/2) = 0._R_P !< Their imaginary parts, > 0.
   real(R_P)                   :: fi_dt = 0._R_P          !< The step's dt, from its first solve_iteration; 0 before.
   contains
      procedure, pass(self) :: initialize
      procedure, pass(self) :: initialize_companion
      procedure, pass(self) :: destroy
      procedure, pass(self), private :: begin_step_r1, begin_step_r2, begin_step_r3, begin_step_r4, begin_step_r5
      procedure, pass(self), private :: begin_stage_r1, begin_stage_r2, begin_stage_r3, begin_stage_r4, begin_stage_r5
      procedure, pass(self), private :: end_stage_r1, end_stage_r2, end_stage_r3, end_stage_r4, end_stage_r5
      procedure, pass(self), private :: finish_step_r1, finish_step_r2, finish_step_r3, finish_step_r4, finish_step_r5
      procedure, pass(self), private :: reject_step_r1, reject_step_r2, reject_step_r3, reject_step_r4, reject_step_r5
      procedure, pass(self), private :: step_constraint_r1, step_constraint_r2, step_constraint_r3, &
                                        step_constraint_r4, step_constraint_r5
      procedure, pass(self), private :: dense_output_r1, dense_output_r2, dense_output_r3, dense_output_r4, &
                                        dense_output_r5
      procedure, pass(self), private :: hermite_output_r1, hermite_output_r2, hermite_output_r3, hermite_output_r4, &
                                        hermite_output_r5
      procedure, pass(self), private :: step_error_r1, step_error_r2, step_error_r3, step_error_r4, step_error_r5
      procedure, pass(self), private :: step_error_tol_r1, step_error_tol_r2, step_error_tol_r3, step_error_tol_r4, &
                                        step_error_tol_r5
      procedure, pass(self), private :: initial_step_norms_r1, initial_step_norms_r2, initial_step_norms_r3, &
                                        initial_step_norms_r4, initial_step_norms_r5
      procedure, pass(self), private :: initial_step_probe_r1, initial_step_probe_r2, initial_step_probe_r3, &
                                        initial_step_probe_r4, initial_step_probe_r5
      procedure, pass(self), private :: initial_step_difference_r1, initial_step_difference_r2, &
                                        initial_step_difference_r3, initial_step_difference_r4, &
                                        initial_step_difference_r5
      procedure, pass(self), private :: stage_state_view_r1, stage_state_view_r2, stage_state_view_r3, &
                                        stage_state_view_r4, stage_state_view_r5
      procedure, pass(self), private :: rhs_register_view_r1, rhs_register_view_r2, rhs_register_view_r3, &
                                        rhs_register_view_r4, rhs_register_view_r5
      procedure, pass(self), private :: rhs_implicit_register_view_r1, rhs_implicit_register_view_r2, &
                                        rhs_implicit_register_view_r3, rhs_implicit_register_view_r4, &
                                        rhs_implicit_register_view_r5
      procedure, pass(self), private :: lookahead_r1, lookahead_r2, lookahead_r3, lookahead_r4, lookahead_r5
      procedure, pass(self), private :: history_view_r1, history_view_r2, history_view_r3, history_view_r4, &
                                        history_view_r5
      procedure, pass(self), private :: explicit_part_view_r1, explicit_part_view_r2, explicit_part_view_r3, &
                                        explicit_part_view_r4, explicit_part_view_r5
      procedure, pass(self), private :: begin_iteration_r1, begin_iteration_r2, begin_iteration_r3, &
                                        begin_iteration_r4, begin_iteration_r5
      generic :: begin_step => begin_step_r1, begin_step_r2, begin_step_r3, begin_step_r4, begin_step_r5
      generic :: begin_stage => begin_stage_r1, begin_stage_r2, begin_stage_r3, begin_stage_r4, begin_stage_r5
      generic :: end_stage => end_stage_r1, end_stage_r2, end_stage_r3, end_stage_r4, end_stage_r5
      generic :: finish_step => finish_step_r1, finish_step_r2, finish_step_r3, finish_step_r4, finish_step_r5
      generic :: reject_step => reject_step_r1, reject_step_r2, reject_step_r3, reject_step_r4, reject_step_r5
      generic :: dense_output => dense_output_r1, dense_output_r2, dense_output_r3, dense_output_r4, dense_output_r5
      generic :: step_constraint => step_constraint_r1, step_constraint_r2, step_constraint_r3, step_constraint_r4, &
                                    step_constraint_r5
      generic :: hermite_output => hermite_output_r1, hermite_output_r2, hermite_output_r3, hermite_output_r4, &
                                   hermite_output_r5
      generic :: step_error => step_error_r1, step_error_r2, step_error_r3, step_error_r4, step_error_r5, &
                               step_error_tol_r1, step_error_tol_r2, step_error_tol_r3, step_error_tol_r4, &
                               step_error_tol_r5
      generic :: initial_step_norms => initial_step_norms_r1, initial_step_norms_r2, initial_step_norms_r3, &
                                       initial_step_norms_r4, initial_step_norms_r5
      generic :: initial_step_probe => initial_step_probe_r1, initial_step_probe_r2, initial_step_probe_r3, &
                                       initial_step_probe_r4, initial_step_probe_r5
      generic :: initial_step_difference => initial_step_difference_r1, initial_step_difference_r2, &
                                            initial_step_difference_r3, initial_step_difference_r4, &
                                            initial_step_difference_r5
      generic :: stage_state_view => stage_state_view_r1, stage_state_view_r2, stage_state_view_r3, &
                                     stage_state_view_r4, stage_state_view_r5
      generic :: rhs_register_view => rhs_register_view_r1, rhs_register_view_r2, rhs_register_view_r3, &
                                      rhs_register_view_r4, rhs_register_view_r5
      generic :: rhs_implicit_register_view => rhs_implicit_register_view_r1, rhs_implicit_register_view_r2, &
                                               rhs_implicit_register_view_r3, rhs_implicit_register_view_r4, &
                                               rhs_implicit_register_view_r5
      generic :: lookahead => lookahead_r1, lookahead_r2, lookahead_r3, lookahead_r4, lookahead_r5
      generic :: history_view => history_view_r1, history_view_r2, history_view_r3, history_view_r4, history_view_r5
      generic :: explicit_part_view => explicit_part_view_r1, explicit_part_view_r2, explicit_part_view_r3, &
                                       explicit_part_view_r4, explicit_part_view_r5
      generic :: begin_iteration => begin_iteration_r1, begin_iteration_r2, begin_iteration_r3, begin_iteration_r4, &
                                    begin_iteration_r5
      procedure, pass(self) :: end_iteration
      procedure, pass(self) :: solve_iteration
      procedure, pass(self) :: stage_increment
      procedure, pass(self) :: history
      procedure, pass(self) :: history_levels
      procedure, pass(self) :: history_is_ready
      procedure, pass(self) :: restart_history
      procedure, pass(self), private :: resume_history_dt, resume_history_dts
      generic :: resume_history => resume_history_dt, resume_history_dts
      procedure, pass(self) :: history_step
      procedure, pass(self) :: stage_current
      procedure, pass(self) :: stage_current_in_place !< stage_current over h's own register (#15 5.2).
      procedure, pass(self) :: stage_current_admissible
      procedure, pass(self) :: stage_state
      procedure, pass(self) :: rhs_register
      procedure, pass(self) :: rhs_implicit_register
      procedure, pass(self) :: stages
      procedure, pass(self) :: stage_time
      procedure, pass(self) :: stage_time_implicit
      procedure, pass(self) :: stage_weight
      procedure, pass(self) :: stage_weight_implicit
      procedure, pass(self) :: stage_partition
      procedure, pass(self) :: stage_euler_fraction
      procedure, pass(self) :: stage_gamma
      procedure, pass(self) :: explicit_part
      procedure, pass(self) :: ssp_coefficient => stepper_ssp_coefficient
      procedure, pass(self) :: imag_axis_bound => stepper_imag_axis_bound
      procedure, pass(self) :: real_axis_bound => stepper_real_axis_bound
      procedure, pass(self) :: state_aliases_q
      procedure, pass(self) :: stage_state_is_q
      procedure, pass(self) :: stage_needs_residual
      procedure, pass(self) :: stage_needs_explicit_residual
      procedure, pass(self) :: stage_residual_is_downwind
      procedure, pass(self) :: requires_downwind
      procedure, pass(self) :: first_same_as_last
      procedure, pass(self) :: invalidate_residuals
      procedure, pass(self) :: rkc_set_stages
endtype stepper

contains
   pure function box_of(self, bx) result(b)
   !< bx with the stepper's queue, when initialize had one (#15 D7), and where its memory is (#15 D6): the box every
   !< kernel of the step is given.
   class(stepper), intent(in) :: self !< Stepper.
   type(box),      intent(in) :: bx   !< The caller's box.
   type(box)                  :: b    !< The box of the kernels.

   b = bx
   if (self%queue /= -1_I4P) b%queue = self%queue
   b%on_device = self%on_device ! the kernels where the stepper's memory is (#15 D6)
   endfunction box_of

   recursive subroutine initialize(self, scheme, form, lb, ub, partitions, registers, stages_on_q, components, masked_q, nu, &
                         alpha, iterations, fsal, fused_start, queue, on_device)
   !< Set the scheme and its storage form for a field of rank size(lb); allocate the registers (or take the caller's).
   class(stepper),     intent(inout)                  :: self          !< Stepper.
   character(*),       intent(in)                     :: scheme        !< Scheme name (selah_schemes, selah_splittings).
   character(*),       intent(in)                     :: form          !< Storage form (selah_storage).
   integer(I4P),       intent(in)                     :: lb(:), ub(:)  !< Bounds of the field, ghosts included (rank k).
   integer(I4P),       intent(in), optional           :: partitions(2,2) !< Splitting: (v1, v2) of partitions 1, 2.
   real(R_P),          intent(in), optional, pointer  :: registers(:,:,:,:,:,:) !< The caller's registers.
   logical,            intent(in), optional           :: stages_on_q   !< Butcher form: the stages whose row of A is
                                                                       !< zero are evaluated on q (default .false.).
   logical,            intent(in), optional           :: components    !< Rank below 5: the field's first dimension
                                                                       !< holds its components (selah_box).
   logical,            intent(in), optional           :: masked_q      !< The masked cells of every stage state are
                                                                       !< q^n (default .false.: left untouched).
   real(R_P),          intent(in), optional           :: nu            !< The leapfrog filter's strength, 0 <= nu < 1
                                                                       !< (default: the scheme's).
   real(R_P),          intent(in), optional           :: alpha         !< The leapfrog filter's share on U^n,
                                                                       !< 0 <= alpha <= 1 (default: the scheme's).
   integer(I4P),       intent(in), optional           :: iterations    !< The fixed-point iterations of an implicit
                                                                       !< scheme (am-<k>, abm-<k>, bdf-<k>: >= 1,
                                                                       !< default selah_lmm multistep_iterations; a
                                                                       !< DIRK or an IMEX pair: 0, the caller solves
                                                                       !< each implicit stage, or >= 1).
   logical,            intent(in), optional           :: fsal          !< Butcher form, a first-same-as-last scheme:
                                                                       !< the last stage's residual becomes the next
                                                                       !< step's first (default .false.).
   logical,            intent(in), optional           :: fused_start   !< FORM_SHU_OSHER_2R: the first stage stores u^n
                                                                       !< (#15 2.5): no copy at begin_step; q must
                                                                       !< stay as begin_step saw it until end_stage(1).
   integer(I4P),       intent(in), optional           :: queue         !< The OpenACC queue of the stepper's kernels
                                                                       !< (#15 D7): launched without waiting; default
                                                                       !< -1 (acc_async_sync), the box's queue.
   logical,            intent(in), optional           :: on_device     !< A device build: .false. keeps the registers
                                                                       !< and coefficients in host memory and runs
                                                                       !< the kernels on the host (#15 D6; default
                                                                       !< .true.). Ignored by a host build.
   integer(I4P)                                       :: nreg, ierr  !< Registers needed, error status.
   integer(I4P)                                       :: k           !< Stage.
   type(box)                                          :: bx          !< The field's dimensions as rank 5.
   real(R_P), allocatable                             :: at(:,:)     !< Transposed A, a contiguous array.
   real(R_P), allocatable                             :: be(:)       !< b - b_hat, a contiguous array.

   call self%destroy
   self%queue = -1_I4P
   if (present(queue)) self%queue = queue
   self%on_device = .true.
   if (present(on_device)) self%on_device = on_device
   self%scheme = trim(adjustl(scheme))
   self%form = trim(adjustl(form))
   self%rank = size(lb, kind=I4P)
   if (size(ub) /= self%rank) error stop 'selah stepper: lb and ub must have the rank of the field'
   if (self%rank < 5_I4P .and. .not. present(components)) &
      error stop 'selah stepper: a field of rank below 5 needs components= (its first dimension holds components?)'
   self%components = .true.
   if (present(components)) self%components = components
   self%masked_q = .false.
   if (present(masked_q)) self%masked_q = masked_q
   if (self%rank == 5_I4P .and. .not. self%components) error stop 'selah stepper: a rank-5 field has components'
   bx = box_range(lb, lb, ub, self%components)
   self%lb = bx%lb
   self%ub = bx%hi
   self%lbk = 1_I4P ; self%ubk = 1_I4P
   self%lbk(1:self%rank) = lb
   self%ubk(1:self%rank) = ub
   nreg = registers_needed(self%scheme, self%form)
   if (nreg < 0) error stop 'selah stepper: scheme "'//self%scheme//'" has no form "'//self%form//'"'
   self%bt = butcher(self%scheme)
   if (self%bt%downwind) then ! #16: the stages with b_k < 0 evaluate F~, so each column must have one sign
      if (self%form /= FORM_BUTCHER) error stop 'selah stepper: a downwind scheme runs in the Butcher form only'
      if (.not. one_sign_columns(self%bt)) &
         error stop 'selah stepper: a downwind scheme needs one sign in every column of its tableau'
   endif
   select case(self%form)
   case(FORM_BUTCHER)
      self%nstages = self%bt%stages
      self%nk = self%nstages
      self%im = is_additive(self%bt)
      if (self%im) self%nk = 2_I4P * self%nstages
      if (.not. is_explicit(self%bt)) call dirk_setup(self, iterations)
      ! A^T through a contiguous array, not the expression transpose(A): gfortran 14.3 passes that expression on to
      ! FUNDAL's contiguous dummy without the copy it needs, so at_d held A itself (every Butcher stage state but the
      ! first wrong; seen in ADAM's build, -cpp -O0/-O2; SELAH's -std=f2018 build hides it)
      if (self%im) then ! a pair: the two tableaux interleaved as their stage derivatives are, K^E_j then K^I_j
         allocate(at(self%nk, self%nstages))
         at(1::2,:) = transpose(self%bt%a) ; at(2::2,:) = transpose(self%bt%a_im)
         be = interleave(self%bt%b, self%bt%b_im)
      else
         at = transpose(self%bt%a)
         be = self%bt%b
      endif
      call mem_assign(self%on_device, dst=self%at_d, src=at)
      call mem_assign(self%on_device, dst=self%b_d, src=be)
      if (allocated(self%bt%b_hat)) then ! a contiguous array, not the expression (see at above)
         if (self%im) then
            be = interleave(self%bt%b - self%bt%b_hat, self%bt%b_im - self%bt%b_hat_im)
         else
            be = self%bt%b - self%bt%b_hat
         endif
         call mem_assign(self%on_device, dst=self%be_d, src=be)
      endif
      be = 0._R_P * self%bt%b ; call mem_assign(self%on_device, dst=self%dense_d, src=be) ! dense output's weights
      if (allocated(self%bt%b_hat2)) then ! a pair with two estimates (dopri-853, bs-54)
         be = self%bt%b - self%bt%b_hat2
         call mem_assign(self%on_device, dst=self%be2_d, src=be)
      endif
      if (.not. self%im .and. is_explicit(self%bt)) call build_term_lists(self)
   case(FORM_SHU_OSHER_2R)
      self%r2 = shu_osher_2r(self%scheme)
      self%nstages = self%r2%stages
      if (allocated(self%bt%b_hat)) self%be_lo = self%bt%b - self%bt%b_hat ! the third register accumulates the estimate
   case(FORM_WILLIAMSON_2N)
      self%w2n = williamson_2n(self%scheme)
      self%nstages = self%w2n%stages
   case(FORM_KCL_2R, FORM_KCL_3R) ! Kennedy, Carpenter & Lewis (2000): the registers X, R, E, u^n (and T, 3R)
      call kcl_setup(self)
   case(FORM_RKC) ! Y_0 = u^n (1), the residual (2), F(Y_0) (3), Y_j by parity (4: odd j, 5: even j)
      self%rc = rkc(self%scheme)
      self%nstages = self%rc%stages
      self%rc_r0 = 3_I4P
   case(FORM_KETCHESON_3S) ! Ketcheson's 3S*: S2 (1), the residual (2), S3 = u^n (3), a pair's E (4)
      self%k3s = ketcheson_3s(self%scheme)
      self%nstages = self%k3s%stages
      if (allocated(self%bt%b_hat)) self%be_lo = self%bt%b - self%bt%b_hat
   case(FORM_KETCHESON_2R)
      self%nstages = self%bt%stages
      self%k2_n = 0_I4P ! ssp-104
      if (trim(self%scheme) == SCHEME_SSPRK_93) self%k2_n = 3_I4P
      if (trim(self%scheme) == SCHEME_SSPRK_163) self%k2_n = 4_I4P
      if (self%k2_n > 0_I4P) then ! SSPRK(n^2,3): r = n^2 - n, q2 saved after stage m, combined at stage kc
         self%k2_r = real(self%k2_n * self%k2_n - self%k2_n, R_P)
         self%k2_m = (self%k2_n - 1_I4P) * (self%k2_n - 2_I4P) / 2_I4P
         self%k2_kc = self%k2_n * (self%k2_n + 1_I4P) / 2_I4P
      endif
   case(FORM_LINEAR_SSP_2R)
      self%nstages = lssp_stages(self%scheme)
      self%lssp_a = lssp_alpha(self%nstages, lssp_order_s(self%scheme))
      self%lssp_theta = merge(1._R_P, 0.5_R_P, lssp_order_s(self%scheme))
   case(FORM_SPLITTING)
      if (.not. present(partitions)) error stop 'selah stepper: a splitting needs the components of its partitions'
      self%sc = splitting(self%scheme)
      self%nstages = self%sc%flows
      self%part = partitions
   case(FORM_LEAPFROG)
      self%lf = leapfrog(self%scheme)
      if (present(nu)) self%lf%nu = nu
      if (present(alpha)) self%lf%alpha = alpha
      if (self%lf%nu < 0._R_P .or. self%lf%nu >= 1._R_P) error stop 'selah stepper: the leapfrog filter needs 0 <= nu < 1'
      if (self%lf%alpha < 0._R_P .or. self%lf%alpha > 1._R_P) &
         error stop 'selah stepper: the leapfrog filter needs 0 <= alpha <= 1'
      self%r2 = shu_osher_2r(SCHEME_SSP_22) ! the start-up step
      self%nstages = 1_I4P
      self%lf_imag = leapfrog_imag_axis_bound(self%lf)
      self%lf_real = leapfrog_real_axis_bound(self%lf)
      ! the history: one solution level (the filtered U^{n-1}, slot 1), the residual (slot 2); rings of length 1
      self%hs_ms = 1_I4P ; self%hs_mr = 0_I4P ; self%hs_need = 1_I4P ; self%hs_filled = 0_I4P
      self%hs_base_s = 1_I4P ; self%hs_base_r = 2_I4P ; self%hs_period = 1_I4P ; self%hs_phase = 0_I4P
   case(FORM_MULTISTEP)
      call multistep_setup(self, iterations)
   case(FORM_IMEX_LOW_STORAGE)
      call imex_low_storage_setup(self, iterations)
   case(FORM_FULLY_IMPLICIT) ! the increments Z_i (1..s), the residuals (s+1..2s), the stage states (2s+1..3s)
      call firk_setup(self, iterations)
   endselect
   if (self%form /= FORM_LEAPFROG .and. (present(nu) .or. present(alpha))) &
      error stop 'selah stepper: nu= and alpha= are the leapfrog form''s'
   if (present(iterations) .and. .not. (self%fp .or. self%dk .or. self%fi)) &
      error stop 'selah stepper: iterations= is the implicit schemes'' (am-<k>, abm-<k>, bdf-<k>, the DIRKs, the FIRKs)'
   k = max(self%nstages, self%r2%stages, self%st_stages, self%dk_nv)
   if (self%form == FORM_RKC) k = RKC_MAX_STAGES + 1_I4P ! any s (rkc_set_stages), and stage s + 1 of the estimate
   allocate(self%on_q(k), self%ef(k))
   call euler_steps(self)
   if (self%form == FORM_MULTISTEP .or. self%kcl_d > 0_I4P .or. self%form == FORM_RKC) then ! stage 1 on U^n, the
                                                                    ! others in their register
      self%on_q = .false.
      self%on_q(1) = .true.
      if (self%form == FORM_RKC) self%on_q(self%nstages+1:) = .true. ! stage s + 1 (the estimate's) on Y_s = q
   elseif (self%form == FORM_BUTCHER .or. self%ls .or. self%fi) then
      self%on_q = .false.
      if (present(stages_on_q)) then
         if (stages_on_q) then
            do k=1, self%stages()
               self%on_q(k) = all(self%bt%a(row_of(self, k),:) == 0._R_P)
               if (self%dk) self%on_q(k) = self%on_q(k) .and. all(self%dk_a(row_of(self, k),:) == 0._R_P)
            enddo
         endif
      endif
   else
      self%on_q = .true.
   endif
   block ! initial_step's weights, resident: no allocation per call (#15 3.4)
      real(R_P) :: w(3)
      w = [0._R_P, 0._R_P, 1._R_P] ; call mem_assign(self%on_device, dst=self%is_w_d, src=w)
      w = 0._R_P ; call mem_assign(self%on_device, dst=self%is_e_d, src=w(1:2))
   endblock
   self%so_fused = .false.
   if (present(fused_start)) then
      if (fused_start .and. self%form /= FORM_SHU_OSHER_2R) &
         error stop 'selah stepper: fused_start= is the two-register Shu-Osher form''s (FORM_SHU_OSHER_2R)'
      self%so_fused = fused_start
   endif
   if (present(fsal)) then
      if (fsal) then
         if (self%form == FORM_RKC) then ! the RKC2 estimate: stage s + 1 evaluates F(Y_s), the next step's F(Y_0)
            if (self%rc%kind /= 2_I4P) error stop 'selah stepper: fsal= on FORM_RKC needs an RKC2 scheme (its estimate)'
         else
            if (self%form /= FORM_BUTCHER) error stop 'selah stepper: fsal= is the Butcher form''s (and the RKC form''s)'
            if (.not. self%first_same_as_last()) error stop 'selah stepper: fsal= needs a first-same-as-last scheme'
         endif
         self%fsal = .true.
      endif
   endif
   if (present(registers)) then
      if (self%rank /= 5_I4P) error stop 'selah stepper: the caller passes registers for rank-5 fields only'
      if (.not. associated(registers)) error stop 'selah stepper: the registers passed are not associated'
      if (.not. is_contiguous(registers)) error stop 'selah stepper: the registers passed must be contiguous'
      if (size(registers, 6) < nreg) error stop 'selah stepper: too few registers passed'
      if (lbound(registers, 6) /= 1) error stop 'selah stepper: the registers passed must be numbered from 1 (dim 6)'
      if (any(lbound(registers) /= [self%lb, 1_I4P]) .or. &
          any(ubound(registers, kind=I4P) /= [self%ub, ubound(registers, 6, kind=I4P)])) &
         error stop 'selah stepper: the registers passed do not have the bounds of the field (lb, ub)'
      self%regs => registers
      self%owned = .false.
   else
      ! zeroed, so that every register starts finite (the 2N form's first stage no longer reads Delta Q: A_1 = 0)
      call mem_alloc(self%on_device, fptr_dev=self%regs, ubounds=[self%ub, nreg], lbounds=[self%lb, 1_I4P], &
                     init_value=0._R_P, ierr=ierr)
      if (ierr /= 0) error stop 'selah stepper: the registers could not be allocated'
      self%owned = .true.
   endif
   if (self%il) then ! nested: .and. need not short-circuit, and st_scheme can be unallocated when not il
      if (len_trim(self%st_scheme) > 0) call imex_lmm_starter_init(self)
   endif
   endsubroutine initialize

   subroutine imex_lmm_starter_init(self)
   !< The start-up pair of an IMEX multistep scheme (#14 2.6): an inner stepper of the field's rank-5 view, its
   !< registers the section of these from il_st on (registers_needed counts them), in the outer one's solve mode.
   class(stepper), intent(inout)  :: self                     !< Stepper.
   real(R_P), pointer, contiguous :: sreg(:,:,:,:,:,:) => null() !< The pair's registers.

   allocate(self%starter)
   sreg(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):,1:) => self%regs(:,:,:,:,:,self%il_st:)
   if (self%il_solve) then
      call self%starter%initialize(trim(self%st_scheme), FORM_BUTCHER, lb=self%lb, ub=self%ub, registers=sreg, &
                                   iterations=0_I4P, queue=self%queue, on_device=self%on_device)
   else
      call self%starter%initialize(trim(self%st_scheme), FORM_BUTCHER, lb=self%lb, ub=self%ub, registers=sreg, &
                                   queue=self%queue, on_device=self%on_device)
   endif
   endsubroutine imex_lmm_starter_init

   subroutine initialize_companion(self, field, lb, ub, partitions, registers, components)
   !< A companion of the stepper `field`: a stepper of the same scheme, form and stages on q, for another state that
   !< advances with the field in the same step (see "Companion states" above).
   class(stepper),     intent(inout)                  :: self          !< Companion.
   class(stepper),     intent(in)                     :: field         !< The field's stepper, initialised.
   integer(I4P),       intent(in)                     :: lb(:), ub(:)  !< Bounds of the companion's state (rank k).
   integer(I4P),       intent(in), optional           :: partitions(2,2) !< Splitting: the companion's partitions.
   real(R_P),          intent(in), optional, pointer  :: registers(:,:,:,:,:,:) !< The caller's registers (rank 5).
   logical,            intent(in), optional           :: components    !< Rank below 5: the first dimension holds
                                                                       !< components.

   if (field%nstages == 0_I4P) error stop 'selah stepper: a companion needs an initialised field stepper'
   if (field%dk) error stop 'selah stepper: a companion of an implicit Runge–Kutta scheme is not supported'
   if (field%form == FORM_SPLITTING .and. .not. present(partitions)) &
      error stop 'selah stepper: a companion of a splitting needs the components of its own partitions'
   if (field%form == FORM_LEAPFROG) then ! the field's filter, which may not be the scheme's default
      call self%initialize(field%scheme, field%form, lb, ub, registers=registers, components=components, &
                           nu=field%lf%nu, alpha=field%lf%alpha, queue=field%queue, &
                           on_device=field%on_device)
   elseif (field%fp) then ! the field's iterations, which may not be the scheme's default
      call self%initialize(field%scheme, field%form, lb, ub, registers=registers, components=components, &
                           iterations=field%fp_m, queue=field%queue, on_device=field%on_device)
   else
      call self%initialize(field%scheme, field%form, lb, ub, partitions=partitions, registers=registers, &
                           stages_on_q=any(field%on_q) .and. field%form == FORM_BUTCHER, components=components, &
                           queue=field%queue, on_device=field%on_device)
   endif
   endsubroutine initialize_companion

   subroutine multistep_setup(self, iterations)
   !< FORM_MULTISTEP: the scheme's step as operations on the rings (see "The history" above): its history levels, the
   !< register layout, the terms of each operation in the order of the levels, their slots at every phase of the
   !< rings, and the axis bounds. A linear multistep scheme is the one-stage case of a multistep-multistage one
   !< (msrk_coefficients): d(1,0) = 1, q(j) = a(j+1), b(1) = b(1), bh(j) = b(j+1). An implicit one (b_0 /= 0) runs by
   !< fixed-point stages (fixed_point_setup).
   class(stepper), intent(inout)        :: self       !< Stepper.
   integer(I4P),   intent(in), optional :: iterations !< An implicit scheme's fixed-point iterations.
   type(lmm_coefficients)        :: c    !< Coefficients of a linear multistep scheme.
   type(msrk_coefficients)       :: ms   !< The scheme as a multistep-multistage one.
   integer(I4P)                  :: j, m, lr, ph, o, nt !< Level, term, ring length, phase, operation, terms.
   integer(I4P)                  :: kk, l, nfix !< Stages, stage registers.
   integer(I4P), allocatable     :: slots(:,:,:) !< Slots of the terms at each phase.
   type(butcher_tableau)         :: st   !< The start-up scheme.

   if (any(trim(self%scheme) == IMEX_LMM_SCHEMES)) then
      call imex_lmm_setup(self, iterations)
      return
   endif
   ms = msrk(self%scheme)
   if (ms%steps == 0_I4P) then ! a linear multistep scheme, as one stage
      c = lmm(self%scheme)
      if (c%b(0) /= 0._R_P) then
         if (present(iterations)) then
            call fixed_point_setup(self, c, iterations)
         else
            call fixed_point_setup(self, c, multistep_iterations(self%scheme))
         endif
         return
      endif
      ms%steps = c%k ; ms%stages = 1_I4P ; ms%order = lmm_order(c)
      allocate(ms%d(1,0:c%k-1), ms%ah(1,1:c%k-1), ms%a(1,1), ms%q(0:c%k-1), ms%bh(1:c%k-1), ms%b(1), ms%c(1))
      ms%d = 0._R_P ; ms%d(1,0) = 1._R_P ; ms%ah = 0._R_P ; ms%a = 0._R_P ; ms%c = 0._R_P
      ms%q(0:c%k-1) = c%a(1:c%k) ; ms%b(1) = c%b(1) ; ms%bh(1:c%k-1) = c%b(2:c%k)
      ms%imag_bound = lmm_imag_axis_bound(c) ; ms%real_bound = lmm_real_axis_bound(c)
   endif
   call msrk_history(ms, self%hs_ms, self%hs_mr)
   call lmm_ssp_family(self%scheme, self%ms_k, self%ms_p, self%ms_vss)
   self%ms_ssp = self%ms_k > 0_I4P
   self%nstages = ms%stages
   self%hs_need = ms%steps - 1_I4P
   allocate(self%hs_dts(max(self%hs_need, 1_I4P)))
   self%hs_dts = 0._R_P
   self%hs_filled = 0_I4P ; self%hs_phase = 0_I4P
   ! the start-up scheme (D8 of #10): its stages in the stage registers, slot 1 the stage state, 2..s the residuals
   self%st_scheme = multistep_starter(self%scheme)
   self%st_stages = 0_I4P
   if (len(self%st_scheme) > 0) then
      st = butcher(self%st_scheme)
      self%st_stages = st%stages
      self%st_c = st%c
   endif
   nfix = max(self%nstages, self%st_stages)
   if (nfix == 1_I4P) nfix = 0_I4P
   self%hs_base_r = nfix + 1_I4P
   self%hs_base_s = self%hs_base_r + self%hs_mr + 1_I4P
   lr = self%hs_mr + 1_I4P
   self%hs_period = lr
   if (self%hs_ms > 0_I4P) self%hs_period = lcm(lr, self%hs_ms)
   ! operations 1..ms_main: the scheme's stage states 2..s, then its update; then the start-up's stage states, update
   self%ms_main = self%nstages
   self%ms_ops = self%ms_main + self%st_stages
   nt = max(self%hs_ms + self%nstages + self%hs_mr, self%st_stages)
   allocate(self%ms_n(self%ms_ops), self%ms_na(self%ms_ops), self%ms_c0(self%ms_ops), self%ms_ref(nt,self%ms_ops), &
            self%ms_coef(nt,self%ms_ops))
   self%ms_c = ms%c
   self%ms_ref = 0_I4P ; self%ms_coef = 0._R_P
   ! stage k (o = k - 1): sum_j d(k,j) U^{n-j} + dt (sum_{l<k} a(k,l) R(Y_l) + sum_{j>=1} ah(k,j) R^{n-j});
   ! the update (o = s): sum_j q(j) U^{n-j} + dt (sum_l b(l) R(Y_l) + sum_{j>=1} bh(j) R^{n-j}); each sum newest first
   do kk=2, self%nstages + 1_I4P
      o = kk - 1_I4P
      m = 0_I4P
      if (kk <= self%nstages) then
         self%ms_c0(o) = ms%d(kk,0)
         do j=1, self%hs_ms
            call add_term(self, o, m, REF_SOLUTION, j, ms%d(kk,j))
         enddo
         self%ms_na(o) = m
         do l=1, kk - 1_I4P
            call add_term(self, o, m, REF_STAGE, l, ms%a(kk,l))
         enddo
         do j=1, self%hs_mr
            call add_term(self, o, m, REF_RESIDUAL, j, ms%ah(kk,j))
         enddo
      else
         self%ms_c0(o) = ms%q(0)
         do j=1, self%hs_ms
            call add_term(self, o, m, REF_SOLUTION, j, ms%q(j))
         enddo
         self%ms_na(o) = m
         do l=1, self%nstages
            call add_term(self, o, m, REF_STAGE, l, ms%b(l))
         enddo
         do j=1, self%hs_mr
            call add_term(self, o, m, REF_RESIDUAL, j, ms%bh(j))
         enddo
      endif
      self%ms_n(o) = m
   enddo
   ! the start-up (a Butcher step): stage k's state q + dt sum_{l<k} a_kl R(Y_l); the update q + dt sum_l b_l R(Y_l)
   do kk=2, self%st_stages + 1_I4P
      o = self%ms_main + kk - 1_I4P
      self%ms_c0(o) = 1._R_P ; self%ms_na(o) = 0_I4P
      m = 0_I4P
      do l=1, min(kk - 1_I4P, self%st_stages)
         if (kk <= self%st_stages) then
            call add_term(self, o, m, REF_STAGE, l, st%a(kk,l))
         else
            call add_term(self, o, m, REF_STAGE, l, st%b(l))
         endif
      enddo
      self%ms_n(o) = m
   enddo
   allocate(slots(nt, self%ms_ops, self%hs_period))
   slots = 1_I4P
   do ph=0, self%hs_period - 1_I4P
      do o=1, self%ms_ops
         do m=1, self%ms_n(o)
            slots(m,o,ph+1) = ref_slot(self, self%ms_ref(m,o), ph)
         enddo
      enddo
   enddo
   call mem_assign(self%on_device, dst=self%ms_coef_d, src=self%ms_coef)
   call mem_assign(self%on_device, dst=self%ms_slot_d, src=slots)
   self%lf_imag = ms%imag_bound
   self%lf_real = ms%real_bound
   endsubroutine multistep_setup

   subroutine imex_lmm_setup(self, iterations)
   !< FORM_MULTISTEP, an IMEX multistep scheme (#14 2.6; Ascher, Ruuth & Wetton 1995): stage 1 on q = U^n takes R^E_n
   !< (rhs_register, the explicit ring's head) and, when the scheme reads it, R^I_n (rhs_implicit_register, the
   !< implicit ring's head); the implicit stage solves U = E + gamma R^I(U), gamma = dt g_0, E = sum_j a_j U^{n+1-j}
   !< + dt sum_j b_j R^E_{n+1-j} + dt sum_{j>=1} g_j R^I_{n+1-j}: by the caller (iterations=0: stage 2's state holds E,
   !< the caller writes U there; explicit_part() is E) or by m fixed-point iterations on R^I alone (iterations = m >= 1,
   !< the default the scheme's order), as fixed_point_setup with b_0 = g_0, from E (stage 2's state; m + 1 stages).
   !< Operations: 1 E, 2 stage 2's state E (the first iterate, or the caller's guess), 3 the update (E + gamma R^I of
   !< the last stage's state, or the caller's U). The start-up steps are an IMEX pair's (imex_lmm_starter), driven through this stepper by an inner one on a
   !< section of these registers; each start-up step's stage-1 residuals and U^n go into the rings.
   class(stepper), intent(inout)        :: self       !< Stepper.
   integer(I4P),   intent(in), optional :: iterations !< Fixed-point iterations; 0: the caller solves.
   type(imex_lmm_coefficients)          :: c          !< Coefficients.
   integer(I4P)                         :: j, m, lr, ph, o, nt, mi, it !< Counters, sizes.
   integer(I4P), allocatable            :: slots(:,:,:) !< Slots of the terms at each phase.

   c = imex_lmm(self%scheme)
   it = multistep_iterations(self%scheme)
   if (present(iterations)) it = iterations
   if (it < 0_I4P) error stop 'selah stepper: an IMEX multistep scheme needs iterations >= 0'
   self%il = .true. ; self%fp = .true.
   self%il_solve = it == 0_I4P
   self%fp_m = max(it, 1_I4P) ; self%fp_np = 0_I4P
   self%fp_b0 = c%g(0)
   self%nstages = merge(2_I4P, self%fp_m + 1_I4P, self%il_solve) ! stage 2 holds the caller's solve or E
   call imex_lmm_history(c, self%hs_ms, self%hs_mr, mi)
   self%hs_need = c%k - 1_I4P
   allocate(self%hs_dts(max(self%hs_need, 1_I4P)))
   self%hs_dts = 0._R_P
   self%hs_filled = 0_I4P ; self%hs_phase = 0_I4P
   self%st_scheme = imex_lmm_starter(self%scheme) ! an inner stepper, not the explicit start-up's operations
   self%st_stages = 0_I4P
   self%fp_s = [1_I4P, 2_I4P] ; self%fp_e = 3_I4P
   self%hs_base_r = 4_I4P
   self%hs_base_s = self%hs_base_r + self%hs_mr + 1_I4P
   self%il_ri = 0_I4P
   if (mi >= 0_I4P) self%il_ri = self%hs_base_s + self%hs_ms
   self%il_st = self%hs_base_s + self%hs_ms
   if (self%il_ri > 0_I4P) self%il_st = self%il_ri + self%hs_mr + 1_I4P
   lr = self%hs_mr + 1_I4P
   self%hs_period = lr
   if (self%hs_ms > 0_I4P) self%hs_period = lcm(lr, self%hs_ms)
   self%ms_main = 3_I4P ; self%ms_ops = 3_I4P
   nt = self%hs_ms + 1_I4P + 2_I4P * (self%hs_mr + 1_I4P) + 2_I4P
   allocate(self%ms_n(self%ms_ops), self%ms_na(self%ms_ops), self%ms_c0(self%ms_ops), self%ms_ref(nt,self%ms_ops), &
            self%ms_coef(nt,self%ms_ops))
   allocate(self%ms_c(self%nstages))
   self%ms_c = 1._R_P ; self%ms_c(1) = 0._R_P ! the implicit stage at t^{n+1}, stage 1 at t^n
   self%ms_ref = 0_I4P ; self%ms_coef = 0._R_P
   ! 1: E = a_1 q + sum_j a_{j+1} U^{n-j} + dt (b_1 R^E_n + sum_j b_{j+1} R^E_{n-j} + sum_{j>=0} g_{j+1} R^I_{n-j})
   o = 1_I4P ; m = 0_I4P
   self%ms_c0(o) = c%a(1)
   do j=1, self%hs_ms
      call add_term(self, o, m, REF_SOLUTION, j, c%a(j+1))
   enddo
   self%ms_na(o) = m
   call add_term(self, o, m, REF_STAGE, 1_I4P, c%b(1))
   do j=1, min(self%hs_mr, c%k - 1_I4P)
      call add_term(self, o, m, REF_RESIDUAL, j, c%b(j+1))
   enddo
   if (self%il_ri > 0_I4P) then
      do j=0, min(self%hs_mr, c%k - 1_I4P)
         call add_term(self, o, m, REF_IMPLICIT, j, c%g(j+1))
      enddo
   endif
   self%ms_n(o) = m
   ! 2: stage 2's state E: the fixed point's start, or the caller's guess
   o = 2_I4P ; m = 0_I4P
   self%ms_c0(o) = 0._R_P
   call add_term(self, o, m, REF_FIXED, self%fp_e, 1._R_P)
   self%ms_na(o) = m
   self%ms_n(o) = m
   ! 3: the update: E + gamma R^I(the last iterate), or the caller's U (stage 2's state)
   o = 3_I4P ; m = 0_I4P
   self%ms_c0(o) = 0._R_P
   if (self%il_solve) then
      call add_term(self, o, m, REF_FIXED, fp_state_slot(self, 2_I4P), 1._R_P)
      self%ms_na(o) = m
   else
      call add_term(self, o, m, REF_FIXED, self%fp_e, 1._R_P)
      self%ms_na(o) = m
      call add_term(self, o, m, REF_FIXED, fp_rhs_slot(self, self%nstages), c%g(0))
   endif
   self%ms_n(o) = m
   allocate(slots(nt, self%ms_ops, self%hs_period))
   slots = 1_I4P
   do ph=0, self%hs_period - 1_I4P
      do o=1, self%ms_ops
         do m=1, self%ms_n(o)
            slots(m,o,ph+1) = ref_slot(self, self%ms_ref(m,o), ph)
         enddo
      enddo
   enddo
   call mem_assign(self%on_device, dst=self%ms_coef_d, src=self%ms_coef)
   call mem_assign(self%on_device, dst=self%ms_slot_d, src=slots)
   self%lf_imag = 0._R_P ; self%lf_real = 0._R_P ! an IMEX step has no axis bound of its own (its explicit part's)
   endsubroutine imex_lmm_setup

   subroutine fixed_point_setup(self, c, iterations)
   !< FORM_MULTISTEP, an implicit scheme run by fixed-point stages (see "Fixed-point stages" above): stage 1 on q = U^n,
   !< then a predictor stage (`abm-<k>`: the Adams–Bashforth step) or none, then the fixed-point stages, each state
   !< E + gamma R(the previous stage's state), gamma = dt b_0; the update q = E + gamma R(the last stage's state).
   !< Operations: 1 the explicit part E = sum_j a_j U^{n+1-j} + dt sum_{j>=1} b_j R^{n+1-j} into its register; 2 the
   !< first iterate (the predictor's step, or E + gamma R^n) into the first stage register; 3 the update; then the
   !< start-up's. The later fixed-point states are made in place by selah_lincomb (two registers, by turns state and
   !< residual). The axis bounds are those of the step the iterations make (selah_lmm fixed_point_*_axis_bound).
   class(stepper),         intent(inout) :: self       !< Stepper.
   type(lmm_coefficients), intent(in)    :: c          !< The implicit scheme.
   integer(I4P),           intent(in)    :: iterations !< Fixed-point iterations, >= 1.
   type(lmm_coefficients)                :: cp         !< The predictor (k = 0: none).
   integer(I4P)                          :: j, m, lr, ph, o, nt, kk, l, nfix !< Counters, sizes.
   integer(I4P)                          :: ps, pr     !< The predictor's history levels.
   integer(I4P), allocatable             :: slots(:,:,:) !< Slots of the terms at each phase.
   type(butcher_tableau)                 :: st         !< The start-up scheme.

   if (iterations < 1_I4P) error stop 'selah stepper: an implicit multistep scheme needs iterations >= 1'
   cp = multistep_predictor(self%scheme)
   self%fp = .true.
   self%fp_m = iterations
   self%fp_np = 0_I4P
   if (cp%k > 0_I4P) self%fp_np = 1_I4P
   self%fp_b0 = c%b(0)
   self%nstages = self%fp_m + self%fp_np
   call lmm_history(c, self%hs_ms, self%hs_mr)
   if (cp%k > 0_I4P) then
      call lmm_history(cp, ps, pr)
      self%hs_ms = max(self%hs_ms, ps) ; self%hs_mr = max(self%hs_mr, pr)
   endif
   self%hs_need = max(c%k, cp%k) - 1_I4P
   allocate(self%hs_dts(max(self%hs_need, 1_I4P)))
   self%hs_dts = 0._R_P
   self%hs_filled = 0_I4P ; self%hs_phase = 0_I4P
   self%st_scheme = multistep_starter(self%scheme)
   self%st_stages = 0_I4P
   if (len(self%st_scheme) > 0) then
      st = butcher(self%st_scheme)
      self%st_stages = st%stages
      self%st_c = st%c
   endif
   ! slots 1, 2: the stage registers; 3: E; the start-up's stage registers share 1 .. s
   nfix = 3_I4P
   if (self%st_stages > 1_I4P) nfix = max(nfix, self%st_stages)
   self%fp_s = [1_I4P, 2_I4P] ; self%fp_e = 3_I4P
   self%hs_base_r = nfix + 1_I4P
   self%hs_base_s = self%hs_base_r + self%hs_mr + 1_I4P
   lr = self%hs_mr + 1_I4P
   self%hs_period = lr
   if (self%hs_ms > 0_I4P) self%hs_period = lcm(lr, self%hs_ms)
   self%ms_main = 3_I4P
   self%ms_ops = self%ms_main + self%st_stages
   nt = max(self%hs_ms + 1_I4P + self%hs_mr, self%st_stages, 2_I4P)
   allocate(self%ms_n(self%ms_ops), self%ms_na(self%ms_ops), self%ms_c0(self%ms_ops), self%ms_ref(nt,self%ms_ops), &
            self%ms_coef(nt,self%ms_ops))
   allocate(self%ms_c(self%nstages))
   self%ms_c = 1._R_P ; self%ms_c(1) = 0._R_P ! every iterate at t^{n+1}, stage 1 at t^n
   self%ms_ref = 0_I4P ; self%ms_coef = 0._R_P
   ! 1: E = a_1 q + sum_j a_{j+1} U^{n-j} + dt (b_1 R^n + sum_j b_{j+1} R^{n-j}), each sum newest first
   o = 1_I4P ; m = 0_I4P
   self%ms_c0(o) = c%a(1)
   do j=1, min(self%hs_ms, c%k - 1_I4P)
      call add_term(self, o, m, REF_SOLUTION, j, c%a(j+1))
   enddo
   self%ms_na(o) = m
   call add_term(self, o, m, REF_STAGE, 1_I4P, c%b(1))
   do j=1, min(self%hs_mr, c%k - 1_I4P)
      call add_term(self, o, m, REF_RESIDUAL, j, c%b(j+1))
   enddo
   self%ms_n(o) = m
   ! 2: the first iterate: the predictor's step, or E + gamma R^n
   o = 2_I4P ; m = 0_I4P
   if (cp%k > 0_I4P) then
      self%ms_c0(o) = cp%a(1)
      do j=1, min(self%hs_ms, cp%k - 1_I4P)
         call add_term(self, o, m, REF_SOLUTION, j, cp%a(j+1))
      enddo
      self%ms_na(o) = m
      call add_term(self, o, m, REF_STAGE, 1_I4P, cp%b(1))
      do j=1, min(self%hs_mr, cp%k - 1_I4P)
         call add_term(self, o, m, REF_RESIDUAL, j, cp%b(j+1))
      enddo
   else
      self%ms_c0(o) = 0._R_P
      call add_term(self, o, m, REF_FIXED, self%fp_e, 1._R_P)
      self%ms_na(o) = m
      call add_term(self, o, m, REF_STAGE, 1_I4P, c%b(0))
   endif
   self%ms_n(o) = m
   ! 3: the update q = E + gamma R(the last stage's state): R^n when the step has one stage
   o = 3_I4P ; m = 0_I4P
   self%ms_c0(o) = 0._R_P
   call add_term(self, o, m, REF_FIXED, self%fp_e, 1._R_P)
   self%ms_na(o) = m
   if (self%nstages == 1_I4P) then
      call add_term(self, o, m, REF_STAGE, 1_I4P, c%b(0))
   else
      call add_term(self, o, m, REF_FIXED, fp_rhs_slot(self, self%nstages), c%b(0))
   endif
   self%ms_n(o) = m
   ! the start-up (a Butcher step), as in multistep_setup
   do kk=2, self%st_stages + 1_I4P
      o = self%ms_main + kk - 1_I4P
      self%ms_c0(o) = 1._R_P ; self%ms_na(o) = 0_I4P
      m = 0_I4P
      do l=1, min(kk - 1_I4P, self%st_stages)
         if (kk <= self%st_stages) then
            call add_term(self, o, m, REF_STAGE, l, st%a(kk,l))
         else
            call add_term(self, o, m, REF_STAGE, l, st%b(l))
         endif
      enddo
      self%ms_n(o) = m
   enddo
   allocate(slots(nt, self%ms_ops, self%hs_period))
   slots = 1_I4P
   do ph=0, self%hs_period - 1_I4P
      do o=1, self%ms_ops
         do m=1, self%ms_n(o)
            slots(m,o,ph+1) = ref_slot(self, self%ms_ref(m,o), ph)
         enddo
      enddo
   enddo
   call mem_assign(self%on_device, dst=self%ms_coef_d, src=self%ms_coef)
   call mem_assign(self%on_device, dst=self%ms_slot_d, src=slots)
   self%lf_imag = fixed_point_imag_axis_bound(c, cp, self%fp_m)
   self%lf_real = fixed_point_real_axis_bound(c, cp, self%fp_m)
   endsubroutine fixed_point_setup

   subroutine add_term(self, o, m, kind, idx, w)
   !< Term m + 1 of operation o of the multistep form, when its weight is not zero.
   class(stepper), intent(inout) :: self         !< Stepper.
   integer(I4P),   intent(in)    :: o, kind, idx !< Operation, reference kind and index.
   integer(I4P),   intent(inout) :: m            !< Terms so far.
   real(R_P),      intent(in)    :: w            !< Weight.

   if (w == 0._R_P) return
   m = m + 1_I4P
   self%ms_ref(m,o) = kind * REF_BASE + idx
   self%ms_coef(m,o) = w
   endsubroutine add_term

   pure function lcm(a, b) result(l)
   !< Least common multiple.
   integer(I4P), intent(in) :: a, b    !< Operands, > 0.
   integer(I4P)             :: l       !< lcm.
   integer(I4P)             :: x, y, t !< Euclid.

   x = a ; y = b
   do while (y /= 0_I4P)
      t = mod(x, y) ; x = y ; y = t
   enddo
   l = a / x * b
   endfunction lcm

   pure function fp_state_slot(self, k) result(slot)
   !< The register of the state of fixed-point stage k >= 2 (the two stage registers by turns).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   integer(I4P)               :: slot !< Slot.

   slot = self%fp_s(mod(k, 2_I4P) + 1_I4P)
   endfunction fp_state_slot

   pure function fp_rhs_slot(self, k) result(slot)
   !< The register of the residual of fixed-point stage k >= 2: the other stage register.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   integer(I4P)               :: slot !< Slot.

   slot = self%fp_s(mod(k + 1_I4P, 2_I4P) + 1_I4P)
   endfunction fp_rhs_slot

   pure function ref_slot(self, ref, phase) result(slot)
   !< The register slot a term reads at a phase of the rings: R(Y_1) and R^{n-j} in the residual ring (logical j at
   !< base_r + mod(j - phase, mr + 1)), U^{n-j} in the solution ring (base_s + mod(j - 1 - phase, ms)), R(Y_l), l >= 2,
   !< in slot l.
   class(stepper), intent(in) :: self  !< Stepper.
   integer(I4P),   intent(in) :: ref   !< Reference (REF_* codes).
   integer(I4P),   intent(in) :: phase !< Phase of the rings.
   integer(I4P)               :: slot  !< Slot.
   integer(I4P)               :: kind, idx !< Decoded reference.

   kind = ref / REF_BASE ; idx = mod(ref, REF_BASE)
   select case(kind)
   case(REF_STAGE)
      if (idx == 1_I4P) then
         slot = self%hs_base_r + modulo(-phase, self%hs_mr + 1_I4P)
      else
         slot = idx
      endif
   case(REF_RESIDUAL)
      slot = self%hs_base_r + modulo(idx - phase, self%hs_mr + 1_I4P)
   case(REF_FIXED)
      slot = idx
   case(REF_IMPLICIT) ! R^I_{n-j} in the implicit ring, turning with the explicit one
      slot = self%il_ri + modulo(idx - phase, self%hs_mr + 1_I4P)
   case default
      slot = self%hs_base_s + modulo(idx - 1_I4P - phase, self%hs_ms)
   endselect
   endfunction ref_slot

   subroutine euler_steps(self)
   !< The forward-Euler fraction of each stage and the SSP coefficient: from the scheme's Shu–Osher form, whatever the
   !< storage form (the stages are the same, in the same order); a splitting's flow k is an Euler step of fraction c_k
   !< on its partition (0 for a backward flow, c_k < 0).
   class(stepper), intent(inout) :: self !< Stepper.
   type(shu_osher_form)          :: so   !< Shu–Osher form of the scheme.

   self%ef = 0._R_P
   self%cssp = 0._R_P
   if (self%form == FORM_SPLITTING) then
      self%ef = max(self%sc%coefficient, 0._R_P)
   elseif (self%form == FORM_MULTISTEP) then ! a multistep step is not a sum of Euler steps of its residual; the
      allocate(self%st_ef(max(self%st_stages, 1_I4P)))  ! start-up's stages are those of its scheme
      self%st_ef = 0._R_P
      if (self%ms_ssp) call multistep_ssp(self, lmm(self%scheme))
      if (any(self%scheme == MSRK_SSP_SCHEMES)) call multistep_msrk_ssp(self)
      if (self%st_stages > 0_I4P) then
         so = shu_osher(self%st_scheme)
         if (so%stages == self%st_stages) self%st_ef(1:self%st_stages) = euler_step_fractions(so)
      endif
   elseif (self%form == FORM_LEAPFROG) then ! the start-up's stages (a leapfrog stage is no Euler step: 0)
      so = shu_osher(SCHEME_SSP_22)
      self%ef = euler_step_fractions(so)
   elseif (self%bt%downwind) then ! #16: C with F~ on the stages of negative weight; the fractions of its canonical
      self%cssp = downwind_ssp_coefficient(self%bt)    ! Shu-Osher form at r = C (beta = |K| (I + C|K|)^-1, alpha =
      if (self%cssp > 0._R_P) self%ef = merge(1._R_P / self%cssp, 0._R_P, & ! C beta): 1/C for every stage it uses
                                              any(self%bt%a /= 0._R_P, dim=1) .or. self%bt%b /= 0._R_P)
   elseif (.not. self%dk) then ! a DIRK's stage is no forward-Euler step: 0
      so = shu_osher(self%scheme)
      if (so%stages == self%nstages) then
         self%ef = euler_step_fractions(so)
         self%cssp = ssp_coefficient(so)
      endif
   endif
   endsubroutine euler_steps

   recursive subroutine destroy(self)
   !< Free what the stepper owns.
   class(stepper), intent(inout) :: self !< Stepper.

   call box_wait_all() ! no queue may still read what is freed (#15 D7)
   if (self%owned .and. associated(self%regs)) call mem_free(self%on_device, self%regs)
   if (associated(self%at_d)) call mem_free(self%on_device, self%at_d)
   if (associated(self%b_d)) call mem_free(self%on_device, self%b_d)
   if (associated(self%be_d)) call mem_free(self%on_device, self%be_d)
   if (associated(self%be2_d)) call mem_free(self%on_device, self%be2_d)
   if (associated(self%dense_d)) call mem_free(self%on_device, self%dense_d)
   if (associated(self%ix_c_d)) call mem_free(self%on_device, self%ix_c_d)
   if (associated(self%ix_s_d)) call mem_free(self%on_device, self%ix_s_d)
   if (associated(self%ix_b_d)) call mem_free(self%on_device, self%ix_b_d)
   if (associated(self%ix_bs_d)) call mem_free(self%on_device, self%ix_bs_d)
   if (associated(self%ix_eb_d)) call mem_free(self%on_device, self%ix_eb_d)
   if (associated(self%ix_ee_d)) call mem_free(self%on_device, self%ix_ee_d)
   if (associated(self%ix_es_d)) call mem_free(self%on_device, self%ix_es_d)
   if (associated(self%dense_s_d)) call mem_free(self%on_device, self%dense_s_d)
   if (associated(self%ix_s2_d)) call mem_free(self%on_device, self%ix_s2_d)
   if (associated(self%ab_c_d)) call mem_free(self%on_device, self%ab_c_d)
   if (associated(self%ab_s_d)) call mem_free(self%on_device, self%ab_s_d)
   nullify(self%ab_c_d, self%ab_s_d)
   if (associated(self%is_w_d)) call mem_free(self%on_device, self%is_w_d)
   if (associated(self%is_e_d)) call mem_free(self%on_device, self%is_e_d)
   nullify(self%is_w_d, self%is_e_d)
   self%so_fused = .false.
   if (associated(self%ix_bs2_d)) call mem_free(self%on_device, self%ix_bs2_d)
   if (associated(self%ix_es2_d)) call mem_free(self%on_device, self%ix_es2_d)
   nullify(self%ix_s2_d, self%ix_bs2_d, self%ix_es2_d) ; self%fs_odd = .false.
   nullify(self%ix_c_d, self%ix_s_d, self%ix_b_d, self%ix_bs_d, self%ix_eb_d, self%ix_ee_d, self%ix_es_d, self%dense_s_d)
   if (allocated(self%ix_row)) deallocate(self%ix_row, self%ix_n)
   self%ix_b = .false. ; self%ix_nb = 0_I4P ; self%ix_e = .false. ; self%ix_ne = 0_I4P
   if (associated(self%atol_d)) call mem_free(self%on_device, self%atol_d)
   if (associated(self%rtol_d)) call mem_free(self%on_device, self%rtol_d)
   if (allocated(self%tol_h)) deallocate(self%tol_h)
   if (associated(self%cons_d)) call mem_free(self%on_device, self%cons_d)
   if (allocated(self%cons_h)) deallocate(self%cons_h)
   if (associated(self%ms_coef_d)) call mem_free(self%on_device, self%ms_coef_d)
   if (associated(self%ms_slot_d)) call mem_free(self%on_device, self%ms_slot_d)
   nullify(self%regs, self%at_d, self%b_d, self%be_d, self%be2_d, self%dense_d, self%atol_d, self%rtol_d, &
           self%ms_coef_d, self%ms_slot_d, self%cons_d)
   if (allocated(self%ms_n)) deallocate(self%ms_n, self%ms_na, self%ms_c0, self%ms_ref, self%ms_coef, self%ms_c)
   if (allocated(self%st_c)) deallocate(self%st_c)
   if (allocated(self%st_ef)) deallocate(self%st_ef)
   self%ms_ops = 0_I4P ; self%ms_main = 0_I4P ; self%st_stages = 0_I4P
   if (allocated(self%hs_dts)) deallocate(self%hs_dts)
   self%ms_ssp = .false. ; self%ms_vss = .false. ; self%ms_k = 0_I4P ; self%ms_p = 0_I4P
   self%fp = .false. ; self%fp_m = 0_I4P ; self%fp_np = 0_I4P ; self%fp_b0 = 0._R_P ; self%fp_e = 0_I4P
   self%fp_s = 0_I4P
   self%dk = .false. ; self%dk_m = 0_I4P ; self%dk_e = 0_I4P ; self%dk_nv = 0_I4P
   if (allocated(self%dk_row)) deallocate(self%dk_row, self%dk_it)
   if (allocated(self%dk_a)) deallocate(self%dk_a)
   self%im = .false. ; self%nk = 0_I4P
   self%ls = .false. ; self%ls_r = 0_I4P
   if (associated(self%fi_w_d)) call mem_free(self%on_device, self%fi_w_d)
   self%fi_w_d => null() ; self%fi = .false. ; self%fi_it = 0_I4P ; self%fi_last = 0_I4P
   self%fi_m = 0_I4P ; self%fi_t = 0._R_P ; self%fi_ti = 0._R_P ; self%fi_gam = 0._R_P ; self%fi_alp = 0._R_P
   self%fi_bet = 0._R_P ; self%fi_dt = 0._R_P
   if (associated(self%ls_c_d)) call mem_free(self%on_device, self%ls_c_d)
   if (associated(self%ls_w_d)) call mem_free(self%on_device, self%ls_w_d)
   self%ls_c_d => null() ; self%ls_w_d => null()
   if (allocated(self%on_q)) deallocate(self%on_q)
   if (allocated(self%ef)) deallocate(self%ef)
   if (associated(self%starter)) then ! its registers are a section of these: not its own
      call self%starter%destroy
      deallocate(self%starter)
   endif
   self%starter => null()
   self%il = .false. ; self%il_solve = .false. ; self%il_ri = 0_I4P ; self%il_st = 0_I4P
   if (allocated(self%lssp_a)) deallocate(self%lssp_a)
   if (allocated(self%be_lo)) deallocate(self%be_lo)
   if (allocated(self%kcl_a)) deallocate(self%kcl_a)
   if (allocated(self%kcl_c)) deallocate(self%kcl_c)
   self%k3s = ketcheson_3s_form()
   self%rc = rkc_form()
   self%kcl_d = 0_I4P
   self%cssp = 0._R_P
   self%owned = .false. ; self%nstages = 0_I4P ; self%k_active = 0_I4P
   self%step_open = .false. ; self%fsal = .false. ; self%fsal_ready = .false. ; self%reuse1 = .false.
   self%rank = 5_I4P ; self%components = .true. ; self%masked_q = .false.
   self%lf = leapfrog_filter()
   self%lf_imag = 0._R_P ; self%lf_real = 0._R_P
   self%hs_ms = 0_I4P ; self%hs_mr = 0_I4P ; self%hs_need = 0_I4P ; self%hs_filled = 0_I4P ; self%hs_phase = 0_I4P
   self%hs_period = 1_I4P ; self%hs_base_r = 0_I4P ; self%hs_base_s = 0_I4P ; self%hs_dt = 0._R_P
   self%r2 = shu_osher_2r_form()
   endsubroutine destroy

   recursive subroutine begin_step_r5(self, bx, q, mask, mask_comp)
   !< Open a step: keep what the form needs of the solution at the start of the step.
   class(stepper), intent(inout)        :: self                 !< Stepper.
   type(box),      intent(in)           :: bx                   !< Box.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp            !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   self%reuse1 = .false.
   if (il_startup(self)) then ! an IMEX multistep start-up step: U^n into the solution ring, the pair takes the step
      if (self%hs_ms > 0_I4P) call selah_copy(bx, q, self%regs(:,:,:,:,:,ref_slot(self, REF_SOLUTION * REF_BASE + &
                                              self%hs_ms, self%hs_phase)), mask, mask_comp)
      call self%starter%begin_step_r5(bx, q, mask, mask_comp)
      self%step_open = .true. ; self%k_active = 0_I4P ; self%k_last = 0_I4P
      return
   endif
   if (self%form == FORM_BUTCHER) then
      if (self%step_open .and. self%k_last >= 1_I4P .and. first_row_explicit(self)) then ! begun again
         self%reuse1 = .true.                    ! (rejected): stage 1's residual is still R(q^n) (an explicit row)
      elseif (self%fsal_ready) then ! the last stage's residual of the accepted step is R(q^n) at t^n: its register
         self%fs_odd = .not. self%fs_odd ! becomes stage 1's, no copy (#15 2.3)
         self%reuse1 = .true.
      endif
   endif
   if (self%form == FORM_RKC) then
      if (self%step_open .and. self%k_last >= 1_I4P) then ! begun again (rejected): F(Y_0) = F(q^n) is still in place
         self%reuse1 = .true.
      elseif (self%fsal_ready) then ! the accepted step's F(Y_s) = F(q^n): its register becomes F(Y_0)'s, no copy
         self%rc_r0 = 5_I4P - self%rc_r0
         self%reuse1 = .true.
      endif
   endif
   self%fsal_ready = .false.
   self%dense_ready = .false.
   self%step_open = .true.
   select case(self%form)
   case(FORM_SHU_OSHER_2R, FORM_KETCHESON_2R) ! u^n (two-register) or q2 (Ketcheson) start as the solution; with
      if (.not. self%so_fused) call selah_copy(bx, q, self%regs(:,:,:,:,:,1), mask, mask_comp) ! fused_start, stage 1
   case(FORM_KCL_2R, FORM_KCL_3R) ! u^n kept for a rejected step and the estimate's relative tolerance
      call selah_copy(bx, q, self%regs(:,:,:,:,:,4), mask, mask_comp)
   case(FORM_KETCHESON_3S) ! S3 = u^n (S1 = q; S2 = 0, written by the first stage, which does not read it)
      call selah_copy(bx, q, self%regs(:,:,:,:,:,3), mask, mask_comp)
   case(FORM_RKC) ! Y_0 = u^n in every cell, unmasked: the inactive cells of every stage state take Y_0 (the solution)
      call selah_copy(bx, q, self%regs(:,:,:,:,:,1))
   case(FORM_LEAPFROG) ! the start-up's u^n, which is the history U^0 after it
      if (.not. history_ready(self)) call selah_copy(bx, q, self%regs(:,:,:,:,:,1), mask, mask_comp)
   case(FORM_LINEAR_SSP_2R) ! the combination starts as alpha_1 u(1), u(1) = q^n: one out-of-place pass (#15 2.1)
      call selah_scale_to(bx, self%lssp_a(1), q, self%regs(:,:,:,:,:,1), mask, mask_comp)
   case(FORM_FULLY_IMPLICIT) ! Z_i = 0, the first guess (#17): the stage states of the first window are q
      block
         integer(I4P) :: i !< Stage.
         do i=1, self%nstages
            call selah_scale_to(bx, 0._R_P, q, self%regs(:,:,:,:,:,i), mask, mask_comp)
         enddo
      endblock
      self%fi_it = 0_I4P
      self%fi_last = 0_I4P
      self%fi_dt = 0._R_P
   endselect
   self%k_active = 0_I4P
   self%k_last = 0_I4P
   endassociate
   endsubroutine begin_step_r5

   recursive subroutine begin_stage_r5(self, k, bx, dt, q, mask, mask_comp, decay)
   !< Open stage k: build its state (Butcher form, unless the stage's state is q; every other form keeps it in q).
   class(stepper), intent(inout)        :: self                 !< Stepper.
   integer(I4P),   intent(in)           :: k                    !< Stage.
   type(box),      intent(in)           :: bx                   !< Box.
   real(R_P),      intent(in)           :: dt                   !< Time step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp            !< Mask component.
   real(R_P),      intent(in), optional :: decay(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Decay rate.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%fi) error stop 'selah stepper: a fully implicit scheme has no stage window: begin_iteration (#17)'
   if (il_startup(self)) then
      if (present(decay)) error stop 'selah stepper: decay= is the explicit Runge–Kutta schemes'''
      call self%starter%begin_stage_r5(k, bx, dt, q, mask, mask_comp)
      self%k_active = k
      return
   endif
   if (present(decay) .and. self%dk) error stop 'selah stepper: decay= is the explicit Runge–Kutta schemes'''
   if (present(decay)) then
      call check_decay(self, present(mask))
      call fsal_identity(self, bx, mask, mask_comp)
      if (.not. self%on_q(k)) &
         call stage_state_exp_box(bx, k-1_I4P, dt, self%at_d(:,k), self%bt%c(k), q, self%regs(:,:,:,:,:,2:), decay, &
                                  self%regs(:,:,:,:,:,1))
   elseif ((self%form == FORM_BUTCHER .or. self%ls) .and. self%dk) then
      if (.not. self%on_q(k)) call dirk_stage_state(self, k, bx, dt, q, mask, mask_comp)
   elseif (self%form == FORM_BUTCHER .and. .not. self%on_q(k)) then
      if (self%fs_odd) then ! the FSAL parity odd: the row's list through the swapped registers (#15 2.3)
         call selah_stage_state(bx, self%ix_n(k), dt, self%ix_c_d(:,k), q, self%regs(:,:,:,:,:,2:), &
                                self%regs(:,:,:,:,:,1), mask, mask_comp, masked_q=self%masked_q, slot=self%ix_s2_d(:,k))
      elseif (listed_row(self, k)) then ! row k of A has a zero: its nonzero terms only (#15 2.2)
         call selah_stage_state(bx, self%ix_n(k), dt, self%ix_c_d(:,k), q, self%regs(:,:,:,:,:,2:), &
                                self%regs(:,:,:,:,:,1), mask, mask_comp, masked_q=self%masked_q, slot=self%ix_s_d(:,k))
      else
         call selah_stage_state(bx, k-1_I4P, dt, self%at_d(:,k), q, self%regs(:,:,:,:,:,2:), self%regs(:,:,:,:,:,1), &
                                mask, mask_comp, masked_q=self%masked_q)
      endif
   elseif (self%form == FORM_MULTISTEP) then
      if (history_ready(self)) then
         if (k == 1_I4P .and. self%hs_need > 0_I4P .and. dt /= self%hs_dt .and. .not. self%ms_vss) & ! ab-1: no history
            error stop 'selah stepper: the multistep step changed (dt): call restart_history() before such a step'
         if (k == 1_I4P .and. self%ms_ssp) call multistep_ssp_step(self, dt)
         if (self%fp .and. k == 2_I4P) then ! E, then the first iterate
            call multistep_stage(self, 1_I4P, bx, dt, q, mask, mask_comp, sout=self%fp_e)
            call multistep_stage(self, 2_I4P, bx, dt, q, mask, mask_comp, sout=fp_state_slot(self, k))
         elseif (self%fp .and. k > 2_I4P) then ! E + gamma R(Y_{k-1}), in place over R(Y_{k-1})
            call selah_lincomb(bx, 1._R_P, self%regs(:,:,:,:,:,self%fp_e), dt * self%fp_b0, &
                               self%regs(:,:,:,:,:,fp_state_slot(self, k)), mask, mask_comp)
         elseif (k > 1_I4P) then
            call multistep_stage(self, k - 1_I4P, bx, dt, q, mask, mask_comp)
         endif
      else ! a start-up step
         if (self%st_stages == 0_I4P) &
            error stop 'selah stepper: no built-in start-up for this scheme: write the history, then resume_history(dt)'
         if (k == 1_I4P .and. self%hs_filled > 0_I4P .and. dt /= self%hs_dt .and. .not. self%ms_vss) &
            error stop 'selah stepper: the multistep step changed (dt) during the start-up: call restart_history()'
         if (k > 1_I4P) call multistep_stage(self, self%ms_main + k - 1_I4P, bx, dt, q, mask, mask_comp)
      endif
   endif
   self%k_active = k
   endassociate
   endsubroutine begin_stage_r5

   recursive subroutine end_stage_r5(self, k, bx, dt, q, mask, mask_comp)
   !< Close stage k, its residual written into rhs_register(): the forms that advance q in place do it here.
   class(stepper), intent(inout)        :: self                 !< Stepper.
   integer(I4P),   intent(in)           :: k                    !< Stage.
   type(box),      intent(in)           :: bx                   !< Box.
   real(R_P),      intent(in)           :: dt                   !< Time step.
   real(R_P),      intent(inout)        :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp            !< Mask component.
   integer(I4P)                         :: p                    !< Partition.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%fi) error stop 'selah stepper: a fully implicit scheme has no stage window: end_iteration (#17)'
   if (il_startup(self)) then ! the pair's stage; after stage 1, R^E(U^n) and R^I(U^n) into the rings' heads
      call self%starter%end_stage_r5(k, bx, dt, q, mask, mask_comp)
      if (k == 1_I4P) then
         call selah_copy(bx, self%regs(:,:,:,:,:,kslot_e(self%starter, row_of(self%starter, 1_I4P)) + self%il_st - 1_I4P), &
                         self%regs(:,:,:,:,:,ref_slot(self, REF_STAGE * REF_BASE + 1_I4P, self%hs_phase)), mask, mask_comp)
         if (self%il_ri > 0_I4P) &
            call selah_copy(bx, self%regs(:,:,:,:,:,kslot_i(self%starter, row_of(self%starter, 1_I4P)) + self%il_st-1_I4P), &
                            self%regs(:,:,:,:,:,ref_slot(self, REF_IMPLICIT * REF_BASE, self%hs_phase)), mask, mask_comp)
      endif
      self%k_active = 0_I4P ; self%k_last = k
      return
   endif
   associate(r1=>self%regs(:,:,:,:,:,1))
   select case(self%form)
   case(FORM_BUTCHER) ! a DIRK's stage solved by the caller: K_i = (Y_i - E_i) / (dt a_ii), no residual (D2 of #13)
      if (self%dk) then
         if (self%dk_it(k) == -1_I4P) call dirk_recover(self, self%dk_row(k), bx, dt, mask, mask_comp)
      endif
   case(FORM_IMEX_LOW_STORAGE) ! K^I_i recovered as in the Butcher form; at a row's end q = q + dt b_i (K^E_i + K^I_i)
      if (self%dk_it(k) == -1_I4P) call dirk_recover(self, self%dk_row(k), bx, dt, mask, mask_comp)
      if (self%dk_it(k) <= 0_I4P .or. self%dk_it(k) == self%dk_m) &
         call selah_step_update(bx, 2_I4P, dt, self%ls_w_d(:,self%dk_row(k)), &
                                self%regs(:,:,:,:,:,kslot_e(self, self%dk_row(k)):), q, mask=mask, mask_comp=mask_comp)
   case(FORM_SHU_OSHER_2R) ! q = a_k u^n + b_k q + dt c_k R [, and the error accumulator E = E + dt (b_k - b_hat_k) R]
      if (self%so_fused .and. k == 1_I4P .and. allocated(self%be_lo)) then ! u^n = q stored in the same pass (#15 2.5)
         call shu_osher_2r_start_err_box(bx, dt, self%r2%a(k), self%r2%b(k), self%r2%c(k), self%be_lo(k), r1, &
                                         self%regs(:,:,:,:,:,2), q, self%regs(:,:,:,:,:,3), mask, mask_comp)
      elseif (self%so_fused .and. k == 1_I4P) then
         call shu_osher_2r_start_box(bx, dt, self%r2%a(k), self%r2%b(k), self%r2%c(k), r1, self%regs(:,:,:,:,:,2), q, &
                                     mask, mask_comp)
      elseif (allocated(self%be_lo)) then
         call selah_shu_osher_2r_stage_err(bx, dt, self%r2%a(k), self%r2%b(k), self%r2%c(k), self%be_lo(k), &
                                           k == 1_I4P, r1, self%regs(:,:,:,:,:,2), q, self%regs(:,:,:,:,:,3), mask, &
                                           mask_comp)
      else
         call selah_shu_osher_2r_stage(bx, dt, self%r2%a(k), self%r2%b(k), self%r2%c(k), r1, self%regs(:,:,:,:,:,2), &
                                       q, mask, mask_comp)
      endif
   case(FORM_KETCHESON_3S) ! S2 = S2 + delta_k q; q = g1 q + g2 S2 + g3 S3 + dt beta_k R (E = E + dt (b_k - b_hat_k) R)
      if (allocated(self%be_lo)) then
         call selah_ketcheson_3s_stage(bx, dt, self%k3s%g1(k), self%k3s%g2(k), self%k3s%g3(k), self%k3s%beta(k), &
                                       self%k3s%delta(k), self%be_lo(k), k == 1_I4P, self%regs(:,:,:,:,:,2), r1, &
                                       self%regs(:,:,:,:,:,3), q, e=self%regs(:,:,:,:,:,4), mask=mask, mask_comp=mask_comp)
      else
         call selah_ketcheson_3s_stage(bx, dt, self%k3s%g1(k), self%k3s%g2(k), self%k3s%g3(k), self%k3s%beta(k), &
                                       self%k3s%delta(k), 0._R_P, k == 1_I4P, self%regs(:,:,:,:,:,2), r1, &
                                       self%regs(:,:,:,:,:,3), q, mask=mask, mask_comp=mask_comp)
      endif
   case(FORM_KCL_2R) ! X = q + dt a_{k+1,k} R; q = q + dt b_k R; E = E + dt (b_k - b_hat_k) R
      call selah_kcl_stage(bx, dt, self%kcl_a(k), 0._R_P, self%bt%b(k), self%be_lo(k), k == 1_I4P, &
                           self%regs(:,:,:,:,:,2), r1, q, e=self%regs(:,:,:,:,:,3), mask=mask, mask_comp=mask_comp)
   case(FORM_KCL_3R) ! as 2R, with X = q + dt a_{k+1,k} R + T and T = dt (a_{k+2,k} - b_k) R
      call selah_kcl_stage(bx, dt, self%kcl_a(k), self%kcl_c(k), self%bt%b(k), self%be_lo(k), k == 1_I4P, &
                           self%regs(:,:,:,:,:,2), r1, q, t=self%regs(:,:,:,:,:,5), e=self%regs(:,:,:,:,:,3), &
                           mask=mask, mask_comp=mask_comp)
   case(FORM_RKC) ! Y_k from Y_0, Y_{k-1}, Y_{k-2}, F(Y_{k-1}) and F(Y_0); Y_s into q (stage s + 1: F(Y_s) only)
      if (k <= self%nstages) call rkc_end_stage(self, k, bx, dt, q, mask, mask_comp)
   case(FORM_WILLIAMSON_2N) ! dQ = A_k dQ + dt R; q = q + B_k dQ
      call selah_williamson_2n_stage(bx, dt, self%w2n%a(k), self%w2n%b(k), self%regs(:,:,:,:,:,2), r1, q, mask, mask_comp)
   case(FORM_KETCHESON_2R) ! Ketcheson (2008): Euler steps of dt/6, the mid-step combination, the last stage
      if (self%k2_n > 0_I4P) then ! SSPRK(n^2,3) (Pseudocode 2): Euler steps of dt/r; q2 = q after stage m; at stage
         if (k == self%k2_kc) then ! kc, q = (n q2 + (n - 1) (q + dt R/r))/(2n - 1)
            call selah_shu_osher_2r_stage(bx, dt, real(self%k2_n, R_P) / real(2_I4P * self%k2_n - 1_I4P, R_P), &
                                          real(self%k2_n - 1_I4P, R_P) / real(2_I4P * self%k2_n - 1_I4P, R_P), &
                                          real(self%k2_n - 1_I4P, R_P) / (real(2_I4P * self%k2_n - 1_I4P, R_P) * &
                                          self%k2_r), r1, self%regs(:,:,:,:,:,2), q, mask, mask_comp)
         else
            call selah_axpy(bx, dt / self%k2_r, self%regs(:,:,:,:,:,2), q, mask, mask_comp)
            if (k == self%k2_m) call selah_copy(bx, q, r1, mask, mask_comp)
         endif
      else
      if (k < 10_I4P) call selah_axpy(bx, dt/6._R_P, self%regs(:,:,:,:,:,2), q, mask, mask_comp)
      if (k == 5_I4P) then ! q2 = (u^n + 9 q1)/25; q1 = 15 q2 - 5 q1
         call selah_lincomb(bx, 9._R_P/25._R_P, q, 1._R_P/25._R_P, r1, mask, mask_comp)
         call selah_lincomb(bx, 15._R_P, r1, -5._R_P, q, mask, mask_comp)
      endif
      if (k == 10_I4P) & ! u^{n+1} = q2 + 3/5 q1 + dt/10 F(q1)
         call selah_shu_osher_2r_stage(bx, dt, 1._R_P, 3._R_P/5._R_P, 1._R_P/10._R_P, r1, self%regs(:,:,:,:,:,2), q, &
                                       mask, mask_comp)
      endif
   case(FORM_LINEAR_SSP_2R) ! q = q + theta dt R: u(k+1); the combination takes it (not u(s): its weight takes the
      call selah_axpy(bx, self%lssp_theta * dt, self%regs(:,:,:,:,:,2), q, mask, mask_comp) ! last Euler step's result)
      if (k < self%nstages - 1_I4P) call selah_axpy(bx, self%lssp_a(k+1), q, r1, mask, mask_comp)
      if (k == self%nstages) call selah_lincomb(bx, 1._R_P, r1, self%lssp_a(k), q, mask, mask_comp) ! q = comb + alpha_s q
   case(FORM_SPLITTING) ! the components of the flow's partition advance by c_k dt R
      p = self%sc%partition(k)
      call selah_axpy(box_components(bx, self%part(1,p), self%part(2,p)), self%sc%coefficient(k) * dt, r1, q, &
                      mask, mask_comp)
   case(FORM_LEAPFROG)
      if (history_ready(self)) then ! q^{n+1} = h + 2 dt R, filtered; h = the filtered q^n
         if (dt /= self%hs_dt) &
            error stop 'selah stepper: the leapfrog step changed (dt): call restart_history() before such a step'
         call selah_leapfrog_step(bx, dt, self%lf%nu, self%lf%alpha, r1, self%regs(:,:,:,:,:,2), q, mask, mask_comp)
      else ! the start-up: ssp-22, two-register form
         call selah_shu_osher_2r_stage(bx, dt, self%r2%a(k), self%r2%b(k), self%r2%c(k), r1, self%regs(:,:,:,:,:,2), &
                                       q, mask, mask_comp)
      endif
   endselect
   endassociate
   self%k_active = 0_I4P
   self%k_last = k
   endassociate
   endsubroutine end_stage_r5

   recursive subroutine finish_step_r5(self, bx, dt, q, dq, mask, mask_comp, decay)
   !< Close the step: the Butcher form advances q now (with the step residual dq if asked); the others already have.
   class(stepper), intent(inout)           :: self               !< Stepper.
   type(box),      intent(in)              :: bx                 !< Box.
   real(R_P),      intent(in)              :: dt                 !< Time step.
   real(R_P),      intent(inout)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):)  !< Solution.
   real(R_P),      intent(inout), optional :: dq(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Step residual.
   real(R_P),      intent(in),    optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in),    optional :: mask_comp          !< Mask component.
   real(R_P),      intent(in),    optional :: decay(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Decay rate.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%fi) then ! q + sum_i d_i Z_i, after the caller's last window (#17)
      if (present(dq) .or. present(decay)) error stop 'selah stepper: dq= and decay= are not the fully implicit form''s'
      if (self%fi_it /= 0_I4P) error stop 'selah stepper: finish_step inside an open iteration window (end_iteration)'
      if (self%fi_last == 0_I4P) error stop 'selah stepper: finish_step before any iteration window (begin_iteration)'
      if (self%fi_dt > 0._R_P .and. dt /= self%fi_dt) &
         error stop 'selah stepper: finish_step''s dt is not the dt of the step''s solve_iteration'
      call selah_step_update(bx, self%nstages, 1._R_P, self%fi_w_d, self%regs(:,:,:,:,:,1:), q, mask=mask, &
                             mask_comp=mask_comp)
      self%fi_last = 0_I4P
   elseif (present(decay)) then
      call check_decay(self, present(mask))
      if (present(dq)) error stop 'selah stepper: the step residual dq is not computed with decay'
      call fsal_identity(self, bx, mask, mask_comp)
      call step_update_exp_box(bx, self%nstages, dt, self%b_d, self%regs(:,:,:,:,:,2:), decay, q)
   elseif (self%form == FORM_BUTCHER) then
      if (self%fs_odd) then ! the FSAL parity odd (#15 2.3)
         call selah_step_update(bx, self%ix_nb, dt, self%ix_b_d, self%regs(:,:,:,:,:,2:), q, dq, mask, mask_comp, &
                                slot=self%ix_bs2_d)
      elseif (self%ix_b) then ! b has a zero: its nonzero terms only (#15 2.2)
         call selah_step_update(bx, self%ix_nb, dt, self%ix_b_d, self%regs(:,:,:,:,:,2:), q, dq, mask, mask_comp, &
                                slot=self%ix_bs_d)
      else
         call selah_step_update(bx, self%nk, dt, self%b_d, self%regs(:,:,:,:,:,2:), q, dq, mask, mask_comp)
      endif
      self%fsal_ready = self%fsal .and. self%k_last == self%nstages
   elseif (self%form == FORM_RKC) then
      if (present(dq)) error stop 'selah stepper: the step residual dq is computed by the Butcher form only'
      self%fsal_ready = self%fsal .and. self%k_last == self%nstages + 1_I4P ! F(Y_s) evaluated at stage s + 1
   elseif (present(dq)) then
      error stop 'selah stepper: the step residual dq is computed by the Butcher form only'
   endif
   if (il_startup(self)) then ! the pair's update; the rings turn, as after a start-up step of the explicit schemes
      if (present(dq) .or. present(decay)) error stop 'selah stepper: dq= and decay= are the Butcher form''s'
      call self%starter%finish_step_r5(bx, dt, q, mask=mask, mask_comp=mask_comp)
      self%hs_phase = mod(self%hs_phase + 1_I4P, self%hs_period)
   elseif (self%form == FORM_MULTISTEP) then ! U^{n+1}, U^n into the solution ring; the rings turn by one
      if (history_ready(self)) then
         if (self%fp .and. self%nstages == 1_I4P) & ! one stage: E not made yet
            call multistep_stage(self, 1_I4P, bx, dt, q, mask, mask_comp, sout=self%fp_e)
         call multistep_op(self, self%ms_main, bx, dt, q, mask, mask_comp)
      else
         call multistep_op(self, self%ms_ops, bx, dt, q, mask, mask_comp)
      endif
      self%hs_phase = mod(self%hs_phase + 1_I4P, self%hs_period)
   endif
   if (self%form == FORM_LEAPFROG .or. self%form == FORM_MULTISTEP) then ! one more step of history
      if (.not. history_ready(self)) self%hs_filled = self%hs_filled + 1_I4P
      self%hs_dt = dt
      if (allocated(self%hs_dts)) then
         self%hs_dts(2:) = self%hs_dts(:size(self%hs_dts)-1)
         self%hs_dts(1) = dt
      endif
   endif
   self%step_open = .false.
   self%reuse1 = .false.
   ! the residuals are kept until begin_step: the Butcher form's stages, the multistep form's history
   self%dense_ready = (self%form == FORM_BUTCHER .or. self%form == FORM_MULTISTEP) .and. .not. present(decay)
   endassociate
   endsubroutine finish_step_r5

   subroutine dense_output_r5(self, theta, bx, dt, q, u, mask, mask_comp)
   !< The state at t^n + theta dt of the step just finished, from its continuous extension: u = q^{n+1} + dt sum_i
   !< (b_i(theta) - b_i) R_i (q is q^{n+1}; the residuals R_i are still in their registers until the next begin_step),
   !< so u = q^{n+1} at theta = 1 and u = q^n to rounding at theta = 0. One pass of the stage-state kernel, no register
   !< of its own; theta in [0, 1] (a theta within 64 eps past an end is that end). Butcher form, a scheme with b_dense
   !< (dopri-54), after finish_step without decay=.
   !< In the multistep form, ab-k's interpolant of its residual history (once the history is ready, at a fixed step):
   !< u = q^{n+1} + dt sum_j (beta_j(theta) - beta_j(1)) R^{n-j}, beta_j(theta) the integral from 0 to theta of the
   !< Lagrange polynomial of the node -j over the nodes 0, -1, .., -(k-1) (units of dt): of order k.
   class(stepper), intent(inout)        :: self  !< Stepper.
   real(R_P),      intent(in)           :: theta !< Fraction of the step.
   type(box),      intent(in)           :: bx    !< Box.
   real(R_P),      intent(in)           :: dt    !< The step just taken.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution, q^{n+1}.
   real(R_P),      intent(inout)        :: u(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Output state.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   real(R_P), allocatable               :: w(:)  !< b(theta) - b.
   integer(I4P), allocatable            :: sl(:) !< ab-k: the ring slots of the residual levels (#15 2.4).
   integer(I4P)                         :: j, k  !< Counter, steps.
   real(R_P)                            :: th    !< theta, clamped to [0, 1].

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (.not. self%dense_ready) error stop 'selah stepper: dense_output comes after finish_step (no decay=)'
   if (theta < -THETA_SLACK .or. theta > 1._R_P + THETA_SLACK) &
      error stop 'selah stepper: dense_output needs 0 <= theta <= 1'
   th = min(max(theta, 0._R_P), 1._R_P) ! a caller's (t_out - t)/dt may round past an end
   if (self%form == FORM_MULTISTEP) then
      k = ab_steps(self%scheme)
      if (k < 1_I4P) error stop 'selah stepper: dense_output in the multistep form is ab-k''s'
      if (.not. history_ready(self)) error stop 'selah stepper: dense_output needs the history of ab-k (after its start-up)'
      if (self%hs_mr + 1_I4P /= k) error stop 'selah stepper: dense_output: ab-k keeps k residual slots'
      w = ab_output_weights(k, th) - ab_output_weights(k, 1._R_P)
      ! u = q + sum_j dt w_j R^{n+1-j}, term by term in one pass (#15 2.4, D2 = A: the copy and k axpy it replaces);
      ! R^{n+1-j} is logical j of the residual ring, the oldest (j = k) in the head slot until the next stage 1
      if (.not. associated(self%ab_s_d)) then ! the slots of every phase of the rings, resident: one upload per call
         call mem_alloc(self%on_device, fptr_dev=self%ab_c_d, ubounds=[k], ierr=j) ! (the weights) instead of two
         if (j /= 0_I4P) error stop 'selah stepper: dense_output could not allocate its coefficients'
         allocate(sl(k * self%hs_period)) ! a loop, not an implied-do constructor of run-time length (nvfortran 26.9
         do j=1, k * self%hs_period       ! ICEs on those)
            sl(j) = ref_slot(self, REF_RESIDUAL * REF_BASE + 1_I4P + mod(j - 1_I4P, k), (j - 1_I4P) / k)
         enddo
         call mem_assign(self%on_device, dst=self%ab_s_d, src=sl)
      endif
      w = dt * w
      call box_wait(bx) ! the queue may still read the buffer (#15 D7)
      call mem_copy(self%on_device, dst=self%ab_c_d, src=w)
      call axpy_chain_box(bx, k, self%ab_c_d, self%ab_s_d(k*self%hs_phase+1:), self%regs, q, u, mask, mask_comp)
      return
   endif
   if (.not. allocated(self%bt%b_dense)) error stop 'selah stepper: dense_output needs a continuous extension (b_dense)'
   w = dense_weights(self%bt, th) - self%bt%b
   call output_sum(self, w, bx, dt, q, u, mask, mask_comp)
   endassociate
   endsubroutine dense_output_r5

   pure function ab_output_weights(k, theta) result(beta)
   !< beta_j(theta), j = 1..k: the integral from 0 to theta of the Lagrange polynomial of the node -(j-1) over the nodes
   !< 0, -1, .., -(k-1) (units of the step): ab-k's interpolant u(theta) = U^n + dt sum_j beta_j(theta) R^{n-j+1}.
   integer(I4P), intent(in) :: k        !< Steps.
   real(R_P),    intent(in) :: theta    !< Fraction of the step.
   real(R_P)                :: beta(k)  !< Weights.
   real(R_P)                :: pc(k)    !< Coefficients of the Lagrange polynomial, pc(i) of s^(i-1).
   integer(I4P)             :: j, m, i  !< Counters.

   do j=1, k
      pc = 0._R_P ; pc(1) = 1._R_P
      do m=1, k
         if (m == j) cycle
         ! times (s - x_m) / (x_j - x_m), x_m = -(m-1)
         do i=k, 2, -1
            pc(i) = (pc(i-1) + pc(i) * real(m - 1, R_P)) / real(m - j, R_P)
         enddo
         pc(1) = pc(1) * real(m - 1, R_P) / real(m - j, R_P)
      enddo
      beta(j) = sum([(pc(i) * theta**i / real(i, R_P), i=1, k)])
   enddo
   endfunction ab_output_weights

   subroutine hermite_output_r5(self, theta, bx, dt, q, u, r_end, mask, mask_comp)
   !< The cubic Hermite interpolant of the step just finished at t^n + theta dt, for any scheme of the Butcher form:
   !< from q^{n+1} (q), q^n = q^{n+1} - dt sum_i b_i R_i, the residual at t^n (stage 1's: c_1 = 0) and the one at
   !< t^{n+1}: the last stage's for a first-same-as-last scheme, otherwise r_end, the caller's F(t^{n+1}, q^{n+1}).
   !< u = q^{n+1} + dt (sum_i (-h00 b_i) R_i + h10 R_1 + h11 R_end), h00 = 2 theta^3 - 3 theta^2 + 1, h10 = theta^3 -
   !< 2 theta^2 + theta, h11 = theta^3 - theta^2. Of order 3 (its local error order 4). Butcher form, after finish_step.
   class(stepper), intent(inout)        :: self  !< Stepper.
   real(R_P),      intent(in)           :: theta !< Fraction of the step.
   type(box),      intent(in)           :: bx    !< Box.
   real(R_P),      intent(in)           :: dt    !< The step just taken.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution, q^{n+1}.
   real(R_P),      intent(inout)        :: u(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Output state.
   real(R_P),      intent(in), optional :: r_end(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< F at t^{n+1}.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   real(R_P), allocatable               :: w(:)  !< The weights of the residual registers.
   real(R_P)                            :: h00, h10, h11 !< Hermite's basis at theta.
   real(R_P)                            :: th    !< theta, clamped to [0, 1].
   logical                              :: fsal  !< The last stage is at t^{n+1}, q^{n+1}.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%form /= FORM_BUTCHER .or. .not. self%dense_ready) &
      error stop 'selah stepper: hermite_output comes after finish_step, Butcher form (no decay=)'
   if (theta < -THETA_SLACK .or. theta > 1._R_P + THETA_SLACK) &
      error stop 'selah stepper: hermite_output needs 0 <= theta <= 1'
   if (self%im) error stop 'selah stepper: hermite_output is not an IMEX pair''s (two residuals per stage)'
   if (self%dk .and. .not. first_row_explicit(self)) & ! stage 1's register holds K_1 = R(Y_1), not R(q^n)
      error stop 'selah stepper: hermite_output needs R(q^n) in stage 1: a DIRK with an explicit first row (ESDIRK)'
   th = min(max(theta, 0._R_P), 1._R_P) ! a caller's (t_out - t)/dt may round past an end
   fsal = self%first_same_as_last()
   if (.not. fsal .and. .not. present(r_end)) &
      error stop 'selah stepper: hermite_output needs r_end = F(t^{n+1}, q^{n+1}) (the scheme is not first-same-as-last)'
   h00 = (2._R_P * th - 3._R_P) * th**2 + 1._R_P
   h10 = ((th - 2._R_P) * th + 1._R_P) * th
   h11 = (th - 1._R_P) * th**2
   w = -h00 * self%bt%b
   w(1) = w(1) + h10
   if (fsal) w(self%nstages) = w(self%nstages) + h11
   call output_sum(self, w, bx, dt, q, u, mask, mask_comp)
   if (.not. fsal) call selah_axpy(bx, dt * h11, r_end, u, mask, mask_comp)
   endassociate
   endsubroutine hermite_output_r5

   subroutine hermite_output_x(self, theta, bx, dt, ubq, q, u, r_end, ubm, mask, mask_comp)
   !< hermite_output through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self   !< Stepper.
   real(R_P),      intent(in)           :: theta  !< Fraction of the step.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: dt     !< The step just taken.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q, u and r_end.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(inout)        :: u(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Output state.
   real(R_P),      intent(in), optional :: r_end(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                                 bx%lb(5):ubq(5)) !< F at t^{n+1}.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%hermite_output_r5(theta, bx, dt, q, u, r_end, mask, mask_comp)
   endassociate
   endsubroutine hermite_output_x

   subroutine dense_output_x(self, theta, bx, dt, ubq, q, u, ubm, mask, mask_comp)
   !< dense_output through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self   !< Stepper.
   real(R_P),      intent(in)           :: theta  !< Fraction of the step.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: dt     !< The step just taken.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q and u.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(inout)        :: u(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Output state.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%dense_output_r5(theta, bx, dt, q, u, mask, mask_comp)
   endassociate
   endsubroutine dense_output_x

   subroutine multistep_op(self, o, bx, dt, q, mask, mask_comp)
   !< Operation o of the multistep form at the current phase, an update (o = ms_main, the scheme's; o = ms_ops, the
   !< start-up's): into q, U^n saved into the solution ring's oldest slot.
   class(stepper), intent(inout)        :: self      !< Stepper.
   integer(I4P),   intent(in)           :: o         !< Operation.
   type(box),      intent(in)           :: bx        !< Box.
   real(R_P),      intent(in)           :: dt        !< Time step.
   real(R_P),      intent(inout)        :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   integer(I4P)                         :: ws        !< The slot that takes U^n.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   ws = 0_I4P
   if (self%hs_ms > 0_I4P) ws = ref_slot(self, REF_SOLUTION * REF_BASE + self%hs_ms, self%hs_phase)
   call selah_history(bx, self%ms_n(o), self%ms_na(o), self%ms_c0(o), self%ms_coef_d(:,o), &
                      self%ms_slot_d(:,o,self%hs_phase+1), dt, self%regs, q, ws, mask, mask_comp)
   endassociate
   endsubroutine multistep_op

   subroutine multistep_stage(self, o, bx, dt, q, mask, mask_comp, sout)
   !< Operation o of the multistep form at the current phase, into a register: the stage-state register (slot 1) by
   !< default.
   class(stepper), intent(inout)        :: self      !< Stepper.
   integer(I4P),   intent(in)           :: o         !< Operation.
   type(box),      intent(in)           :: bx        !< Box.
   real(R_P),      intent(in)           :: dt        !< Time step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   integer(I4P),   intent(in), optional :: sout      !< The register written (default 1).
   integer(I4P)                         :: so        !< The register written.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   so = 1_I4P
   if (present(sout)) so = sout
   call selah_history_stage(bx, self%ms_n(o), self%ms_na(o), self%ms_c0(o), self%ms_coef_d(:,o), &
                            self%ms_slot_d(:,o,self%hs_phase+1), dt, self%regs, q, so, mask, mask_comp)
   endassociate
   endsubroutine multistep_stage

   subroutine multistep_ssp(self, c)
   !< The SSP coefficient and the stage's forward-Euler fraction of an SSP linear multistep scheme with coefficients c:
   !< C = min a_j / b_j (lmm_ssp_coefficient), and b_1 / a_1, the step R^n enters (0 when C = 0).
   class(stepper),         intent(inout) :: self !< Stepper.
   type(lmm_coefficients), intent(in)    :: c    !< Coefficients.

   self%cssp = lmm_ssp_coefficient(c)
   self%ef(1) = 0._R_P
   if (self%cssp > 0._R_P) self%ef(1) = c%b(1) / c%a(1)
   endsubroutine multistep_ssp

   subroutine multistep_msrk_ssp(self)
   !< The SSP coefficient of a multistep-multistage SSP scheme (msrk_coefficients%ssp: Spijker's criterion on the
   !< scheme as a general linear method, notes/foodie-port-check.py); its stages' forward-Euler fractions are not
   !< given (0).
   class(stepper), intent(inout) :: self !< Stepper.
   type(msrk_coefficients)       :: m    !< Coefficients.

   m = msrk(self%scheme)
   self%cssp = m%ssp
   endsubroutine multistep_msrk_ssp

   subroutine multistep_ssp_step(self, dt)
   !< The coefficients of an SSP linear multistep step of dt (lmm_ssp_vss at omega = sum_j dt_{n-j} / dt, the ratios
   !< summed newest first), into the update's weights; the device copy refreshed only when they changed (a varying
   !< step). A fixed-step scheme has omega = k - 1 exactly: its weights never change.
   class(stepper), intent(inout) :: self  !< Stepper.
   real(R_P),      intent(in)    :: dt    !< Time step.
   type(lmm_coefficients)        :: c     !< Coefficients.
   real(R_P)                     :: omega !< Sum of the step ratios.
   real(R_P)                     :: w     !< A weight.
   integer(I4P)                  :: j, m, kind, idx !< Level, term, decoded reference.
   logical                       :: changed !< A weight changed.

   omega = 0._R_P
   do j=1, self%ms_k - 1_I4P
      omega = omega + self%hs_dts(j) / dt
   enddo
   c = lmm_ssp_vss(self%ms_k, self%ms_p, omega)
   changed = self%ms_c0(self%ms_main) /= c%a(1)
   self%ms_c0(self%ms_main) = c%a(1)
   do m=1, self%ms_n(self%ms_main)
      kind = self%ms_ref(m,self%ms_main) / REF_BASE ; idx = mod(self%ms_ref(m,self%ms_main), REF_BASE)
      select case(kind)
      case(REF_SOLUTION)
         w = c%a(idx+1)
      case(REF_RESIDUAL)
         w = c%b(idx+1)
      case default
         w = c%b(1)
      endselect
      changed = changed .or. self%ms_coef(m,self%ms_main) /= w
      self%ms_coef(m,self%ms_main) = w
   enddo
   call box_wait_all() ! the queue may still read the buffer (#15 D7)
   if (changed) call mem_copy(self%on_device, dst=self%ms_coef_d, src=self%ms_coef)
   call multistep_ssp(self, c)
   endsubroutine multistep_ssp_step

   pure function il_startup(self) result(yes)
   !< An IMEX multistep scheme's start-up step: the inner pair drives it (#14 2.6).
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< A start-up step of an IMEX multistep scheme.

   yes = .false.
   if (.not. self%il) return
   if (.not. associated(self%starter)) return
   yes = .not. history_ready(self)
   endfunction il_startup

   pure function history_ready(self) result(yes)
   !< The history holds every level the scheme's own step needs.
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< Ready.

   yes = self%hs_filled >= self%hs_need
   endfunction history_ready

   subroutine step_error_r5(self, bx, dt, q, atol, rtol, emax, esum, ncells, mask, mask_comp, second)
   !< The error estimate of an embedded pair, after the last end_stage and before finish_step: at each cell of the box
   !< e = dt sum_k (b_k - b_hat_k) R_k, scaled by atol + rtol max(|q^n|, |q^{n+1}|) (q^{n+1} computed, not written),
   !< reduced to its largest magnitude emax and its sum of squares esum over the ncells cells visited (the active ones
   !< with a mask). Nothing is written. The caller reduces the three over its boxes and ranks (a max, two sums), forms
   !< its norm (emax, or sqrt(esum / ncells)), and either calls finish_step (accepted) or starts the step again with a
   !< smaller dt (rejected: q is still q^n); embedded_step_size gives FOODIE's rule. Butcher form, a scheme with b_hat.
   !< With second=.true., the same of the second estimate, b - b_hat2, of a pair that has two (dopri-853, bs-54).
   class(stepper), intent(in)           :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: dt     !< Time step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution (q^n).
   real(R_P),      intent(in)           :: atol   !< Absolute tolerance.
   real(R_P),      intent(in)           :: rtol   !< Relative tolerance.
   real(R_P),      intent(out)          :: emax   !< Largest scaled error.
   real(R_P),      intent(out)          :: esum   !< Sum of the squared scaled errors.
   integer(I8P),   intent(out)          :: ncells !< Cells visited.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   logical,        intent(in), optional :: second !< The second estimate (b - b_hat2).
   integer(I4P)                         :: e      !< Estimate (#15 2.2).

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call check_step_error(self, second)
   if (self%form == FORM_SHU_OSHER_2R) then ! q is q^{n+1} already, u^n in register 1, the estimate in register 3
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,3), self%regs(:,:,:,:,:,1), q, atol, rtol, emax, esum, ncells, &
                                mask, mask_comp)
   elseif (self%kcl_d > 0_I4P) then ! the KCL forms: the estimate in register 3, u^n in register 4
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,3), self%regs(:,:,:,:,:,4), q, atol, rtol, emax, esum, ncells, &
                                mask, mask_comp)
   elseif (self%form == FORM_KETCHESON_3S) then ! 3S*: the estimate in register 4, u^n in register 3
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,4), self%regs(:,:,:,:,:,3), q, atol, rtol, emax, esum, ncells, &
                                mask, mask_comp)
   elseif (self%form == FORM_RKC) then ! the RKC2 estimate into register 4, then as the low-storage forms
      call rkc_estimate(self, bx, dt, q, mask, mask_comp)
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,4), self%regs(:,:,:,:,:,1), q, atol, rtol, emax, esum, ncells, &
                                mask, mask_comp)
   elseif (self%fs_odd .and. allocated(self%bt%b_hat)) then ! the FSAL parity odd (#15 2.3)
      e = merge(2_I4P, 1_I4P, is_second(second))
      call selah_step_error(bx, self%ix_ne(e), dt, self%ix_eb_d(:,e), self%ix_ee_d(:,e), self%regs(:,:,:,:,:,2:), q, &
                            atol, rtol, emax, esum, ncells, mask, mask_comp, slot=self%ix_es2_d(:,e))
   elseif (self%ix_e(merge(2_I4P, 1_I4P, is_second(second)))) then ! the terms with b_k or the error weight nonzero
      e = merge(2_I4P, 1_I4P, is_second(second))                     ! (#15 2.2)
      call selah_step_error(bx, self%ix_ne(e), dt, self%ix_eb_d(:,e), self%ix_ee_d(:,e), self%regs(:,:,:,:,:,2:), q, &
                            atol, rtol, emax, esum, ncells, mask, mask_comp, slot=self%ix_es_d(:,e))
   elseif (is_second(second)) then
      call selah_step_error(bx, self%nk, dt, self%b_d, self%be2_d, self%regs(:,:,:,:,:,2:), q, atol, rtol, emax, &
                            esum, ncells, mask, mask_comp)
   else
      call selah_step_error(bx, self%nk, dt, self%b_d, self%be_d, self%regs(:,:,:,:,:,2:), q, atol, rtol, emax, &
                            esum, ncells, mask, mask_comp)
   endif
   endassociate
   endsubroutine step_error_r5

   subroutine step_error_x(self, bx, dt, ubq, q, atol, rtol, emax, esum, ncells, ubm, mask, mask_comp, second)
   !< step_error through an explicit-shape rank-5 view.
   class(stepper), intent(in)           :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: dt     !< Time step.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(in)           :: atol, rtol !< Tolerances.
   real(R_P),      intent(out)          :: emax, esum !< Largest scaled error, sum of the squares.
   integer(I8P),   intent(out)          :: ncells !< Cells visited.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   logical,        intent(in), optional :: second !< The second estimate (b - b_hat2).

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%step_error_r5(bx, dt, q, atol, rtol, emax, esum, ncells, mask, mask_comp, second)
   endassociate
   endsubroutine step_error_x

   subroutine step_error_tol_r5(self, bx, dt, q, atol, rtol, emax, esum, ncells, mask, mask_comp, second)
   !< step_error with a tolerance per component: the cells of component v are scaled by atol(v) + rtol(v) max(|q^n|,
   !< |q^{n+1}|), v counted from the field's first component (a scalar field has one). atol and rtol have the same size,
   !< at least the components up to the box's last; they reach the device when their values change (a step with the
   !< same tolerances copies nothing). Uniform arrays give the scalar form's result: emax bitwise on the host with gfortran
   !< and ifx, otherwise to the rounding of e's cancelling sum.
   class(stepper), intent(inout)        :: self    !< Stepper.
   type(box),      intent(in)           :: bx      !< Box.
   real(R_P),      intent(in)           :: dt      !< Time step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution (q^n).
   real(R_P),      intent(in)           :: atol(:) !< Absolute tolerance of each component.
   real(R_P),      intent(in)           :: rtol(:) !< Relative tolerance of each component.
   real(R_P),      intent(out)          :: emax    !< Largest scaled error.
   real(R_P),      intent(out)          :: esum    !< Sum of the squared scaled errors.
   integer(I8P),   intent(out)          :: ncells  !< Cells visited.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   logical,        intent(in), optional :: second  !< The second estimate (b - b_hat2).
   real(R_P), allocatable               :: tol(:)  !< A contiguous copy for the device.
   integer(I4P)                         :: e       !< Estimate (#15 2.2).

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call check_step_error(self, second)
   if (size(atol) /= size(rtol)) error stop 'selah stepper: step_error needs atol and rtol of the same size'
   if (allocated(self%tol_h)) then
      if (size(self%tol_h, 1) /= size(atol)) deallocate(self%tol_h)
   endif
   if (.not. allocated(self%tol_h)) then
      allocate(self%tol_h(size(atol), 2))
      self%tol_h(:,1) = atol ; self%tol_h(:,2) = rtol
      tol = atol ; call mem_assign(self%on_device, dst=self%atol_d, src=tol)
      tol = rtol ; call mem_assign(self%on_device, dst=self%rtol_d, src=tol)
   elseif (any(self%tol_h(:,1) /= atol) .or. any(self%tol_h(:,2) /= rtol)) then
      self%tol_h(:,1) = atol ; self%tol_h(:,2) = rtol
      call box_wait(bx) ! the queue may still read the buffer (#15 D7)
      tol = atol ; call mem_copy(self%on_device, dst=self%atol_d, src=tol)
      tol = rtol ; call mem_copy(self%on_device, dst=self%rtol_d, src=tol)
   endif
   if (self%form == FORM_SHU_OSHER_2R) then
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,3), self%regs(:,:,:,:,:,1), q, self%atol_d, self%rtol_d, emax, &
                                esum, ncells, mask, mask_comp)
   elseif (self%kcl_d > 0_I4P) then
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,3), self%regs(:,:,:,:,:,4), q, self%atol_d, self%rtol_d, emax, &
                                esum, ncells, mask, mask_comp)
   elseif (self%form == FORM_KETCHESON_3S) then
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,4), self%regs(:,:,:,:,:,3), q, self%atol_d, self%rtol_d, emax, &
                                esum, ncells, mask, mask_comp)
   elseif (self%form == FORM_RKC) then
      call rkc_estimate(self, bx, dt, q, mask, mask_comp)
      call selah_step_error_acc(bx, self%regs(:,:,:,:,:,4), self%regs(:,:,:,:,:,1), q, self%atol_d, self%rtol_d, emax, &
                                esum, ncells, mask, mask_comp)
   elseif (self%fs_odd .and. allocated(self%bt%b_hat)) then ! the FSAL parity odd (#15 2.3)
      e = merge(2_I4P, 1_I4P, is_second(second))
      call selah_step_error(bx, self%ix_ne(e), dt, self%ix_eb_d(:,e), self%ix_ee_d(:,e), self%regs(:,:,:,:,:,2:), q, &
                            self%atol_d, self%rtol_d, emax, esum, ncells, mask, mask_comp, slot=self%ix_es2_d(:,e))
   elseif (self%ix_e(merge(2_I4P, 1_I4P, is_second(second)))) then ! as step_error_r5 (#15 2.2)
      e = merge(2_I4P, 1_I4P, is_second(second))
      call selah_step_error(bx, self%ix_ne(e), dt, self%ix_eb_d(:,e), self%ix_ee_d(:,e), self%regs(:,:,:,:,:,2:), q, &
                            self%atol_d, self%rtol_d, emax, esum, ncells, mask, mask_comp, slot=self%ix_es_d(:,e))
   elseif (is_second(second)) then
      call selah_step_error(bx, self%nk, dt, self%b_d, self%be2_d, self%regs(:,:,:,:,:,2:), q, self%atol_d, &
                            self%rtol_d, emax, esum, ncells, mask, mask_comp)
   else
      call selah_step_error(bx, self%nk, dt, self%b_d, self%be_d, self%regs(:,:,:,:,:,2:), q, self%atol_d, &
                            self%rtol_d, emax, esum, ncells, mask, mask_comp)
   endif
   endassociate
   endsubroutine step_error_tol_r5

   subroutine step_constraint_r5(self, bx, dt, q, constraints, ratio)
   !< The inequality constraints on the step's result, after the last end_stage and before finish_step (Butcher form):
   !< ratio is the smallest ratio of the step keeping every constrained component of q^{n+1} = q + dt sum_k b_k R_k
   !< admissible along the straight path from q^n (1 when the step is; selah_kernels_constraint), for the caller to
   !< reduce (a min over its boxes and ranks). Below 1: reject_step, then the step again with dt ratio times a safety
   !< factor below 1. constraints(v) is CONSTRAINT_NONE, _NONNEGATIVE, _POSITIVE, _NONPOSITIVE or _NEGATIVE for the
   !< component v counted from the field's first (a scalar field has one); it reaches the device when its values
   !< change. Nothing is written: a step that does not call it is bitwise the same.
   class(stepper), intent(inout) :: self           !< Stepper.
   type(box),      intent(in)    :: bx             !< Box.
   real(R_P),      intent(in)    :: dt             !< Time step.
   real(R_P),      intent(in)    :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution (q^n).
   integer(I4P),   intent(in)    :: constraints(:) !< Constraint per component.
   real(R_P),      intent(out)   :: ratio          !< Smallest admissible ratio of the step.
   integer(I4P), allocatable     :: c(:)           !< A contiguous copy for the device.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%form /= FORM_BUTCHER) error stop 'selah stepper: step_constraint is the Butcher form''s'
   if (self%k_last /= self%nstages) error stop 'selah stepper: step_constraint comes after the last end_stage of the step'
   if (size(constraints) < bx%hi(component_dim(bx)) - bx%lb(component_dim(bx)) + 1_I4P) &
      error stop 'selah stepper: step_constraint needs a constraint for every component up to the box''s last'
   if (any(abs(constraints) > 2_I4P)) error stop 'selah stepper: a constraint is CONSTRAINT_NONE, _NONNEGATIVE, '// &
                                                 '_POSITIVE, _NONPOSITIVE or _NEGATIVE'
   if (allocated(self%cons_h)) then
      if (size(self%cons_h) /= size(constraints)) then
         deallocate(self%cons_h) ; call mem_free(self%on_device, self%cons_d) ; self%cons_d => null()
      endif
   endif
   if (.not. allocated(self%cons_h)) then
      self%cons_h = constraints
      c = constraints ; call mem_assign(self%on_device, dst=self%cons_d, src=c)
   elseif (any(self%cons_h /= constraints)) then
      self%cons_h = constraints
      call box_wait(bx) ! the queue may still read the buffer (#15 D7)
      c = constraints ; call mem_copy(self%on_device, dst=self%cons_d, src=c)
   endif
   call fsal_identity(self, bx) ! the constraint kernel has no slot lists (#15 2.3)
   call step_constraint_box(bx, self%nk, dt, self%b_d, self%regs(:,:,:,:,:,2:), q, self%cons_d, ratio)
   endassociate
   endsubroutine step_constraint_r5

   subroutine step_constraint_x(self, bx, dt, ubq, q, constraints, ratio)
   !< step_constraint through an explicit-shape rank-5 view.
   class(stepper), intent(inout) :: self           !< Stepper.
   type(box),      intent(in)    :: bx             !< Box.
   real(R_P),      intent(in)    :: dt             !< Time step.
   integer(I4P),   intent(in)    :: ubq(5)         !< Upper bounds of q.
   real(R_P),      intent(in)    :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                      bx%lb(5):ubq(5)) !< Solution.
   integer(I4P),   intent(in)    :: constraints(:) !< Constraint per component.
   real(R_P),      intent(out)   :: ratio          !< Smallest admissible ratio.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%step_constraint_r5(bx, dt, q, constraints, ratio)
   endassociate
   endsubroutine step_constraint_x

   subroutine check_step_error(self, second)
   !< step_error's preconditions: an embedded pair in the Butcher form, or in the two-register form with its
   !< accumulator, after the last end_stage of the step; for the second estimate, a pair that has one.
   class(stepper), intent(in)           :: self   !< Stepper.
   logical,        intent(in), optional :: second !< The second estimate is asked.

   select case(self%form)
   case(FORM_BUTCHER)
      if (.not. associated(self%be_d)) error stop 'selah stepper: step_error needs an embedded pair (a scheme with b_hat)'
   case(FORM_SHU_OSHER_2R, FORM_KCL_2R, FORM_KCL_3R, FORM_KETCHESON_3S)
      if (.not. allocated(self%be_lo)) error stop 'selah stepper: step_error needs an embedded pair (a scheme with b_hat)'
   case(FORM_RKC)
      if (.not. self%fsal) error stop 'selah stepper: step_error in the RKC form needs fsal=.true. (an RKC2 scheme)'
   case default
      error stop 'selah stepper: step_error is the Butcher, the two-register Shu-Osher, the KCL, the 3S* and the RKC forms'''
   endselect
   if (self%k_last /= self%stages()) error stop 'selah stepper: step_error comes after the last end_stage of the step'
   if (is_second(second) .and. .not. associated(self%be2_d)) &
      error stop 'selah stepper: step_error(second=.true.) needs a pair with two estimates (b_hat2: dopri-853, bs-54)'
   endsubroutine check_step_error

   pure function rkc_slot(j) result(slot)
   !< The register of the RKC stage value Y_j (#14 3.2): Y_0 = u^n in 1, Y_j in 4 (odd j) or 5 (even j), so that Y_j
   !< takes the register of Y_{j-2}: the two swap roles by index, never by copy.
   integer(I4P), intent(in) :: j    !< Stage value index.
   integer(I4P)             :: slot !< Register slot.

   slot = 1_I4P
   if (j > 0_I4P) slot = merge(4_I4P, 5_I4P, modulo(j, 2_I4P) == 1_I4P)
   endfunction rkc_slot

   subroutine rkc_end_stage(self, k, bx, dt, q, mask, mask_comp)
   !< Close stage k of the RKC form (#14 3.2): Y_k = (1 - mu_k - nu_k) Y_0 + mu_k Y_{k-1} + nu_k Y_{k-2}
   !< + dt (mut_k F(Y_{k-1}) + gamt_k F(Y_0)), one fused kernel. Y_1 and Y_2 are written out of place (Y_{-1} and Y_0
   !< are not registers to write over), Y_3..Y_{s-1} over Y_{k-2}, and Y_s into q.
   class(stepper), intent(inout)        :: self      !< Stepper.
   integer(I4P),   intent(in)           :: k         !< Stage.
   type(box),      intent(in)           :: bx        !< Box.
   real(R_P),      intent(in)           :: dt        !< Time step.
   real(R_P),      intent(inout)        :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   real(R_P)                            :: c0        !< 1 - mu_k - nu_k.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   associate(f=>self%rc, y0=>self%regs(:,:,:,:,:,1), r=>self%regs(:,:,:,:,:,5_I4P-self%rc_r0), &
             r0=>self%regs(:,:,:,:,:,self%rc_r0))
   if (k == 1_I4P) then ! Y_1 = Y_0 + mut_1 dt F(Y_0)
      call selah_rkc_stage(bx, dt, 1._R_P, 0._R_P, 0._R_P, f%mut(1), 0._R_P, r0, r0, y0, y0, self%regs(:,:,:,:,:,4), &
                           ym2=y0, mask=mask, mask_comp=mask_comp)
      return
   endif
   c0 = 1._R_P - f%mu(k) - f%nu(k)
   if (k == f%stages) then
      call selah_rkc_stage(bx, dt, c0, f%mu(k), f%nu(k), f%mut(k), f%gamt(k), r, r0, y0, &
                           self%regs(:,:,:,:,:,rkc_slot(k - 1_I4P)), q, ym2=self%regs(:,:,:,:,:,rkc_slot(k - 2_I4P)), &
                           mask=mask, mask_comp=mask_comp)
   elseif (k == 2_I4P) then
      call selah_rkc_stage(bx, dt, c0, f%mu(k), f%nu(k), f%mut(k), f%gamt(k), r, r0, y0, self%regs(:,:,:,:,:,4), &
                           self%regs(:,:,:,:,:,5), ym2=y0, mask=mask, mask_comp=mask_comp)
   else
      call selah_rkc_stage(bx, dt, c0, f%mu(k), f%nu(k), f%mut(k), f%gamt(k), r, r0, y0, &
                           self%regs(:,:,:,:,:,rkc_slot(k - 1_I4P)), self%regs(:,:,:,:,:,rkc_slot(k)), mask=mask, &
                           mask_comp=mask_comp)
   endif
   endassociate
   endassociate
   endsubroutine rkc_end_stage

   subroutine rkc_estimate(self, bx, dt, q, mask, mask_comp)
   !< The RKC2 error estimate of Sommeijer, Shampine & Verwer (1997) into register 4 (free after the step):
   !< e = 4/5 (Y_0 - Y_s) + 2/5 dt (F(Y_0) + F(Y_s)), one pass of the RKC stage kernel (c0 = 4/5 on Y_0, mu = -4/5 on
   !< q = Y_s, nu = 0, mut = gamt = 2/5): no kernel and no reduction of its own; F(Y_s) is stage s + 1's residual.
   class(stepper), intent(in)           :: self      !< Stepper.
   type(box),      intent(in)           :: bx        !< Box.
   real(R_P),      intent(in)           :: dt        !< Time step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution, Y_s.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call selah_rkc_stage(bx, dt, 0.8_R_P, -0.8_R_P, 0._R_P, 0.4_R_P, 0.4_R_P, self%regs(:,:,:,:,:,5_I4P-self%rc_r0), &
                        self%regs(:,:,:,:,:,self%rc_r0), self%regs(:,:,:,:,:,1), q, self%regs(:,:,:,:,:,4), &
                        ym2=self%regs(:,:,:,:,:,1), mask=mask, mask_comp=mask_comp)
   endassociate
   endsubroutine rkc_estimate

   subroutine rkc_set_stages(self, s)
   !< The RKC form with s stages from the next step on (#14, D5: s = rkc_stages(kind, rho dt)): the coefficient set of
   !< `rkc<kind>-<s>` replaces the current one, the registers stay (five for every s), and F(Y_0) kept for the next
   !< step (fsal=.true.) stays valid. Between steps only (no stage open).
   class(stepper), intent(inout) :: self !< Stepper.
   integer(I4P),   intent(in)    :: s    !< Stages, 2..RKC_MAX_STAGES.

   if (self%form /= FORM_RKC) error stop 'selah stepper: rkc_set_stages is the RKC form''s'
   if (s < 2_I4P .or. s > RKC_MAX_STAGES) error stop 'selah stepper: rkc_set_stages needs 2 <= s <= RKC_MAX_STAGES'
   if (self%k_active /= 0_I4P .or. (self%step_open .and. self%k_last > 0_I4P .and. self%k_last < self%stages())) &
      error stop 'selah stepper: rkc_set_stages between steps only'
   if (s == self%nstages) return
   self%scheme = rkc_name(self%rc%kind, s)
   self%rc = rkc(self%scheme)
   self%bt = butcher(self%scheme)
   self%nstages = s
   self%on_q = .false.
   self%on_q(1) = .true.
   self%on_q(s+1:) = .true.
   endsubroutine rkc_set_stages

   subroutine kcl_setup(self)
   !< The Kennedy–Carpenter–Lewis forms (#14 2.3): the coefficients of each stage from the Butcher tableau, which must
   !< have the form's structure (a_ij = b_j for j < i - d + 1, d = 2 or 3: KCL's 2R and 3R), and the error weights.
   class(stepper), intent(inout) :: self !< Stepper.
   integer(I4P)                  :: s, i, j !< Stages, counters.

   self%kcl_d = merge(2_I4P, 3_I4P, self%form == FORM_KCL_2R)
   s = self%bt%stages
   self%nstages = s
   if (.not. allocated(self%bt%b_hat)) error stop 'selah stepper: the KCL forms are those of the KCL pairs (b_hat)'
   do i=1, s
      do j=1, i - self%kcl_d
         if (self%bt%a(i,j) /= self%bt%b(j)) error stop 'selah stepper: the tableau has not the KCL form''s structure'
      enddo
   enddo
   allocate(self%kcl_a(s), self%kcl_c(s))
   self%kcl_a = 0._R_P ; self%kcl_c = 0._R_P
   do i=1, s-1
      self%kcl_a(i) = self%bt%a(i+1,i)
   enddo
   if (self%kcl_d == 3_I4P) then
      do i=1, s-2
         self%kcl_c(i) = self%bt%a(i+2,i) - self%bt%b(i)
      enddo
   endif
   self%be_lo = self%bt%b - self%bt%b_hat
   endsubroutine kcl_setup

   pure function is_second(second) result(yes)
   !< The optional second= is present and true.
   logical, intent(in), optional :: second !< The second estimate is asked.
   logical                       :: yes    !< Asked.

   yes = .false.
   if (present(second)) yes = second
   endfunction is_second

   subroutine reject_step_r5(self, bx, q, mask, mask_comp)
   !< A step rejected by its error estimate, before it starts again with a smaller dt: the two-register form, which
   !< advanced q in place, puts q^n back from register 1; the Butcher form never wrote q (nothing to do). Any other form
   !< has no error estimate to reject a step by.
   class(stepper), intent(inout)        :: self !< Stepper.
   type(box),      intent(in)           :: bx   !< Box.
   real(R_P),      intent(inout)        :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution, q^n again.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call check_step_error(self)
   if (self%form == FORM_SHU_OSHER_2R .and. .not. (self%so_fused .and. self%k_last == 0_I4P)) & ! (fused: q untouched
      call selah_copy(bx, self%regs(:,:,:,:,:,1), q, mask, mask_comp)                        ! before stage 1 ends)
   if (self%kcl_d > 0_I4P) call selah_copy(bx, self%regs(:,:,:,:,:,4), q, mask, mask_comp) ! u^n from register 4
   if (self%form == FORM_KETCHESON_3S) call selah_copy(bx, self%regs(:,:,:,:,:,3), q, mask, mask_comp) ! S3 = u^n
   if (self%form == FORM_RKC) call selah_copy(bx, self%regs(:,:,:,:,:,1), q, mask, mask_comp) ! Y_0 = u^n
   endassociate
   endsubroutine reject_step_r5

   subroutine reject_step_x(self, bx, ubq, q, ubm, mask, mask_comp)
   !< reject_step through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q.
   real(R_P),      intent(inout)        :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%reject_step_r5(bx, q, mask, mask_comp)
   endassociate
   endsubroutine reject_step_x

   subroutine initial_step_norms_r5(self, bx, q, atol, rtol, parts, ncells, mask, mask_comp)
   !< The parts of the starting step's first two norms, after stage 1 of the first step: parts(1:2) the largest and the
   !< sum of squares of q/sc, parts(3:4) those of F^0/sc (F^0 stage 1's residual), sc = atol + rtol |q|, over the
   !< ncells cells visited. The caller reduces them (max, sums) into d0 and d1. Butcher form, two stages or more.
   class(stepper), intent(inout)        :: self     !< Stepper.
   type(box),      intent(in)           :: bx       !< Box.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution (q^0).
   real(R_P),      intent(in)           :: atol     !< Absolute tolerance.
   real(R_P),      intent(in)           :: rtol     !< Relative tolerance.
   real(R_P),      intent(out)          :: parts(4) !< max |q/sc|, sum (q/sc)^2, max |F^0/sc|, sum (F^0/sc)^2.
   integer(I8P),   intent(out)          :: ncells   !< Cells visited.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call check_initial_step(self, 1_I4P)
   call selah_copy(bx, q, self%regs(:,:,:,:,:,1), mask, mask_comp) ! q/sc: q as the one register summed
   ! the weights 0 (is_w_d(1)) and 1 (is_w_d(3)), resident since initialize (#15 3.4)
   call selah_step_error(bx, 1_I4P, 1._R_P, self%is_w_d(1:1), self%is_w_d(3:3), self%regs(:,:,:,:,:,1:1), q, atol, &
                         rtol, parts(1), parts(2), ncells, mask, mask_comp)
   call selah_step_error(bx, 1_I4P, 1._R_P, self%is_w_d(1:1), self%is_w_d(3:3), self%regs(:,:,:,:,:,2:2), q, atol, &
                         rtol, parts(3), parts(4), ncells, mask, mask_comp)
   endassociate
   endsubroutine initial_step_norms_r5

   subroutine initial_step_probe_r5(self, bx, h0, q, mask, mask_comp)
   !< The starting step's probe q^0 + h0 F^0 as the stage state (stage_state_view), its residual F^1 = F(t^0 + h0, probe)
   !< for the caller to write into rhs_register() (stage 2's register); initial_step_difference follows.
   class(stepper), intent(inout)        :: self !< Stepper.
   type(box),      intent(in)           :: bx   !< Box.
   real(R_P),      intent(in)           :: h0   !< The probe's step (step_controller%initial_probe).
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution (q^0).
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call check_initial_step(self, 1_I4P)
   call selah_copy(bx, q, self%regs(:,:,:,:,:,1), mask, mask_comp)
   call selah_axpy(bx, h0, self%regs(:,:,:,:,:,2), self%regs(:,:,:,:,:,1), mask, mask_comp)
   self%k_active = 2_I4P ! the state in register 1, the residual into stage 2's register
   endassociate
   endsubroutine initial_step_probe_r5

   subroutine initial_step_difference_r5(self, bx, h0, q, atol, rtol, dmax, dsum, ncells, mask, mask_comp)
   !< The parts of the starting step's third norm, after the probe's residual F^1 is written: the largest and the sum of
   !< squares of (F^1 - F^0) / (h0 sc), sc = atol + rtol |q|, over the ncells cells visited. The caller reduces them into
   !< d2; the step is then begun again (begin_step) with the step chosen, F^0 kept as stage 1's residual.
   class(stepper), intent(inout)        :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: h0     !< The probe's step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution (q^0).
   real(R_P),      intent(in)           :: atol   !< Absolute tolerance.
   real(R_P),      intent(in)           :: rtol   !< Relative tolerance.
   real(R_P),      intent(out)          :: dmax   !< max |(F^1 - F^0) / (h0 sc)|.
   real(R_P),      intent(out)          :: dsum   !< sum ((F^1 - F^0) / (h0 sc))^2.
   integer(I8P),   intent(out)          :: ncells !< Cells visited.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   real(R_P)                            :: c(2)   !< Weights, a contiguous array.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call check_initial_step(self, 2_I4P)
   call box_wait(bx) ! the queue may still read the buffer (#15 D7)
   c = [-1._R_P / h0, 1._R_P / h0] ; call mem_copy(self%on_device, dst=self%is_e_d, src=c) ! resident: no allocation (#15 3.4)
   call selah_step_error(bx, 2_I4P, 1._R_P, self%is_w_d(1:2), self%is_e_d, self%regs(:,:,:,:,:,2:3), q, atol, rtol, &
                         dmax, dsum, ncells, mask, mask_comp)
   self%k_active = 0_I4P
   endassociate
   endsubroutine initial_step_difference_r5

   subroutine check_initial_step(self, k)
   !< The starting-step calls: the Butcher form, two stages or more, stage 1 of an open step closed (k = 1: the norms and
   !< the probe), or the probe built (k = 2: the difference).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< 1 before the probe's residual, 2 after.

   if (self%form /= FORM_BUTCHER .or. self%nstages < 2_I4P) &
      error stop 'selah stepper: the starting step needs the Butcher form and two stages or more'
   if (self%dk) error stop 'selah stepper: the starting step is the explicit schemes'''
   if (.not. self%step_open .or. self%k_last < 1_I4P) &
      error stop 'selah stepper: the starting step comes after stage 1 of the first step (its residual written)'
   if (k == 1_I4P .and. self%k_active /= 0_I4P) error stop 'selah stepper: a starting-step call inside a stage'
   if (k == 2_I4P .and. self%k_active /= 2_I4P) error stop 'selah stepper: initial_step_difference before the probe'
   endsubroutine check_initial_step

   subroutine initial_step_norms_x(self, bx, ubq, q, atol, rtol, parts, ncells, ubm, mask, mask_comp)
   !< initial_step_norms through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(in)           :: atol, rtol !< Tolerances.
   real(R_P),      intent(out)          :: parts(4) !< The parts of d0 and d1.
   integer(I8P),   intent(out)          :: ncells !< Cells visited.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%initial_step_norms_r5(bx, q, atol, rtol, parts, ncells, mask, mask_comp)
   endassociate
   endsubroutine initial_step_norms_x

   subroutine initial_step_probe_x(self, bx, h0, ubq, q, ubm, mask, mask_comp)
   !< initial_step_probe through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: h0     !< The probe's step.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%initial_step_probe_r5(bx, h0, q, mask, mask_comp)
   endassociate
   endsubroutine initial_step_probe_x

   subroutine initial_step_difference_x(self, bx, h0, ubq, q, atol, rtol, dmax, dsum, ncells, ubm, mask, mask_comp)
   !< initial_step_difference through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: h0     !< The probe's step.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(in)           :: atol, rtol !< Tolerances.
   real(R_P),      intent(out)          :: dmax, dsum !< The parts of d2.
   integer(I8P),   intent(out)          :: ncells !< Cells visited.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%initial_step_difference_r5(bx, h0, q, atol, rtol, dmax, dsum, ncells, mask, mask_comp)
   endassociate
   endsubroutine initial_step_difference_x

   subroutine step_error_tol_x(self, bx, dt, ubq, q, atol, rtol, emax, esum, ncells, ubm, mask, mask_comp, second)
   !< step_error with a tolerance per component through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self   !< Stepper.
   type(box),      intent(in)           :: bx     !< Box.
   real(R_P),      intent(in)           :: dt     !< Time step.
   integer(I4P),   intent(in)           :: ubq(5) !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(in)           :: atol(:), rtol(:) !< Tolerances per component.
   real(R_P),      intent(out)          :: emax, esum !< Largest scaled error, sum of the squares.
   integer(I8P),   intent(out)          :: ncells !< Cells visited.
   integer(I4P),   intent(in)           :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   logical,        intent(in), optional :: second !< The second estimate (b - b_hat2).

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%step_error_tol_r5(bx, dt, q, atol, rtol, emax, esum, ncells, mask, mask_comp, second)
   endassociate
   endsubroutine step_error_tol_x

   function stage_state(self, i) result(u)
   !< The state of the active stage, with the field's bounds: the Butcher form's register; null when the stage's state
   !< is q itself (stage_state_is_q), so in every other form, and outside a stage window. With i, a fully implicit
   !< scheme's stage state Y_i inside an iteration window (#17); null otherwise.
   class(stepper), intent(in)           :: self         !< Stepper.
   integer(I4P),   intent(in), optional :: i            !< Stage of a fully implicit scheme.
   real(R_P),      pointer              :: u(:,:,:,:,:) !< Stage state.

   integer(I4P)               :: slot         !< Register slot.

   u => null()
   if (self%fi .or. present(i)) then
      slot = firk_slot(self, i, 2_I4P, .true.)
   else
      slot = state_slot(self)
   endif
   if (slot > 0_I4P) u(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,slot)
   endfunction stage_state

   function rhs_register(self, i) result(r)
   !< Where the caller writes the residual of the active stage, with the field's bounds; null outside a stage window
   !< (in the Butcher form, slot k_active + 1 would otherwise be the stage-state register). With i, where a fully
   !< implicit scheme's R(Y_i) goes inside an iteration window (#17); null otherwise.
   class(stepper), intent(in)           :: self         !< Stepper.
   integer(I4P),   intent(in), optional :: i            !< Stage of a fully implicit scheme.
   real(R_P),      pointer              :: r(:,:,:,:,:) !< Residual register.
   integer(I4P)                         :: slot         !< Register slot.

   r => null()
   if (self%fi .or. present(i)) then
      slot = firk_slot(self, i, 1_I4P, .true.)
   else
      slot = rhs_slot(self)
   endif
   if (slot > 0_I4P) r(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,slot)
   endfunction rhs_register

   function stage_increment(self, i) result(z)
   !< A fully implicit scheme's increment Z_i = Y_i - u^n (#17), with the field's bounds, from begin_step to
   !< finish_step: the caller's iterate, which it updates between windows (or sets before the first, Z = 0 by
   !< default); null for any other scheme and outside a step.
   class(stepper), intent(in) :: self         !< Stepper.
   integer(I4P),   intent(in) :: i            !< Stage.
   real(R_P),      pointer    :: z(:,:,:,:,:) !< Increment.
   integer(I4P)               :: slot         !< Register slot.

   z => null()
   slot = firk_slot(self, i, 0_I4P, .false.)
   if (slot > 0_I4P) z(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,slot)
   endfunction stage_increment

   pure function firk_slot(self, i, block, window) result(slot)
   !< The slot of a fully implicit scheme's register of stage i in block 0 (Z_i), 1 (R_i) or 2 (Y_i); 0 when the
   !< scheme is not fully implicit, i is absent or out of 1..s, no step is open, or (window) no window is open.
   class(stepper), intent(in)           :: self   !< Stepper.
   integer(I4P),   intent(in), optional :: i      !< Stage.
   integer(I4P),   intent(in)           :: block  !< Block of registers.
   logical,        intent(in)           :: window !< The register is valid inside a window only.
   integer(I4P)                         :: slot   !< Register slot.

   slot = 0_I4P
   if (.not. (self%fi .and. present(i))) return
   if (.not. self%step_open) return
   if (window .and. self%fi_it == 0_I4P) return
   if (i >= 1_I4P .and. i <= self%nstages) slot = block * self%nstages + i
   endfunction firk_slot

   subroutine end_iteration(self, it)
   !< Close the iteration window it of a fully implicit scheme (#17): the caller has evaluated every R(Y_i) and
   !< updated every Z_i; the next window, or finish_step, follows.
   class(stepper), intent(inout) :: self !< Stepper.
   integer(I4P),   intent(in)    :: it   !< Window.

   if (.not. self%fi) error stop 'selah stepper: end_iteration is the fully implicit schemes'' (FORM_FULLY_IMPLICIT)'
   if (self%fi_it == 0_I4P .or. it /= self%fi_it) &
      error stop 'selah stepper: end_iteration(it) closes the window that begin_iteration(it) opened'
   self%fi_last = it
   self%fi_it = 0_I4P
   endsubroutine end_iteration

   subroutine solve_iteration(self, bx, dt, jac, dmax, atol, rtol)
   !< SELAH's solve of a fully implicit scheme's coupled stages (#17, 2.2; `iterations=m >= 1`), inside an open window
   !< after the caller has written every R(Y_i): one simplified Newton step on Z - dt (A x I) R(Y) = 0 with the caller's
   !< frozen block jac(cell, v, w) = dR_v/dy_w (D3 = A: written once per step, as selah_newton's NEWTON_BLOCK), per cell
   !< one real (gam/dt - J) and one complex ((alp - i bet)/dt - J) solve through the scheme's typed transformation
   !< (newton_firk_update), Z updated in place. dmax is the box's largest |dZ| / (atol + rtol |Y|) (defaults 1e-12,
   !< 1e-10): the caller reduces it over its boxes and ranks and, converged, closes the window and calls finish_step;
   !< else it opens the next window (at most m per step). Every window of a step has the same dt, finish_step's too.
   class(stepper), intent(inout)        :: self                            !< Stepper.
   type(box),      intent(in)           :: bx                              !< Box.
   real(R_P),      intent(in)           :: dt                              !< Time step.
   real(R_P),      intent(in)           :: jac(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):,1:) !< Blocks.
   real(R_P),      intent(out)          :: dmax                            !< Largest scaled correction on the box.
   real(R_P),      intent(in), optional :: atol                            !< Absolute part of the correction's scale.
   real(R_P),      intent(in), optional :: rtol                            !< Relative part.
   integer(I4P)                         :: s                               !< Stages.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (.not. self%fi) error stop 'selah stepper: solve_iteration is the fully implicit schemes'' (FORM_FULLY_IMPLICIT)'
   if (self%fi_m == 0_I4P) error stop 'selah stepper: solve_iteration needs iterations >= 1 (iterations=0: the '// &
                                      'caller solves)'
   if (self%fi_it == 0_I4P) error stop 'selah stepper: solve_iteration inside an open window (begin_iteration)'
   if (dt <= 0._R_P) error stop 'selah stepper: solve_iteration needs dt > 0'
   if (self%fi_dt > 0._R_P .and. dt /= self%fi_dt) &
      error stop 'selah stepper: solve_iteration with another dt inside the step (the system is frozen per step)'
   self%fi_dt = dt
   s = self%nstages
   dmax = newton_firk_update(bx, s, dt, self%fi_t, self%fi_ti, self%fi_gam, self%fi_alp, self%fi_bet, &
                             self%regs(:,:,:,:,:,1:s), self%regs(:,:,:,:,:,s+1:2*s), self%regs(:,:,:,:,:,2*s+1:3*s), jac, &
                             atol, rtol)
   endassociate
   endsubroutine solve_iteration

   subroutine begin_iteration_r5(self, it, bx, q, mask, mask_comp)
   !< Open the iteration window it (1, 2, ... in each step) of a fully implicit scheme (#17): Y_i = q + Z_i, i = 1..s.
   class(stepper), intent(inout)        :: self      !< Stepper.
   integer(I4P),   intent(in)           :: it        !< Window.
   type(box),      intent(in)           :: bx        !< Box.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution u^n.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   integer(I4P)                         :: i         !< Stage.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (.not. self%fi) error stop 'selah stepper: begin_iteration is the fully implicit schemes'' (FORM_FULLY_IMPLICIT)'
   if (.not. self%step_open) error stop 'selah stepper: begin_iteration needs an open step (begin_step)'
   if (self%fi_it /= 0_I4P) error stop 'selah stepper: begin_iteration inside an open window (end_iteration first)'
   if (it /= self%fi_last + 1_I4P) error stop 'selah stepper: the windows of a step are numbered 1, 2, ... in order'
   if (self%fi_m > 0_I4P .and. it > self%fi_m) &
      error stop 'selah stepper: more iteration windows in a step than iterations= (SELAH''s solve did not converge)'
   do i=1, self%nstages
      call selah_axpy_to(bx, 1._R_P, self%regs(:,:,:,:,:,i), q, self%regs(:,:,:,:,:,2_I4P*self%nstages+i), mask, &
                         mask_comp)
   enddo
   self%fi_it = it
   endassociate
   endsubroutine begin_iteration_r5

   subroutine begin_iteration_x(self, it, bx, ubq, q, ubm, mask, mask_comp)
   !< begin_iteration through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self    !< Stepper.
   integer(I4P),   intent(in)           :: it      !< Window.
   type(box),      intent(in)           :: bx      !< Box.
   integer(I4P),   intent(in)           :: ubq(5)  !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   integer(I4P),   intent(in)           :: ubm(5)  !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   call self%begin_iteration_r5(it, bx, q, mask, mask_comp)
   endsubroutine begin_iteration_x

   function rhs_implicit_register(self) result(r)
   !< Where the caller writes the implicit residual R^I of the active stage of an IMEX pair (see "IMEX stages" above),
   !< with the field's bounds; null outside a stage window and for every scheme that is not a pair.
   class(stepper), intent(in) :: self         !< Stepper.
   real(R_P),      pointer    :: r(:,:,:,:,:) !< Implicit residual register.
   integer(I4P)               :: slot         !< Register slot.

   r => null()
   slot = rhs_implicit_slot(self)
   if (slot > 0_I4P) r(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,slot)
   endfunction rhs_implicit_register

   recursive pure function rhs_implicit_slot(self) result(slot)
   !< The register slot of the active stage's implicit residual (a pair's K^I_i), 0 outside a stage window or a pair.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P)               :: slot !< Register slot.

   slot = 0_I4P
   if (il_startup(self)) then
      slot = rhs_implicit_slot(self%starter)
      if (slot > 0_I4P) slot = slot + self%il_st - 1_I4P
      return
   endif
   if (self%il .and. self%k_active > 0_I4P) then ! R^I_n into the implicit ring's head; an iterate's R^I
      if (self%k_active == 1_I4P) then
         if (self%il_ri > 0_I4P) slot = ref_slot(self, REF_IMPLICIT * REF_BASE, self%hs_phase)
      elseif (.not. self%il_solve) then
         slot = fp_rhs_slot(self, self%k_active)
      endif
      return
   endif
   if (self%k_active == 0_I4P .or. .not. self%im) return
   slot = kslot_i(self, self%dk_row(self%k_active))
   endfunction rhs_implicit_slot

   recursive pure function state_slot(self) result(slot)
   !< The register slot of the stage state, 0 when it is null (no active stage, a stage on q, a form other than Butcher).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P)               :: slot !< Register slot.

   slot = 0_I4P
   if (il_startup(self)) then ! the start-up pair's, in its section of the registers
      slot = state_slot(self%starter)
      if (slot > 0_I4P) slot = slot + self%il_st - 1_I4P
      return
   endif
   if (self%k_active == 0_I4P) return
   if (self%on_q(self%k_active)) return
   if (self%form == FORM_BUTCHER .or. self%form == FORM_MULTISTEP .or. self%ls .or. self%kcl_d > 0_I4P) slot = 1_I4P
   if (self%form == FORM_RKC) slot = rkc_slot(self%k_active - 1_I4P) ! Y_{k-1}
   if (self%fp .and. history_ready(self)) slot = fp_state_slot(self, self%k_active) ! a fixed-point stage's
   endfunction state_slot

   recursive pure function rhs_slot(self) result(slot)
   !< The register slot of the active stage's residual, 0 outside a stage window.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P)               :: slot !< Register slot.

   slot = 0_I4P
   if (il_startup(self)) then
      slot = rhs_slot(self%starter)
      if (slot > 0_I4P) slot = slot + self%il_st - 1_I4P
      return
   endif
   if (self%k_active == 0_I4P) return
   select case(self%form)
   case(FORM_BUTCHER, FORM_IMEX_LOW_STORAGE) ! K^E_i of a pair
      slot = kslot_e(self, row_of(self, self%k_active))
   case(FORM_SPLITTING)
      slot = 1_I4P
   case(FORM_RKC) ! F(Y_0) in its own register, read by every stage; the others (F(Y_s) at stage s + 1) in the other
      slot = merge(self%rc_r0, 5_I4P - self%rc_r0, self%k_active == 1_I4P)
   case(FORM_MULTISTEP) ! R(Y_1) = R^n at the head of the residual ring; the others in their stage registers
      slot = ref_slot(self, REF_STAGE * REF_BASE + self%k_active, self%hs_phase)
      if (self%fp .and. history_ready(self) .and. self%k_active > 1_I4P) slot = fp_rhs_slot(self, self%k_active)
      if (self%il .and. self%k_active > 1_I4P) slot = 0_I4P ! an IMEX multistep iterate: R^I only (implicit register)
   case default
      slot = 2_I4P
   endselect
   endfunction rhs_slot

   subroutine build_term_lists(self)
   !< The lists of nonzero terms of an explicit Butcher tableau (#15 2.2): row k of A (stage k's state, registers 1 .. k-1
   !< of the residuals), b (the update) and each estimate (a term kept when b_k or b_k - b_hat_k is nonzero), each in the
   !< order of its row. A row without a zero keeps the dense kernel: no list. Skipping a zero coefficient leaves every
   !< finite result bitwise as it was (the term is +-0).
   class(stepper), intent(inout) :: self             !< Stepper.
   real(R_P),      allocatable   :: c(:,:), eb(:,:), ee(:,:), b(:), be(:) !< The lists, host side.
   integer(I4P),   allocatable   :: sl(:,:), es(:,:), bs(:)               !< Their registers.
   integer(I4P)                  :: s, k, j, m, e   !< Stages, counters.

   s = self%nstages
   allocate(self%ix_row(s), self%ix_n(s), c(s,s), sl(s,s), b(s), bs(s), eb(s,2), ee(s,2), es(s,2))
   c = 0._R_P ; sl = 1_I4P ; b = 0._R_P ; bs = 1_I4P ; eb = 0._R_P ; ee = 0._R_P ; es = 1_I4P
   do k=1, s
      m = 0_I4P
      do j=1, k - 1_I4P
         if (self%bt%a(k,j) /= 0._R_P) then
            m = m + 1_I4P ; c(m,k) = self%bt%a(k,j) ; sl(m,k) = j
         endif
      enddo
      self%ix_n(k) = m ; self%ix_row(k) = m < k - 1_I4P
   enddo
   m = 0_I4P
   do j=1, s
      if (self%bt%b(j) /= 0._R_P) then
         m = m + 1_I4P ; b(m) = self%bt%b(j) ; bs(m) = j
      endif
   enddo
   self%ix_nb = m ; self%ix_b = m < s
   do e=1, 2
      if (e == 1 .and. .not. allocated(self%bt%b_hat)) cycle
      if (e == 2 .and. .not. allocated(self%bt%b_hat2)) cycle
      if (e == 1) be = self%bt%b - self%bt%b_hat
      if (e == 2) be = self%bt%b - self%bt%b_hat2
      m = 0_I4P
      do j=1, s
         if (self%bt%b(j) /= 0._R_P .or. be(j) /= 0._R_P) then
            m = m + 1_I4P ; eb(m,e) = self%bt%b(j) ; ee(m,e) = be(j) ; es(m,e) = j
         endif
      enddo
      self%ix_ne(e) = m ; self%ix_e(e) = m < s
   enddo
   call mem_assign(self%on_device, dst=self%ix_c_d, src=c) ; call mem_assign(self%on_device, dst=self%ix_s_d, src=sl)
   call mem_assign(self%on_device, dst=self%ix_b_d, src=b) ; call mem_assign(self%on_device, dst=self%ix_bs_d, src=bs)
   call mem_assign(self%on_device, dst=self%ix_eb_d, src=eb) ; call mem_assign(self%on_device, dst=self%ix_ee_d, src=ee)
   call mem_assign(self%on_device, dst=self%ix_es_d, src=es) ; call mem_assign(self%on_device, dst=self%dense_s_d, src=bs)
   ! the same lists with registers 1 and s swapped: the FSAL parity odd (#15 2.3)
   where (sl == 1_I4P) ; sl = -1_I4P ; elsewhere (sl == s) ; sl = 1_I4P ; endwhere
   where (sl == -1_I4P) sl = s
   where (bs == 1_I4P) ; bs = -1_I4P ; elsewhere (bs == s) ; bs = 1_I4P ; endwhere
   where (bs == -1_I4P) bs = s
   where (es == 1_I4P) ; es = -1_I4P ; elsewhere (es == s) ; es = 1_I4P ; endwhere
   where (es == -1_I4P) es = s
   call mem_assign(self%on_device, dst=self%ix_s2_d, src=sl) ; call mem_assign(self%on_device, dst=self%ix_bs2_d, src=bs)
   call mem_assign(self%on_device, dst=self%ix_es2_d, src=es)
   endsubroutine build_term_lists

   subroutine fsal_identity(self, bx, mask, mask_comp)
   !< The FSAL parity back to even for a kernel without slot lists (decay=, step_constraint; #15 2.3): before the last
   !< stage's residual exists, logical residual 1 is copied from register s+1 into register 2 (the copy 2.3 removed);
   !< after it, registers 2 and s+1 are swapped through the stage-state register, free once the stages are done.
   class(stepper), intent(inout)        :: self      !< Stepper.
   type(box),      intent(in)           :: bx        !< Box.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   integer(I4P)                         :: s1        !< Register s + 1.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (.not. self%fs_odd) return
   s1 = self%nstages + 1_I4P
   if (self%k_last >= self%nstages) then
      call selah_copy(bx, self%regs(:,:,:,:,:,2), self%regs(:,:,:,:,:,1), mask, mask_comp)
      call selah_copy(bx, self%regs(:,:,:,:,:,s1), self%regs(:,:,:,:,:,2), mask, mask_comp)
      call selah_copy(bx, self%regs(:,:,:,:,:,1), self%regs(:,:,:,:,:,s1), mask, mask_comp)
   else
      call selah_copy(bx, self%regs(:,:,:,:,:,s1), self%regs(:,:,:,:,:,2), mask, mask_comp)
   endif
   self%fs_odd = .false.
   endassociate
   endsubroutine fsal_identity

   pure function listed_row(self, k) result(yes)
   !< Stage k's state goes through the list of its row (#15 2.2).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   logical                    :: yes  !< Through the list.

   yes = .false.
   if (allocated(self%ix_row)) yes = self%ix_row(k)
   endfunction listed_row

   subroutine output_sum(self, w, bx, dt, q, u, mask, mask_comp)
   !< u = q + dt sum_k w(k) R_k: the dense outputs' sum over the residual registers; through the nonzero weights only
   !< when the tableau has lists and some w(k) is zero (#15 2.2: dopri-54's b_2(theta) = b_2 = 0).
   class(stepper), intent(inout)        :: self      !< Stepper.
   real(R_P),      intent(in)           :: w(:)      !< Weights [nstages].
   type(box),      intent(in)           :: bx        !< Box.
   real(R_P),      intent(in)           :: dt        !< The step just taken.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(inout)        :: u(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Output state.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   real(R_P)                            :: wc(size(w)) !< The nonzero weights first.
   integer(I4P)                         :: sl(size(w)) !< Their registers.
   integer(I4P)                         :: j, m      !< Counters.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (associated(self%dense_s_d) .and. (any(w == 0._R_P) .or. self%fs_odd)) then
      wc = 0._R_P ; sl = 1_I4P ; m = 0_I4P
      do j=1, size(w, kind=I4P)
         if (w(j) /= 0._R_P) then
            m = m + 1_I4P ; wc(m) = w(j) ; sl(m) = fs_slot(self, j) ! the register of residual j (#15 2.3)
         endif
      enddo
      call box_wait(bx) ! the queue may still read the buffer (#15 D7)
      call mem_copy(self%on_device, dst=self%dense_d, src=wc) ; call mem_copy(self%on_device, dst=self%dense_s_d, src=sl)
      call selah_stage_state(bx, m, dt, self%dense_d, q, self%regs(:,:,:,:,:,2:), u, mask, mask_comp, slot=self%dense_s_d)
   else
      call box_wait(bx) ! the queue may still read the buffer (#15 D7)
      call mem_copy(self%on_device, dst=self%dense_d, src=w)
      call selah_stage_state(bx, self%nstages, dt, self%dense_d, q, self%regs(:,:,:,:,:,2:), u, mask, mask_comp)
   endif
   endassociate
   endsubroutine output_sum

   subroutine check_front(self, bx, rank, shp, ub, contiguous_q)
   !< A rank-k front: the box and the stepper have the field's rank, q has the field's shape (and, in a device build,
   !< is contiguous); ub, q's upper bounds as rank 5.
   class(stepper), intent(in)  :: self         !< Stepper.
   type(box),      intent(in)  :: bx           !< Box.
   integer(I4P),   intent(in)  :: rank         !< Rank of the front.
   integer(I4P),   intent(in)  :: shp(:)       !< Shape of q.
   integer(I4P),   intent(out) :: ub(5)        !< Upper bounds of q as rank 5.
   logical,        intent(in)  :: contiguous_q !< q is contiguous.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call check_contiguous(contiguous_q)
   if (self%rank /= rank) error stop 'selah stepper: q does not have the rank the stepper was initialised with'
   if (bx%rank /= rank .or. (bx%components .neqv. self%components)) &
      error stop 'selah stepper: the box does not have the rank (or the components) of q'
   ub = front_ub(bx, shp)
   if (any(bx%lb /= self%lb) .or. any(ub /= self%ub)) &
      error stop 'selah stepper: q does not have the bounds the stepper was initialised with'
   endassociate
   endsubroutine check_front

   subroutine check_contiguous(contiguous_array)
   !< In a device build an array of a rank-k front must be contiguous (#15 D8): the explicit-shape bridge would copy a
   !< strided section in and out on the host, which on device data reads and writes device memory from the host. A host
   !< build keeps the copy, which is legal there.
   logical, intent(in) :: contiguous_array !< The array is contiguous.

#if defined DEV_OAC || defined DEV_OMP
   if (.not. contiguous_array) error stop 'selah stepper: in a device build the arrays of a rank-k front must be '// &
                                          'contiguous (a strided section would be copied through the host)'
#else
   if (contiguous_array) return ! a host build: the bridge's copy-in is legal
#endif
   endsubroutine check_contiguous

   function front_mask_ub(bx, shp, contiguous_mask) result(ub)
   !< front_ub of a mask, which must be contiguous in a device build (check_contiguous).
   type(box),    intent(in) :: bx              !< Box.
   integer(I4P), intent(in) :: shp(:)          !< Shape of the mask.
   logical,      intent(in) :: contiguous_mask !< The mask is contiguous.
   integer(I4P)             :: ub(5)           !< Upper bounds.

   call check_contiguous(contiguous_mask)
   ub = front_ub(bx, shp)
   endfunction front_mask_ub

   pure function front_ub(bx, shp) result(ub)
   !< Upper bounds, as rank 5, of an array of shape shp with the box's lower bounds (a mask: its own components).
   type(box),    intent(in) :: bx     !< Box.
   integer(I4P), intent(in) :: shp(:) !< Shape.
   integer(I4P)             :: ub(5)  !< Upper bounds.
   integer(I4P)             :: e(5), d !< Extents as rank 5, dimension.

   e = 1_I4P
   do d=1_I4P, size(shp, kind=I4P)
      e(box_dim(bx, d)) = shp(d)
   enddo
   ub = bx%lb + e - 1_I4P
   endfunction front_ub

   ! ---- the explicit-shape bridges: a rank-k field reaches the rank-5 procedures as the rank-5 array it is in memory
   subroutine begin_step_x(self, bx, ubq, q, ubm, mask, mask_comp)
   !< begin_step through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self    !< Stepper.
   type(box),      intent(in)           :: bx      !< Box.
   integer(I4P),   intent(in)           :: ubq(5)  !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   integer(I4P),   intent(in)           :: ubm(5)  !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%begin_step_r5(bx, q, mask, mask_comp)
   endassociate
   endsubroutine begin_step_x

   subroutine begin_stage_x(self, k, bx, dt, ubq, q, ubm, mask, mask_comp, decay)
   !< begin_stage through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self    !< Stepper.
   integer(I4P),   intent(in)           :: k       !< Stage.
   type(box),      intent(in)           :: bx      !< Box.
   real(R_P),      intent(in)           :: dt      !< Time step.
   integer(I4P),   intent(in)           :: ubq(5)  !< Upper bounds of q.
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   integer(I4P),   intent(in)           :: ubm(5)  !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.
   real(R_P),      intent(in), optional :: decay(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                                 bx%lb(5):ubq(5)) !< Decay rate.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%begin_stage_r5(k, bx, dt, q, mask, mask_comp, decay)
   endassociate
   endsubroutine begin_stage_x

   subroutine end_stage_x(self, k, bx, dt, ubq, q, ubm, mask, mask_comp)
   !< end_stage through an explicit-shape rank-5 view.
   class(stepper), intent(inout)        :: self    !< Stepper.
   integer(I4P),   intent(in)           :: k       !< Stage.
   type(box),      intent(in)           :: bx      !< Box.
   real(R_P),      intent(in)           :: dt      !< Time step.
   integer(I4P),   intent(in)           :: ubq(5)  !< Upper bounds of q.
   real(R_P),      intent(inout)        :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   integer(I4P),   intent(in)           :: ubm(5)  !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%end_stage_r5(k, bx, dt, q, mask, mask_comp)
   endassociate
   endsubroutine end_stage_x

   subroutine finish_step_x(self, bx, dt, ubq, q, dq, ubm, mask, mask_comp, decay)
   !< finish_step through an explicit-shape rank-5 view.
   class(stepper), intent(inout)           :: self   !< Stepper.
   type(box),      intent(in)              :: bx     !< Box.
   real(R_P),      intent(in)              :: dt     !< Time step.
   integer(I4P),   intent(in)              :: ubq(5) !< Upper bounds of q (and dq).
   real(R_P),      intent(inout)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                                bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(inout), optional :: dq(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                                 bx%lb(5):ubq(5)) !< Step residual.
   integer(I4P),   intent(in)              :: ubm(5) !< Upper bounds of the mask.
   real(R_P),      intent(in),    optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                   bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in),    optional :: mask_comp !< Mask component.
   real(R_P),      intent(in),    optional :: decay(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                                    bx%lb(5):ubq(5)) !< Decay rate.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%finish_step_r5(bx, dt, q, dq, mask, mask_comp, decay)
   endassociate
   endsubroutine finish_step_x

   subroutine check_decay(self, masked)
   !< decay= is the Butcher form's, without a mask.
   class(stepper), intent(in) :: self   !< Stepper.
   logical,        intent(in) :: masked !< A mask was passed.

   if (self%form /= FORM_BUTCHER) error stop 'selah stepper: decay= is the Butcher form''s'
   if (masked) error stop 'selah stepper: decay= takes no mask'
   endsubroutine check_decay

   subroutine lookahead_x(self, k, bx, dt, ubq, q, u, ubm, mask, mask_comp)
   !< lookahead through an explicit-shape rank-5 view.
   class(stepper), intent(in)           :: self    !< Stepper.
   integer(I4P),   intent(in)           :: k       !< Stage.
   type(box),      intent(in)           :: bx      !< Box.
   real(R_P),      intent(in)           :: dt      !< Time step.
   integer(I4P),   intent(in)           :: ubq(5)  !< Upper bounds of q (and u).
   real(R_P),      intent(in)           :: q(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Solution.
   real(R_P),      intent(inout)        :: u(bx%lb(1):ubq(1),bx%lb(2):ubq(2),bx%lb(3):ubq(3),bx%lb(4):ubq(4), &
                                             bx%lb(5):ubq(5)) !< Look-ahead state.
   integer(I4P),   intent(in)           :: ubm(5)  !< Upper bounds of the mask.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):ubm(1),bx%lb(2):ubm(2),bx%lb(3):ubm(3),bx%lb(4):ubm(4), &
                                                bx%lb(5):ubm(5)) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   call self%lookahead_r5(k, bx, dt, q, u, mask, mask_comp)
   endassociate
   endsubroutine lookahead_x

   ! ---- the rank-k fronts (selah_stepper_front.INC, once per rank)
#define SELAH_FRONT_RANK 1_I4P
#define SELAH_FRONT_DIMS :
#define SELAH_BEGIN_STEP begin_step_r1
#define SELAH_BEGIN_STAGE begin_stage_r1
#define SELAH_BEGIN_ITERATION begin_iteration_r1
#define SELAH_END_STAGE end_stage_r1
#define SELAH_FINISH_STEP finish_step_r1
#define SELAH_REJECT_STEP reject_step_r1
#define SELAH_DENSE dense_output_r1
#define SELAH_HERMITE hermite_output_r1
#define SELAH_STEP_ERROR step_error_r1
#define SELAH_STEP_ERROR_TOL step_error_tol_r1
#define SELAH_STEP_CONSTRAINT step_constraint_r1
#define SELAH_INIT_NORMS initial_step_norms_r1
#define SELAH_INIT_PROBE initial_step_probe_r1
#define SELAH_INIT_DIFF initial_step_difference_r1
#define SELAH_STATE_VIEW stage_state_view_r1
#define SELAH_RHS_VIEW rhs_register_view_r1
#define SELAH_RHS_IM_VIEW rhs_implicit_register_view_r1
#define SELAH_LOOKAHEAD lookahead_r1
#define SELAH_HISTORY_VIEW history_view_r1
#define SELAH_EXPLICIT_VIEW explicit_part_view_r1
#define SELAH_HISTORY_BOUNDS l(1):u(1)
#define SELAH_VIEW_BOUNDS l(1):h(1)
#include "selah_stepper_front.INC"
#undef SELAH_FRONT_RANK
#undef SELAH_FRONT_DIMS
#undef SELAH_BEGIN_STEP
#undef SELAH_BEGIN_STAGE
#undef SELAH_BEGIN_ITERATION
#undef SELAH_END_STAGE
#undef SELAH_FINISH_STEP
#undef SELAH_REJECT_STEP
#undef SELAH_DENSE
#undef SELAH_HERMITE
#undef SELAH_STEP_ERROR
#undef SELAH_STEP_ERROR_TOL
#undef SELAH_STEP_CONSTRAINT
#undef SELAH_INIT_NORMS
#undef SELAH_INIT_PROBE
#undef SELAH_INIT_DIFF
#undef SELAH_STATE_VIEW
#undef SELAH_RHS_VIEW
#undef SELAH_RHS_IM_VIEW
#undef SELAH_LOOKAHEAD
#undef SELAH_HISTORY_VIEW
#undef SELAH_EXPLICIT_VIEW
#undef SELAH_HISTORY_BOUNDS
#undef SELAH_VIEW_BOUNDS
#define SELAH_FRONT_RANK 2_I4P
#define SELAH_FRONT_DIMS :,:
#define SELAH_BEGIN_STEP begin_step_r2
#define SELAH_BEGIN_STAGE begin_stage_r2
#define SELAH_BEGIN_ITERATION begin_iteration_r2
#define SELAH_END_STAGE end_stage_r2
#define SELAH_FINISH_STEP finish_step_r2
#define SELAH_REJECT_STEP reject_step_r2
#define SELAH_DENSE dense_output_r2
#define SELAH_HERMITE hermite_output_r2
#define SELAH_STEP_ERROR step_error_r2
#define SELAH_STEP_ERROR_TOL step_error_tol_r2
#define SELAH_STEP_CONSTRAINT step_constraint_r2
#define SELAH_INIT_NORMS initial_step_norms_r2
#define SELAH_INIT_PROBE initial_step_probe_r2
#define SELAH_INIT_DIFF initial_step_difference_r2
#define SELAH_STATE_VIEW stage_state_view_r2
#define SELAH_RHS_VIEW rhs_register_view_r2
#define SELAH_RHS_IM_VIEW rhs_implicit_register_view_r2
#define SELAH_LOOKAHEAD lookahead_r2
#define SELAH_HISTORY_VIEW history_view_r2
#define SELAH_EXPLICIT_VIEW explicit_part_view_r2
#define SELAH_HISTORY_BOUNDS l(1):u(1),l(2):u(2)
#define SELAH_VIEW_BOUNDS l(1):h(1),l(2):h(2)
#include "selah_stepper_front.INC"
#undef SELAH_FRONT_RANK
#undef SELAH_FRONT_DIMS
#undef SELAH_BEGIN_STEP
#undef SELAH_BEGIN_STAGE
#undef SELAH_BEGIN_ITERATION
#undef SELAH_END_STAGE
#undef SELAH_FINISH_STEP
#undef SELAH_REJECT_STEP
#undef SELAH_DENSE
#undef SELAH_HERMITE
#undef SELAH_STEP_ERROR
#undef SELAH_STEP_ERROR_TOL
#undef SELAH_STEP_CONSTRAINT
#undef SELAH_INIT_NORMS
#undef SELAH_INIT_PROBE
#undef SELAH_INIT_DIFF
#undef SELAH_STATE_VIEW
#undef SELAH_RHS_VIEW
#undef SELAH_RHS_IM_VIEW
#undef SELAH_LOOKAHEAD
#undef SELAH_HISTORY_VIEW
#undef SELAH_EXPLICIT_VIEW
#undef SELAH_HISTORY_BOUNDS
#undef SELAH_VIEW_BOUNDS
#define SELAH_FRONT_RANK 3_I4P
#define SELAH_FRONT_DIMS :,:,:
#define SELAH_BEGIN_STEP begin_step_r3
#define SELAH_BEGIN_STAGE begin_stage_r3
#define SELAH_BEGIN_ITERATION begin_iteration_r3
#define SELAH_END_STAGE end_stage_r3
#define SELAH_FINISH_STEP finish_step_r3
#define SELAH_REJECT_STEP reject_step_r3
#define SELAH_DENSE dense_output_r3
#define SELAH_HERMITE hermite_output_r3
#define SELAH_STEP_ERROR step_error_r3
#define SELAH_STEP_ERROR_TOL step_error_tol_r3
#define SELAH_STEP_CONSTRAINT step_constraint_r3
#define SELAH_INIT_NORMS initial_step_norms_r3
#define SELAH_INIT_PROBE initial_step_probe_r3
#define SELAH_INIT_DIFF initial_step_difference_r3
#define SELAH_STATE_VIEW stage_state_view_r3
#define SELAH_RHS_VIEW rhs_register_view_r3
#define SELAH_RHS_IM_VIEW rhs_implicit_register_view_r3
#define SELAH_LOOKAHEAD lookahead_r3
#define SELAH_HISTORY_VIEW history_view_r3
#define SELAH_EXPLICIT_VIEW explicit_part_view_r3
#define SELAH_HISTORY_BOUNDS l(1):u(1),l(2):u(2),l(3):u(3)
#define SELAH_VIEW_BOUNDS l(1):h(1),l(2):h(2),l(3):h(3)
#include "selah_stepper_front.INC"
#undef SELAH_FRONT_RANK
#undef SELAH_FRONT_DIMS
#undef SELAH_BEGIN_STEP
#undef SELAH_BEGIN_STAGE
#undef SELAH_BEGIN_ITERATION
#undef SELAH_END_STAGE
#undef SELAH_FINISH_STEP
#undef SELAH_REJECT_STEP
#undef SELAH_DENSE
#undef SELAH_HERMITE
#undef SELAH_STEP_ERROR
#undef SELAH_STEP_ERROR_TOL
#undef SELAH_STEP_CONSTRAINT
#undef SELAH_INIT_NORMS
#undef SELAH_INIT_PROBE
#undef SELAH_INIT_DIFF
#undef SELAH_STATE_VIEW
#undef SELAH_RHS_VIEW
#undef SELAH_RHS_IM_VIEW
#undef SELAH_LOOKAHEAD
#undef SELAH_HISTORY_VIEW
#undef SELAH_EXPLICIT_VIEW
#undef SELAH_HISTORY_BOUNDS
#undef SELAH_VIEW_BOUNDS
#define SELAH_FRONT_RANK 4_I4P
#define SELAH_FRONT_DIMS :,:,:,:
#define SELAH_BEGIN_STEP begin_step_r4
#define SELAH_BEGIN_STAGE begin_stage_r4
#define SELAH_BEGIN_ITERATION begin_iteration_r4
#define SELAH_END_STAGE end_stage_r4
#define SELAH_FINISH_STEP finish_step_r4
#define SELAH_REJECT_STEP reject_step_r4
#define SELAH_DENSE dense_output_r4
#define SELAH_HERMITE hermite_output_r4
#define SELAH_STEP_ERROR step_error_r4
#define SELAH_STEP_ERROR_TOL step_error_tol_r4
#define SELAH_STEP_CONSTRAINT step_constraint_r4
#define SELAH_INIT_NORMS initial_step_norms_r4
#define SELAH_INIT_PROBE initial_step_probe_r4
#define SELAH_INIT_DIFF initial_step_difference_r4
#define SELAH_STATE_VIEW stage_state_view_r4
#define SELAH_RHS_VIEW rhs_register_view_r4
#define SELAH_RHS_IM_VIEW rhs_implicit_register_view_r4
#define SELAH_LOOKAHEAD lookahead_r4
#define SELAH_HISTORY_VIEW history_view_r4
#define SELAH_EXPLICIT_VIEW explicit_part_view_r4
#define SELAH_HISTORY_BOUNDS l(1):u(1),l(2):u(2),l(3):u(3),l(4):u(4)
#define SELAH_VIEW_BOUNDS l(1):h(1),l(2):h(2),l(3):h(3),l(4):h(4)
#include "selah_stepper_front.INC"
#undef SELAH_FRONT_RANK
#undef SELAH_FRONT_DIMS
#undef SELAH_BEGIN_STEP
#undef SELAH_BEGIN_STAGE
#undef SELAH_BEGIN_ITERATION
#undef SELAH_END_STAGE
#undef SELAH_FINISH_STEP
#undef SELAH_REJECT_STEP
#undef SELAH_DENSE
#undef SELAH_HERMITE
#undef SELAH_STEP_ERROR
#undef SELAH_STEP_ERROR_TOL
#undef SELAH_STEP_CONSTRAINT
#undef SELAH_INIT_NORMS
#undef SELAH_INIT_PROBE
#undef SELAH_INIT_DIFF
#undef SELAH_STATE_VIEW
#undef SELAH_RHS_VIEW
#undef SELAH_RHS_IM_VIEW
#undef SELAH_LOOKAHEAD
#undef SELAH_HISTORY_VIEW
#undef SELAH_EXPLICIT_VIEW
#undef SELAH_HISTORY_BOUNDS
#undef SELAH_VIEW_BOUNDS

   subroutine stage_state_view_r5(self, u)
   !< The stage state of a rank-5 field (as stage_state()).
   class(stepper), intent(in)          :: self         !< Stepper.
   real(R_P), pointer, intent(out)     :: u(:,:,:,:,:) !< Stage state, null when stage_state() is.

   u => self%stage_state()
   endsubroutine stage_state_view_r5

   subroutine rhs_register_view_r5(self, r)
   !< The residual register of a rank-5 field (as rhs_register()).
   class(stepper), intent(in)          :: self         !< Stepper.
   real(R_P), pointer, intent(out)     :: r(:,:,:,:,:) !< Residual register, null when rhs_register() is.

   r => self%rhs_register()
   endsubroutine rhs_register_view_r5

   subroutine rhs_implicit_register_view_r5(self, r)
   !< The implicit residual register of a rank-5 field (as rhs_implicit_register()).
   class(stepper), intent(in)          :: self         !< Stepper.
   real(R_P), pointer, intent(out)     :: r(:,:,:,:,:) !< Implicit residual register, null when rhs_implicit_register() is.

   r => self%rhs_implicit_register()
   endsubroutine rhs_implicit_register_view_r5

   subroutine lookahead_r5(self, k, bx, dt, q, u, mask, mask_comp)
   !< The look-ahead state of stage k (see "Charge-conserving stage currents" above): u = q + dt sum_{r<=k} a_{k+1,r} R_r
   !< (b_r at the last stage), the state of stage k+1 (the step's result at the last stage) built from the residuals
   !< written so far. In the window of stage k, after its residual; Butcher form.
   class(stepper), intent(in)           :: self                 !< Stepper.
   integer(I4P),   intent(in)           :: k                    !< Stage.
   type(box),      intent(in)           :: bx                   !< Box.
   real(R_P),      intent(in)           :: dt                   !< Time step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(inout)        :: u(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Look-ahead state.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp            !< Mask component.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%form /= FORM_BUTCHER) error stop 'selah stepper: the look-ahead state is the Butcher form''s'
   if (self%dk) error stop 'selah stepper: the look-ahead state is the explicit schemes'' (a DIRK stage is solved)'
   if (k /= self%k_active) error stop 'selah stepper: lookahead(k) inside the window of stage k, after its residual'
   if (k < self%nstages) then ! nested: .and. need not short-circuit, and listed_row(k+1) needs k + 1 <= s
      if (self%fs_odd) then ! the FSAL parity odd: the lists of 2.2 (#15 2.3)
         call selah_stage_state(bx, self%ix_n(k+1), dt, self%ix_c_d(:,k+1), q, self%regs(:,:,:,:,:,2:), u, mask, &
                                mask_comp, masked_q=self%masked_q, slot=self%ix_s2_d(:,k+1))
      elseif (listed_row(self, k+1_I4P)) then ! begin_stage(k+1)'s list (#15 2.2)
         call selah_stage_state(bx, self%ix_n(k+1), dt, self%ix_c_d(:,k+1), q, self%regs(:,:,:,:,:,2:), u, mask, &
                                mask_comp, masked_q=self%masked_q, slot=self%ix_s_d(:,k+1))
      else
         call selah_stage_state(bx, k, dt, self%at_d(:,k+1), q, self%regs(:,:,:,:,:,2:), u, mask, mask_comp, &
                                masked_q=self%masked_q)
      endif
   elseif (self%fs_odd) then
      call selah_stage_state(bx, self%ix_nb, dt, self%ix_b_d, q, self%regs(:,:,:,:,:,2:), u, mask, mask_comp, &
                             masked_q=self%masked_q, slot=self%ix_bs2_d)
   elseif (self%ix_b) then ! finish_step's list (#15 2.2)
      call selah_stage_state(bx, self%ix_nb, dt, self%ix_b_d, q, self%regs(:,:,:,:,:,2:), u, mask, mask_comp, &
                             masked_q=self%masked_q, slot=self%ix_bs_d)
   else
      call selah_stage_state(bx, k, dt, self%b_d, q, self%regs(:,:,:,:,:,2:), u, mask, mask_comp, &
                             masked_q=self%masked_q)
   endif
   endassociate
   endsubroutine lookahead_r5

   function history(self, level) result(h)
   !< A level of the history (see "The history" above), with the field's bounds: level j <= ms is U^{n-j}, level
   !< ms + j is R^{n-j}, n the step q holds; default level 1 (the leapfrog's filtered U^{n-1}). Null outside the
   !< history forms and for a level the scheme does not keep. Meaningful once `history_is_ready()`; a checkpoint
   !< saves every level with q.
   class(stepper), intent(in)           :: self         !< Stepper.
   integer(I4P),   intent(in), optional :: level        !< Level, 1 .. history_levels().
   real(R_P),      pointer              :: h(:,:,:,:,:) !< History.
   integer(I4P)                         :: slot         !< Register slot.

   h => null()
   slot = history_slot(self, level)
   if (slot > 0_I4P) h(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,slot)
   endfunction history

   pure function history_slot(self, level) result(slot)
   !< The register slot of a history level, 0 if there is none.
   class(stepper), intent(in)           :: self  !< Stepper.
   integer(I4P),   intent(in), optional :: level !< Level (default 1).
   integer(I4P)                         :: slot  !< Slot.
   integer(I4P)                         :: l     !< Level.

   slot = 0_I4P
   l = 1_I4P
   if (present(level)) l = level
   if (self%form /= FORM_LEAPFROG .and. self%form /= FORM_MULTISTEP) return
   if (l < 1_I4P .or. l > history_levels(self)) return
   if (l <= self%hs_ms) then
      slot = ref_slot(self, REF_SOLUTION * REF_BASE + l, self%hs_phase)
   elseif (l <= self%hs_ms + self%hs_mr) then
      slot = ref_slot(self, REF_RESIDUAL * REF_BASE + l - self%hs_ms, self%hs_phase)
   else ! an IMEX multistep scheme's implicit levels R^I_{n-j} (#14 2.6)
      slot = ref_slot(self, REF_IMPLICIT * REF_BASE + l - self%hs_ms - self%hs_mr, self%hs_phase)
   endif
   endfunction history_slot

   pure function history_levels(self) result(n)
   !< The levels of the history (see "The history" above): ms solution levels, then mr residual levels (an IMEX
   !< multistep scheme: its explicit residuals R^E, then mr implicit ones R^I when it reads them); 0 outside the
   !< history forms.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P)               :: n    !< Levels.

   n = self%hs_ms + self%hs_mr
   if (self%il .and. self%il_ri > 0_I4P) n = n + self%hs_mr ! the implicit levels R^I_{n-j}, j = 1 .. mr
   endfunction history_levels

   pure function history_is_ready(self) result(yes)
   !< The history holds every level the scheme's step needs (the next step is the scheme's own, not a start-up step).
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< Ready.

   yes = (self%form == FORM_LEAPFROG .or. self%form == FORM_MULTISTEP) .and. history_ready(self)
   endfunction history_is_ready

   subroutine restart_history(self)
   !< Forget the history: the next step is a start-up step (the leapfrog's: one ssp-22 step). After a change of dt, a
   !< regrid that does not prolong the history, or to reset the leapfrog's computational mode.
   class(stepper), intent(inout) :: self !< Stepper.

   if (self%form /= FORM_LEAPFROG .and. self%form /= FORM_MULTISTEP) &
      error stop 'selah stepper: restart_history is the history forms'' (leapfrog, multistep)'
   self%hs_filled = 0_I4P
   endsubroutine restart_history

   subroutine resume_history_dt(self, dt)
   !< Declare the history valid for steps of dt: after the caller wrote every level back (a restart from a checkpoint of
   !< q and the history levels, a regrid that prolonged them). Every level made with the same step.
   class(stepper), intent(inout) :: self !< Stepper.
   real(R_P),      intent(in)    :: dt   !< The step the history was made with.

   if (self%form /= FORM_LEAPFROG .and. self%form /= FORM_MULTISTEP) &
      error stop 'selah stepper: resume_history is the history forms'' (leapfrog, multistep)'
   self%hs_filled = self%hs_need
   self%hs_dt = dt
   if (allocated(self%hs_dts)) self%hs_dts = dt
   endsubroutine resume_history_dt

   subroutine resume_history_dts(self, dts)
   !< Declare the history valid, made with the steps dts = (dt_{n-1}, dt_{n-2}, ...) (history_step(1), (2), ... of the
   !< run checkpointed): a variable-step scheme's coefficients depend on them.
   class(stepper), intent(inout) :: self   !< Stepper.
   real(R_P),      intent(in)    :: dts(:) !< The steps that made the levels, the newest first.

   if (self%form /= FORM_LEAPFROG .and. self%form /= FORM_MULTISTEP) &
      error stop 'selah stepper: resume_history is the history forms'' (leapfrog, multistep)'
   if (size(dts) < 1) error stop 'selah stepper: resume_history needs at least one step'
   self%hs_filled = self%hs_need
   self%hs_dt = dts(1)
   if (allocated(self%hs_dts)) then
      if (size(dts) < size(self%hs_dts)) error stop 'selah stepper: resume_history needs one step per history level'
      self%hs_dts = dts(1:size(self%hs_dts))
   endif
   endsubroutine resume_history_dts

   pure function history_step(self, j) result(dt)
   !< The step dt_{n-j} that made the history level of U^{n-j+1} from U^{n-j}, j = 1 .. (steps of the scheme - 1): what
   !< a checkpoint of a variable-step scheme saves for resume_history(dts); 0 outside the multistep form.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: j    !< Level.
   real(R_P)                  :: dt   !< Step.

   dt = 0._R_P
   if (.not. allocated(self%hs_dts)) return
   if (j >= 1_I4P .and. j <= size(self%hs_dts)) dt = self%hs_dts(j)
   endfunction history_step

   subroutine history_view_r5(self, h, level)
   !< A history level of a rank-5 field (as history(level)).
   class(stepper), intent(in)           :: self         !< Stepper.
   real(R_P), pointer, intent(out)      :: h(:,:,:,:,:) !< History, null outside the history forms.
   integer(I4P),   intent(in), optional :: level        !< Level (default 1).

   h => self%history(level)
   endsubroutine history_view_r5

   subroutine explicit_part_view_r5(self, e)
   !< The explicit part of a rank-5 field (as explicit_part()).
   class(stepper), intent(in)      :: self         !< Stepper.
   real(R_P), pointer, intent(out) :: e(:,:,:,:,:) !< Explicit part, null for the explicit schemes.

   e => self%explicit_part()
   endsubroutine explicit_part_view_r5

   subroutine stage_current(self, k, bx, h, jr, jk)
   !< The stage current of stage k whose weighted sum with the earlier ones is h (see "Charge-conserving stage
   !< currents" above): jk = (h - sum_{r<k} a_{k+1,r} jr(r)) / a_{k+1,k} (b at the last stage). jr holds the stage
   !< currents of stages 1..k-1 (the caller's registers, rank 5 plus the stage); Butcher form; stops on a scheme
   !< for which `stage_current_admissible()` is false.
   class(stepper), intent(in)    :: self                 !< Stepper.
   integer(I4P),   intent(in)    :: k                    !< Stage.
   type(box),      intent(in)    :: bx                   !< Box (of the grid arrays, rank 5).
   real(R_P),      intent(in)    :: h(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):)     !< The weighted sum wanted.
   real(R_P),      intent(in)    :: jr(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):,1:) !< Stage currents 1..k-1.
   real(R_P),      intent(inout) :: jk(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):)    !< Stage current k.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%form /= FORM_BUTCHER) error stop 'selah stepper: stage_current is the Butcher form''s'
   if (self%dk) error stop 'selah stepper: stage_current is the explicit schemes'''
   if (.not. self%stage_current_admissible()) &
      error stop 'selah stepper: the scheme cannot give stage currents (a zero a(k+1,k) or b(s))'
   if (k < 1_I4P .or. k > self%nstages) error stop 'selah stepper: stage_current of a stage the scheme does not have'
   if (k < self%nstages) then
      call selah_stage_current(bx, k, self%at_d(:,k+1), h, jr, jk)
   else
      call selah_stage_current(bx, k, self%b_d, h, jr, jk)
   endif
   endassociate
   endsubroutine stage_current

   subroutine stage_current_in_place(self, k, bx, jr)
   !< stage_current with h in jr(..., k) on entry, J_k there on exit (#15 5.2): no scratch array for h; jr(..., 1:k-1)
   !< the stage currents of stages 1..k-1. Bitwise stage_current's result.
   class(stepper), intent(in)    :: self                 !< Stepper.
   integer(I4P),   intent(in)    :: k                    !< Stage.
   type(box),      intent(in)    :: bx                   !< Box (of the grid arrays, rank 5).
   real(R_P),      intent(inout) :: jr(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):,1:) !< Stage currents; h at k.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   if (self%form /= FORM_BUTCHER) error stop 'selah stepper: stage_current is the Butcher form''s'
   if (self%dk) error stop 'selah stepper: stage_current is the explicit schemes'''
   if (.not. self%stage_current_admissible()) &
      error stop 'selah stepper: the scheme cannot give stage currents (a zero a(k+1,k) or b(s))'
   if (k < 1_I4P .or. k > self%nstages) error stop 'selah stepper: stage_current of a stage the scheme does not have'
   if (size(jr, dim=6) < k) error stop 'selah stepper: stage_current_in_place needs jr(..., 1:k), h at k'
   if (k < self%nstages) then
      call stage_current_inplace_box(bx, k, self%at_d(:,k+1), jr)
   else
      call stage_current_inplace_box(bx, k, self%b_d, jr)
   endif
   endassociate
   endsubroutine stage_current_in_place

   pure function stage_current_admissible(self) result(yes)
   !< Every a(k+1,k), k < s, and b(s) is non-zero: the stage currents exist (not for a pair whose b(s) = 0, first same
   !< as last, nor for a tableau with a zero below the diagonal); false for a splitting, and for a diagonally implicit
   !< scheme or an IMEX pair (stage_current refuses them).
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< Admissible.
   integer(I4P)               :: k    !< Stage.

   yes = .false.
   if (self%form == FORM_SPLITTING .or. self%form == FORM_LEAPFROG .or. self%form == FORM_MULTISTEP .or. &
       self%nstages == 0_I4P .or. self%dk) return
   yes = self%bt%b(self%nstages) /= 0._R_P
   do k=1, self%nstages-1
      yes = yes .and. self%bt%a(k+1,k) /= 0._R_P
   enddo
   endfunction stage_current_admissible

   subroutine firk_setup(self, iterations)
   !< A fully implicit tableau in FORM_FULLY_IMPLICIT (#17): s stages, 3s registers, iteration windows (iterations=0 the
   !< caller's solve, m >= 1 SELAH's, with the scheme's typed transformation);
   !< the update's weights d = A^-T b (so that sum_i d_i Z_i = dt sum_j b_j R(Y_j) once the stages are solved): e_s
   !< exactly for a stiffly accurate tableau (its last row of A is b), else A^T d = b by Gaussian elimination with
   !< partial pivoting (s <= 3 in FIRK_SCHEMES).
   class(stepper), intent(inout)        :: self       !< Stepper.
   integer(I4P),   intent(in), optional :: iterations !< 0: the caller iterates; m >= 1: SELAH's solve, m windows at most.
   real(R_P), allocatable               :: m(:,:), d(:) !< A^T, eliminated in place; d.
   real(R_P)                            :: f          !< Multiplier.
   integer(I4P)                         :: s, i, j, p !< Stages, counters, pivot row.
   logical                              :: ok         !< The scheme has a typed transformation.

   if (.not. is_fully_implicit(self%bt)) &
      error stop 'selah stepper: FORM_FULLY_IMPLICIT is the fully implicit schemes'' (FIRK_SCHEMES)'
   self%fi = .true.
   s = self%bt%stages
   self%nstages = s
   self%fi_m = 0_I4P
   if (present(iterations)) then
      if (iterations < 0_I4P) error stop 'selah stepper: iterations= must be >= 0 (0: the caller solves the stages)'
      self%fi_m = iterations
   endif
   if (self%fi_m > 0_I4P) then ! SELAH's solve: the scheme's typed transformation (selah_schemes_firk_transform)
      call firk_transformation(self%scheme, self%fi_t, self%fi_ti, self%fi_gam, self%fi_alp, self%fi_bet, ok)
      if (.not. ok .or. (s /= 2_I4P .and. s /= 3_I4P)) &
         error stop 'selah stepper: SELAH''s solve (iterations >= 1) needs a scheme of FIRK_SCHEMES (2 or 3 stages)'
   endif
   self%fi_dt = 0._R_P
   allocate(d(s))
   if (all(self%bt%a(s,:) == self%bt%b)) then ! stiffly accurate: u^{n+1} = Y_s = u^n + Z_s
      d = 0._R_P
      d(s) = 1._R_P
   else
      m = transpose(self%bt%a)
      d = self%bt%b
      do j=1, s
         p = j - 1_I4P + maxloc(abs(m(j:s,j)), dim=1)
         if (m(p,j) == 0._R_P) error stop 'selah stepper: a fully implicit tableau with a singular A'
         if (p /= j) then
            m([j,p],:) = m([p,j],:)
            d([j,p]) = d([p,j])
         endif
         do i=j+1, s
            f = m(i,j) / m(j,j)
            m(i,j:) = m(i,j:) - f * m(j,j:)
            d(i) = d(i) - f * d(j)
         enddo
      enddo
      do j=s, 1, -1
         d(j) = (d(j) - sum(m(j,j+1:) * d(j+1:))) / m(j,j)
      enddo
   endif
   call mem_assign(self%on_device, dst=self%fi_w_d, src=d)
   self%fi_it = 0_I4P
   self%fi_last = 0_I4P
   endsubroutine firk_setup

   subroutine dirk_setup(self, iterations)
   !< A diagonally implicit tableau in the Butcher form (#13): the stages of a step, row by row. An explicit row
   !< (a_ii = 0) is one stage; an implicit row is one stage the caller solves (iterations=0) or m fixed-point stages
   !< (iterations=m, default the scheme's order). E_i sits in the slot after the s residuals.
   class(stepper), intent(inout)        :: self       !< Stepper.
   integer(I4P),   intent(in), optional :: iterations !< Fixed-point iterations per implicit row, 0: the caller solves.
   integer(I4P)                         :: i, l, v    !< Row, iteration, stage.

   self%dk = .true.
   if (self%im) then
      self%dk_a = self%bt%a_im
   else
      self%dk_a = self%bt%a
   endif
   self%dk_m = self%bt%order
   if (present(iterations)) then
      if (iterations < 0_I4P) error stop 'selah stepper: iterations= must be >= 0 (0: the caller solves the stages)'
      self%dk_m = iterations
   endif
   self%dk_e = self%nk + 2_I4P
   self%dk_nv = 0_I4P
   do i=1, self%nstages
      if (self%dk_a(i,i) == 0._R_P .or. self%dk_m == 0_I4P) then
         self%dk_nv = self%dk_nv + 1_I4P
      else
         self%dk_nv = self%dk_nv + self%dk_m
      endif
   enddo
   allocate(self%dk_row(self%dk_nv), self%dk_it(self%dk_nv))
   v = 0_I4P
   do i=1, self%nstages
      if (self%dk_a(i,i) == 0._R_P) then
         v = v + 1_I4P ; self%dk_row(v) = i ; self%dk_it(v) = 0_I4P
      elseif (self%dk_m == 0_I4P) then
         v = v + 1_I4P ; self%dk_row(v) = i ; self%dk_it(v) = -1_I4P
      else
         do l=1, self%dk_m
            v = v + 1_I4P ; self%dk_row(v) = i ; self%dk_it(v) = l
         enddo
      endif
   enddo
   endsubroutine dirk_setup

   subroutine imex_low_storage_setup(self, iterations)
   !< An IMEX pair of depth r = 2 or 3 in the low-storage form (#13, 4.1; Cavaglieri & Bewley 2015): the stages of a
   !< step are a DIRK's (dirk_setup), E_i is built from q, which holds q^n + dt sum_{j < i} b_j (K^E_j + K^I_j), and the
   !< derivatives of the r - 1 stages before i, kept in a ring of register pairs, with the coefficients a_ij - b_j.
   class(stepper), intent(inout)        :: self       !< Stepper.
   integer(I4P),   intent(in), optional :: iterations !< Fixed-point iterations per implicit row, 0: the caller solves.
   real(R_P), allocatable               :: c(:,:), w(:,:) !< E_i's coefficients, the update's weights.
   integer(I4P)                         :: i, j, p    !< Row, stage, ring position.

   if (.not. is_additive(self%bt)) error stop 'selah stepper: the low-storage IMEX form is the IMEX pairs'''
   self%ls_r = imex_low_storage_depth(self%bt)
   if (self%ls_r /= 2_I4P .and. self%ls_r /= 3_I4P) &
      error stop 'selah stepper: the low-storage IMEX form needs a pair of depth 2 or 3 (Cavaglieri & Bewley''s [2R], [3R])'
   self%nstages = self%bt%stages
   self%im = .true. ; self%ls = .true. ; self%nk = 0_I4P
   call dirk_setup(self, iterations)
   self%dk_e = 2_I4P
   allocate(c(2*(self%ls_r-1), self%nstages), w(2, self%nstages))
   c = 0._R_P
   do i=1, self%nstages
      do j=max(1_I4P, i - self%ls_r + 1_I4P), i - 1_I4P ! the stage j sits in the ring's pair p
         p = modulo(j - 1_I4P, self%ls_r - 1_I4P)
         c(2*p+1,i) = self%bt%a(i,j) - self%bt%b(j)
         c(2*p+2,i) = self%bt%a_im(i,j) - self%bt%b_im(j)
      enddo
      w(:,i) = [self%bt%b(i), self%bt%b_im(i)]
   enddo
   call mem_assign(self%on_device, dst=self%ls_c_d, src=c)
   call mem_assign(self%on_device, dst=self%ls_w_d, src=w)
   endsubroutine imex_low_storage_setup

   pure function row_of(self, k) result(i)
   !< The tableau row of stage k: k itself but for a DIRK, whose implicit rows may take several stages.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   integer(I4P)               :: i    !< Row.

   i = k
   if (self%dk .and. k >= 1_I4P) i = self%dk_row(k)
   endfunction row_of

   subroutine dirk_stage_state(self, k, bx, dt, q, mask, mask_comp)
   !< The state of stage k of a DIRK (#13): E_i = q + dt sum_{j<i} a_ij K_j for an explicit row, the caller's solve
   !< (its first guess) and the first fixed-point iteration, kept in its slot for an implicit row; a later iteration's
   !< state is E_i + dt a_ii R(U), R(U) the previous iteration's residual (in K_i's register).
   class(stepper), intent(inout)        :: self                 !< Stepper.
   integer(I4P),   intent(in)           :: k                    !< Stage.
   type(box),      intent(in)           :: bx                   !< Box.
   real(R_P),      intent(in)           :: dt                   !< Time step.
   real(R_P),      intent(in)           :: q(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Solution.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp            !< Mask component.
   integer(I4P)                         :: i                    !< Row.

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   i = self%dk_row(k)
   if (self%dk_it(k) <= 1_I4P .and. self%ls) then ! E_i = q + dt sum over the ring of (a_ij - b_j) K_j, q holding
      call selah_stage_state(bx, 2_I4P * min(i - 1_I4P, self%ls_r - 1_I4P), dt, self%ls_c_d(:,i), q, &  ! the step's sum
                             self%regs(:,:,:,:,:,3:), self%regs(:,:,:,:,:,1), mask, mask_comp, masked_q=self%masked_q)
      if (self%dk_it(k) /= 0_I4P) &
         call selah_copy(bx, self%regs(:,:,:,:,:,1), self%regs(:,:,:,:,:,self%dk_e), mask, mask_comp)
   elseif (self%dk_it(k) <= 1_I4P) then ! a pair sums K^E_j and K^I_j, j < i, interleaved: 2(i - 1) registers
      call selah_stage_state(bx, (i-1_I4P) * (self%nk / self%nstages), dt, self%at_d(:,i), q, self%regs(:,:,:,:,:,2:), &
                             self%regs(:,:,:,:,:,1), mask, mask_comp, masked_q=self%masked_q)
      if (self%dk_it(k) /= 0_I4P) &
         call selah_copy(bx, self%regs(:,:,:,:,:,1), self%regs(:,:,:,:,:,self%dk_e), mask, mask_comp)
   else
      call selah_axpy_to(bx, dt * self%dk_a(i,i), self%regs(:,:,:,:,:,kslot_i(self, i)), & ! one pass (#15 2.1)
                         self%regs(:,:,:,:,:,self%dk_e), self%regs(:,:,:,:,:,1), mask, mask_comp)
   endif
   endassociate
   endsubroutine dirk_stage_state

   subroutine dirk_recover(self, i, bx, dt, mask, mask_comp)
   !< The derivative of row i's stage, solved by the caller in the stage state: K_i = (Y_i - E_i) / (dt a_ii), into its
   !< register (D2 of #13: the solve's error is divided by dt a_ii, not multiplied by the stiffness of a residual).
   class(stepper), intent(inout)        :: self                 !< Stepper.
   integer(I4P),   intent(in)           :: i                    !< Row.
   type(box),      intent(in)           :: bx                   !< Box.
   real(R_P),      intent(in)           :: dt                   !< Time step.
   real(R_P),      intent(in), optional :: mask(bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):) !< Mask.
   integer(I4P),   intent(in), optional :: mask_comp            !< Mask component.
   real(R_P)                            :: g                    !< 1 / (dt a_ii).

   associate(bx => box_of(self, bx)) ! the stepper's queue (#15 D7)
   g = 1._R_P / (dt * self%dk_a(i,i))
   call selah_lincomb_to(bx, -g, self%regs(:,:,:,:,:,self%dk_e), g, self%regs(:,:,:,:,:,1), & ! one pass (#15 2.1)
                         self%regs(:,:,:,:,:,kslot_i(self, i)), mask, mask_comp)
   endassociate
   endsubroutine dirk_recover

   pure function kslot_e(self, i) result(slot)
   !< The register of row i's stage derivative: K_i (slot i + 1), or K^E_i of a pair (slot 2i).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: i    !< Row.
   integer(I4P)               :: slot !< Register slot.

   slot = fs_slot(self, i) + 1_I4P
   if (self%im) slot = 2_I4P * i
   if (self%ls) slot = 3_I4P + 2_I4P * modulo(i - 1_I4P, self%ls_r - 1_I4P) ! the ring of the low-storage form
   endfunction kslot_e

   pure function fs_slot(self, j) result(slot)
   !< The register (counted from 2) of logical residual j: j, or with the FSAL parity odd s for 1 and 1 for s (#15 2.3).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: j    !< Logical residual.
   integer(I4P)               :: slot !< Register, counted from 2.

   slot = j
   if (.not. self%fs_odd) return
   if (j == 1_I4P) slot = self%nstages
   if (j == self%nstages) slot = 1_I4P
   endfunction fs_slot

   pure function kslot_i(self, i) result(slot)
   !< The register of row i's implicit stage derivative: K_i of a DIRK (slot i + 1), K^I_i of a pair (slot 2i + 1).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: i    !< Row.
   integer(I4P)               :: slot !< Register slot.

   slot = i + 1_I4P
   if (self%im) slot = 2_I4P * i + 1_I4P
   if (self%ls) slot = 4_I4P + 2_I4P * modulo(i - 1_I4P, self%ls_r - 1_I4P)
   endfunction kslot_i

   pure function first_row_explicit(self) result(yes)
   !< Row 1 of the tableau (of both tableaux of a pair) is zero: stage 1's residuals are R(q^n), kept by a rejected step.
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< Row 1 is zero.

   yes = all(self%bt%a(1,:) == 0._R_P)
   if (self%dk) yes = yes .and. all(self%dk_a(1,:) == 0._R_P)
   endfunction first_row_explicit

   pure function interleave(x, y) result(z)
   !< [x_1, y_1, x_2, y_2, ...]: a pair's explicit and implicit coefficients in the order of their registers.
   real(R_P), intent(in)  :: x(:) !< Explicit coefficients.
   real(R_P), intent(in)  :: y(:) !< Implicit coefficients.
   real(R_P), allocatable :: z(:) !< Interleaved.

   allocate(z(2*size(x)))
   z(1::2) = x
   z(2::2) = y
   endfunction interleave

   pure function dirk_axis_bound(self, imag) result(beta)
   !< The axis stability bound of a DIRK's step (#13): with fixed-point stages, the step is the explicit Runge–Kutta
   !< method of those stages (selah_tableaux's bounds of its tableau); with the caller's solve, the scheme's own
   !< rational R(z) = 1 + z b^T (I - z A)^-1 1, scanned by 1e-3 to 100 then bisected (100 when |R|^2 <= 1 + 64 eps(R_P)
   !< throughout, the rounding of the stored coefficients; as the implicit multistep schemes' bounds).
   class(stepper), intent(in) :: self  !< Stepper.
   logical,        intent(in) :: imag  !< The imaginary axis (else the negative real axis).
   real(R_P)                  :: beta  !< Bound.
   type(butcher_tableau)      :: bte   !< The fixed-point stages as an explicit tableau.
   integer(I4P)               :: i, j, v, n  !< Rows, stage, stages.
   integer(I4P), allocatable  :: last(:)     !< The stage whose residual is K_i.
   real(RB)                   :: y, lo, hi, mid !< Scan and bisection.
   integer(I4P)               :: it          !< Counter.

   if (self%im) then ! a pair: its explicit tableau's bound, the one R^E's eigenvalues must meet (R^I is solved)
      bte%stages = self%nstages
      bte%order = self%bt%order
      bte%a = self%bt%a ; bte%b = self%bt%b ; bte%c = self%bt%c
      if (imag) then
         beta = imag_axis_bound(bte)
      else
         beta = real_axis_bound(bte)
      endif
      return
   endif
   if (self%dk_m > 0_I4P) then
      n = self%dk_nv
      bte%stages = n
      bte%order = min(self%bt%order, self%dk_m)
      allocate(bte%a(n,n), bte%b(n), bte%c(n), last(self%nstages))
      bte%a = 0._R_P ; bte%b = 0._R_P
      do v=1, n
         if (self%dk_it(v) <= 0_I4P .or. self%dk_it(v) == self%dk_m) last(self%dk_row(v)) = v
      enddo
      do v=1, n
         i = self%dk_row(v)
         do j=1, i-1
            bte%a(v,last(j)) = self%bt%a(i,j)
         enddo
         if (self%dk_it(v) >= 2_I4P) bte%a(v,v-1) = bte%a(v,v-1) + self%dk_a(i,i)
      enddo
      do i=1, self%nstages
         bte%b(last(i)) = self%bt%b(i)
      enddo
      bte%c = sum(bte%a, dim=2)
      if (imag) then
         beta = imag_axis_bound(bte)
      else
         beta = real_axis_bound(bte)
      endif
      return
   endif
   beta = 100._R_P
   y = 0._RB
   do while (y < 100._RB)
      y = y + 1.e-3_RB
      if (unstable(y)) exit
   enddo
   if (y >= 100._RB) return
   lo = y - 1.e-3_RB ; hi = y
   do it=1, 60
      mid = 0.5_RB * (lo + hi)
      if (unstable(mid)) then
         hi = mid
      else
         lo = mid
      endif
   enddo
   beta = real(lo, R_P)

   contains
      pure function unstable(x) result(yes)
      !< |R(z)| > 1 at z = i x (imag) or -x, by forward substitution of the lower-triangular (I - z A) x = 1.
      real(RB), intent(in) :: x   !< Point on the axis.
      logical              :: yes !< Unstable there.
      complex(RB)          :: z, r, st(self%nstages)
      integer(I4P)         :: ii, jj

      z = merge(cmplx(0._RB, x, RB), cmplx(-x, 0._RB, RB), imag)
      do ii=1, self%nstages
         st(ii) = 1._RB
         do jj=1, ii-1
            st(ii) = st(ii) + z * real(self%bt%a(ii,jj), RB) * st(jj)
         enddo
         st(ii) = st(ii) / (1._RB - z * real(self%bt%a(ii,ii), RB))
      enddo
      r = 1._RB + z * sum(real(self%bt%b, RB) * st)
      yes = abs(r)**2 > 1._RB + 64._RB * real(epsilon(1._R_P), RB) ! the rounding of the R_P coefficients
      endfunction unstable
   endfunction dirk_axis_bound

   recursive pure function stages(self) result(n)
   !< Stages of a step (flows of a splitting).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P)               :: n    !< Stages.

   n = self%nstages
   if (self%dk) n = self%dk_nv
   if (self%form == FORM_RKC .and. self%fsal) n = self%nstages + 1_I4P ! stage s + 1: F(Y_s), for the estimate
   if (self%form == FORM_LEAPFROG .and. .not. history_ready(self)) n = self%r2%stages ! the start-up step
   if (self%form == FORM_MULTISTEP .and. .not. history_ready(self)) n = max(self%st_stages, 1_I4P) ! a start-up step
   if (il_startup(self)) n = self%starter%stages() ! an IMEX multistep start-up step: the pair's
   endfunction stages

   recursive pure function stage_time(self, k) result(c)
   !< Fraction of the step at which the residual of stage k is evaluated: the abscissa c_k; for a splitting, the
   !< fractions of the other partition's flows before flow k (see "Stage time" above).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   real(R_P)                  :: c    !< Abscissa.

   if (il_startup(self)) then
      c = self%starter%stage_time(k)
   elseif (self%form == FORM_SPLITTING) then
      c = sum(self%sc%coefficient(1:k-1), mask=self%sc%partition(1:k-1) /= self%sc%partition(k))
   elseif (self%form == FORM_LEAPFROG) then ! t^n; the start-up's ssp-22 stages at 0 and 1
      c = 0._R_P
      if (.not. history_ready(self)) c = real(k - 1_I4P, R_P)
   elseif (self%form == FORM_MULTISTEP) then
      c = 0._R_P
      if (history_ready(self)) then
         c = self%ms_c(k)
      elseif (self%st_stages > 0_I4P) then
         c = self%st_c(k)
      endif
   elseif (self%form == FORM_RKC .and. k > self%nstages) then ! stage s + 1, on Y_s = q^{n+1}
      c = 1._R_P
   else
      c = self%bt%c(row_of(self, k))
   endif
   endfunction stage_time

   recursive pure function stage_time_implicit(self, k) result(c)
   !< Fraction of the step at which the implicit residual R^I of stage k of an IMEX pair is evaluated: c^I of its row
   !< (c^E = stage_time(k) for R^E; equal in the pairs that share their abscissae); stage_time(k) for any other scheme.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   real(R_P)                  :: c    !< Abscissa.

   if (il_startup(self)) then
      c = self%starter%stage_time_implicit(k)
   elseif (self%im) then
      c = self%bt%c_im(self%dk_row(k))
   else
      c = self%stage_time(k)
   endif
   endfunction stage_time_implicit

   pure function stage_weight(self, k) result(w)
   !< Effective Butcher weight b_k of stage k; for a splitting, the fraction of the step of flow k.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   real(R_P)                  :: w    !< Weight.

   if (self%form == FORM_SPLITTING) then
      w = self%sc%coefficient(k)
   elseif (self%form == FORM_LEAPFROG .or. self%form == FORM_MULTISTEP) then ! no one-step flux telescoping (see
      w = 0._R_P                                                              ! "The leapfrog", "The history" above)
   elseif (self%dk) then ! the row's weight on the stage whose residual is K_i: the last of a row's iterations
      w = 0._R_P
      if (self%dk_it(k) <= 0_I4P .or. self%dk_it(k) == self%dk_m) w = self%bt%b(self%dk_row(k))
   else
      w = self%bt%b(k)
   endif
   endfunction stage_weight

   recursive pure function stage_weight_implicit(self, k) result(w)
   !< The weight b^I of stage k's implicit residual R^I in an IMEX pair (D7 of #13; stage_weight(k) is b^E, R^E's), on
   !< the stage whose R^I is K^I_i (the last of a row's iterations, the solved stage, an explicit row), 0 on the
   !< others; stage_weight(k) for any other scheme.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   real(R_P)                  :: w    !< Weight.

   if (il_startup(self)) then
      w = self%starter%stage_weight_implicit(k)
   elseif (self%im) then
      w = 0._R_P
      if (self%dk_it(k) <= 0_I4P .or. self%dk_it(k) == self%dk_m) w = self%bt%b_im(self%dk_row(k))
   else
      w = self%stage_weight(k)
   endif
   endfunction stage_weight_implicit

   pure function stage_partition(self, k) result(p)
   !< Partition advanced by flow k of a splitting (1 or 2); 0 for a Runge–Kutta form.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   integer(I4P)               :: p    !< Partition.

   p = 0_I4P
   if (self%form == FORM_SPLITTING) p = self%sc%partition(k)
   endfunction stage_partition

   pure function stage_euler_fraction(self, k) result(f)
   !< The forward-Euler step stage k's residual takes, as a fraction of the step (see "Forward-Euler steps" above): the
   !< step a limiter makes admissible on the state of stage k; 0 when the scheme has no such decomposition.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   real(R_P)                  :: f    !< Fraction of the step.

   f = self%ef(k)
   if (self%form == FORM_LEAPFROG .and. history_ready(self)) f = 0._R_P
   if (self%form == FORM_MULTISTEP .and. .not. history_ready(self)) f = self%st_ef(k)
   endfunction stage_euler_fraction

   recursive pure function stage_gamma(self, k) result(g)
   !< The coefficient of the implicit term of stage k, as a fraction of the step: the state of a fixed-point stage
   !< approximates the solution of U = E + gamma R(U), gamma = dt stage_gamma(k), E = explicit_part() (see
   !< "Fixed-point stages" above); a DIRK or an IMEX pair: a_ii on every stage of an implicit row (stage 1 of an SDIRK
   !< too); 0 for an explicit stage (every stage of the explicit schemes, an explicit first row, a multistep scheme's
   !< stage 1, the predictor stage of `abm-<k>`, and the stages of a start-up step).
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   real(R_P)                  :: g    !< Implicit coefficient.

   g = 0._R_P
   if (il_startup(self)) then ! an IMEX multistep start-up step: the pair's a_ii
      g = self%starter%stage_gamma(k)
      return
   endif
   if (self%dk) then ! a DIRK: a_ii on every stage of an implicit row (#13)
      if (self%dk_it(k) /= 0_I4P) g = self%dk_a(self%dk_row(k), self%dk_row(k))
      return
   endif
   if (.not. self%fp) return
   if (.not. history_ready(self)) return
   if (k >= 2_I4P + self%fp_np .and. k <= self%nstages) g = self%fp_b0
   endfunction stage_gamma

   function explicit_part(self) result(e)
   !< The explicit part E of an implicit stage, with the field's bounds. A DIRK or an IMEX pair: E_i, rebuilt at every
   !< begin_stage(k). An implicit multistep step (see "Fixed-point stages" above): made at begin_stage(2) of a step that
   !< is not a start-up step (at finish_step when the step has one stage), and valid until finish_step. Null for the
   !< explicit schemes.
   class(stepper), intent(in) :: self         !< Stepper.
   real(R_P),      pointer    :: e(:,:,:,:,:) !< Explicit part.

   e => null()
   if (explicit_slot(self) > 0_I4P) &
      e(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,explicit_slot(self))
   endfunction explicit_part

   recursive pure function explicit_slot(self) result(slot)
   !< The register of the explicit part E (explicit_part()), 0 for the explicit schemes; an IMEX multistep start-up
   !< step: the pair's E_i, in its section of the registers.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P)               :: slot !< Register slot.

   slot = 0_I4P
   if (il_startup(self)) then
      slot = explicit_slot(self%starter)
      if (slot > 0_I4P) slot = slot + self%il_st - 1_I4P
      return
   endif
   if (self%fp) slot = self%fp_e
   if (self%dk) slot = self%dk_e
   endfunction explicit_slot

   pure function stepper_ssp_coefficient(self) result(c)
   !< The SSP coefficient C of the scheme (its Shu–Osher form): the scheme keeps every convex property of forward Euler
   !< for dt <= C dt_FE; 0 when the scheme is not SSP, and for a splitting.
   class(stepper), intent(in) :: self !< Stepper.
   real(R_P)                  :: c    !< SSP coefficient.

   c = self%cssp
   endfunction stepper_ssp_coefficient

   pure function stepper_imag_axis_bound(self) result(beta)
   !< The scheme's imaginary-axis stability bound (selah_tableaux `imag_axis_bound`): an oscillatory mode of frequency
   !< omega (a gyration, a wave) is stable for omega dt <= beta; 0 for euler, ssp-22 and a splitting.
   class(stepper), intent(in) :: self !< Stepper.
   real(R_P)                  :: beta !< Bound.

   beta = 0._R_P
   if (self%form == FORM_LEAPFROG .or. self%form == FORM_MULTISTEP) then
      beta = self%lf_imag
   elseif (self%dk) then
      beta = dirk_axis_bound(self, .true.)
   elseif (self%form /= FORM_SPLITTING) then
      beta = imag_axis_bound(self%bt)
   endif
   endfunction stepper_imag_axis_bound

   pure function stepper_real_axis_bound(self) result(beta)
   !< The scheme's real-axis stability bound (selah_tableaux `real_axis_bound`): a decay of rate lambda is stable for
   !< lambda dt <= beta; 0 for a splitting.
   class(stepper), intent(in) :: self !< Stepper.
   real(R_P)                  :: beta !< Bound.

   beta = 0._R_P
   if (self%form == FORM_LEAPFROG .or. self%form == FORM_MULTISTEP) then
      beta = self%lf_real
   elseif (self%dk) then
      beta = dirk_axis_bound(self, .false.)
   elseif (self%form /= FORM_SPLITTING) then
      beta = real_axis_bound(self%bt)
   endif
   endfunction stepper_real_axis_bound

   pure function state_aliases_q(self) result(yes)
   !< The stage state is q itself at every stage (every form but the Butcher one and the multistep one, whose start-up
   !< stages past the first have their own register; nor the fully implicit form, whose Y_i have theirs).
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< Aliasing.

   yes = self%form /= FORM_BUTCHER .and. self%form /= FORM_MULTISTEP .and. self%form /= FORM_IMEX_LOW_STORAGE .and. &
         self%form /= FORM_KCL_2R .and. self%form /= FORM_KCL_3R .and. self%form /= FORM_RKC .and. &
         self%form /= FORM_FULLY_IMPLICIT
   endfunction state_aliases_q

   recursive pure function stage_state_is_q(self, k) result(yes)
   !< The state of stage k is q itself: the caller evaluates the residual of stage k on q. True for every stage of the
   !< forms that keep the state in q (state_aliases_q); in the Butcher form and the low-storage IMEX form, for the
   !< stages whose row of A is zero when the stepper was initialised with stages_on_q=.true.; in the multistep form,
   !< stage 1.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   logical                    :: yes  !< The stage's state is q.

   if (il_startup(self)) then
      yes = self%starter%on_q(k)
   else
      yes = self%on_q(k)
   endif
   endfunction stage_state_is_q

   recursive pure function stage_needs_residual(self, k) result(yes)
   !< The caller must evaluate the residual of stage k: false when it is already in its register (stage 1 of the Butcher
   !< form in a step begun again after a rejection, or after an accepted step with fsal=.true.; writing it anyway gives
   !< the same result), and on an implicit stage the caller solves (iterations=0), whose derivative is recovered.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   logical                    :: yes  !< The residual of stage k must be evaluated.

   yes = .not. (k == 1_I4P .and. self%reuse1)
   if (self%dk) then ! a stage the caller solves: its derivative is recovered at end_stage (#13, D2)
      if (self%dk_it(k) == -1_I4P) yes = .false.
   endif
   if (self%il) then ! IMEX multistep (the implicit residual): R^I_n when the scheme reads it, an iterate's R^I
      if (il_startup(self)) then
         yes = self%starter%stage_needs_residual(k)
      elseif (k == 1_I4P) then
         yes = self%il_ri > 0_I4P
      else
         yes = .not. self%il_solve
      endif
   endif
   endfunction stage_needs_residual

   recursive pure function stage_needs_explicit_residual(self, k) result(yes)
   !< An IMEX pair (see "IMEX stages" above): the caller must evaluate the explicit residual R^E of stage k into
   !< rhs_register(); stage_needs_residual(k) says the same of the implicit one R^I, into rhs_implicit_register(). True on
   !< the stage whose R^E is K^E_i (an explicit row, the stage the caller solves, after the solve, and the last of a
   !< row's fixed-point iterations), false on the earlier iterations and on stage 1 when its residuals are kept. For any
   !< other scheme, stage_needs_residual(k): its one residual goes to rhs_register().
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   logical                    :: yes  !< The explicit residual of stage k must be evaluated.

   if (self%il) then ! IMEX multistep: R^E at stage 1 only (U^n), none on the implicit stage
      if (il_startup(self)) then
         yes = self%starter%stage_needs_explicit_residual(k)
      else
         yes = k == 1_I4P
      endif
   elseif (self%im) then
      yes = .not. (k == 1_I4P .and. self%reuse1)
      yes = yes .and. (self%dk_it(k) <= 0_I4P .or. self%dk_it(k) == self%dk_m)
   else
      yes = self%stage_needs_residual(k)
   endif
   endfunction stage_needs_explicit_residual

   pure function stage_residual_is_downwind(self, k) result(yes)
   !< A downwind-biased SSP scheme (see "Downwind stages" above): the caller writes the downwind residual F~ of stage k,
   !< instead of F, into rhs_register(). True on the stages whose weight b_k is negative; false on every stage of every
   !< other scheme, and outside the stages.
   class(stepper), intent(in) :: self !< Stepper.
   integer(I4P),   intent(in) :: k    !< Stage.
   logical                    :: yes  !< Stage k evaluates F~.

   yes = .false.
   if (.not. self%bt%downwind .or. self%form /= FORM_BUTCHER) return
   if (k < 1_I4P .or. k > self%bt%stages) return
   yes = self%bt%b(k) < 0._R_P
   endfunction stage_residual_is_downwind

   pure function requires_downwind(self) result(yes)
   !< The scheme needs the caller's downwind residual F~ (see "Downwind stages" above): `ssp_coefficient()` is then the
   !< SSP coefficient with F~ on the stages `stage_residual_is_downwind(k)` names, and holds only if the caller writes
   !< F~ there. False for every scheme but the downwind ones.
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< F~ is needed.

   yes = self%bt%downwind .and. self%form == FORM_BUTCHER
   endfunction requires_downwind

   pure function first_same_as_last(self) result(yes)
   !< The scheme is first-same-as-last: explicit, a(s,1:s-1) = b(1:s-1), b_s = 0 and c_s = 1 (dopri-54, calvo-65).
   class(stepper), intent(in) :: self !< Stepper.
   logical                    :: yes  !< The last stage's state is q^{n+1}.
   integer(I4P)               :: s    !< Stages.

   yes = .false.
   if (.not. allocated(self%bt%b)) return
   s = self%bt%stages
   if (s < 2_I4P) return
   yes = is_explicit(self%bt) .and. all(self%bt%a(s,1:s-1) == self%bt%b(1:s-1)) .and. self%bt%b(s) == 0._R_P .and. &
         self%bt%c(s) == 1._R_P
   endfunction first_same_as_last

   pure subroutine invalidate_residuals(self)
   !< Forget the residuals kept for the next step: call it after changing q between steps (a limiter, a regrid, another
   !< flow of a splitting) or after abandoning a step; stage 1 is then evaluated again.
   class(stepper), intent(inout) :: self !< Stepper.

   self%fsal_ready = .false.
   self%step_open = .false.
   self%reuse1 = .false.
   endsubroutine invalidate_residuals
endmodule selah_stepper
