!< SELAH benchmark (M5): whole steps through the stepper against ADAM's FNL step, and SSP(10,4) in two registers.

#include "fundal.H"

program selah_bench_stepper
!< SELAH benchmark (M5): whole steps through the stepper against ADAM's FNL step, and SSP(10,4) in two registers.
!<
!< The field is the one of selah_bench_kernels: layout V_LAST, 5 components, 16^3 interior cells with 3 ghosts, NB blocks
!< (default 256, ~109 MB per field). Each operation is one whole step of the integrator alone: the stepper is driven as
!< a solver drives it (begin_step, begin_stage/end_stage per stage, finish_step), with the residual left in the
!< register, since the residual is the caller's work and is the same on both sides. The registers are the caller's
!< (`registers=`), initialised on the device, so that every value stays finite over the launches.
!<
!< Field accesses per step over the interior (each field read or written once per updated value):
!<
!<| Operation | Accesses |
!<|---|---|
!<| ADAM SSP(5,4): q copied into the 5 stage buffers, 5 in-place stages, 5 assigns, the update | 47 |
!<| ADAM FLUME FNL: the same + `compute_rk_ssp_residual_dev` (rereads the 5 stages, writes dq) | 53 |
!<| SELAH stepper, Butcher SSP(5,4): stage states from q, residuals written in place, the update | 27 |
!<| SELAH stepper, Butcher SSP(5,4), the step residual dq fused in the update | 28 |
!<| SELAH kernels, Butcher SSP(5,4) + dq, stage 1 evaluated on q (no stage-1 copy; the stepper's stages_on_q) | 26 |
!<| SELAH stepper, Butcher SSP(10,4) | 77 |
!<| SELAH stepper, Ketcheson SSP(10,4), two registers | 39 |
!<| SELAH kernels, Butcher SSP(5,4) + dq, the stepper's sequence without the stepper (the control of the stage-1 row) | 28 |
!<| The state of stage 1 alone (no register summed), and a plain copy doing the same work | 2, 2 |
!<| SELAH stepper, Butcher SSP(5,4) + dq, initialised with stages_on_q (stage 1 evaluated on q) | 26 |
!<| SELAH stepper, leapfrog: h, r and q read, h and q written | 5 |
!<| SELAH stepper, leapfrog-raw: the same, the filter in the same pass | 5 |
!<| SELAH stepper, ab-3 (multistep form): q and the 3 residual levels read, q written | 5 |
!<| SELAH stepper, bdf-2 by 3 fixed-point iterations: E (q, U^{n-1} read, E written), the first iterate (q, E, R^n read, written), one iteration in place (E, R read, written), the update (q, E, R read, U^n saved, q written) | 15 |
!<| SELAH stepper, dopri-54 step_error, scalar tolerances: q and the 6 residuals with b_k or b_k - b_hat_k nonzero read (#15 2.2: R_2 not read), nothing written | 7 |
!<| SELAH stepper, dopri-54 step_error, a tolerance per component (#11 1.2): the same reads | 7 |
!<| SELAH stepper, ssp-43 two-register + its estimate (#11 2.3), fused_start=.true. (#15 2.5): stage 1 (r, q read; q^n, q, e written: 5; before, the copy of q^n 2 and the stage 5), stages 2-4 (e read too: 6 each), step_error (e, q^n, q read: 3) | 26 |
!<| SELAH stepper, ssp-43 Butcher + step_error: stage states (2, 3, 4, 5), step_error (4 registers and q: 5), the update (6) | 25 |
!<| SELAH stepper, dopri-853 step_error, the first estimate (#11 2.7): q and the 8 residuals with a nonzero weight read (#15 2.2) | 9 |
!<| SELAH stepper, dopri-853 step_error, the second estimate (second=.true.): the same reads | 9 |
!<| SELAH stepper, dopri-54 dense_output at theta = 1/2 (#11 3.1): q and the 6 residuals of a nonzero weight read (#15 2.2), u written | 8 |
!<| SELAH stepper, dopri-54 hermite_output at theta = 1/2 (#11 3.2): the same, by the stage-state kernel | 8 |
!<| SELAH stepper, dopri-54 step_constraint, every component >= 0 (#11 4.4): q and the 7 residuals read | 8 |
!<| newton_solver, block 5 x 5 per cell (#11 4.1): E, R, U and the 5 columns read, U written | 9 |
!<| newton_solver, diagonal: perturb (U read, U + h written), update (E, R, U, R(U + h), U + h read, U written) | 8 |
!<| anderson_mixing, residual with 8 differences held (#11 4.2): the kernel (E, R, x, f, G read; dF, dG, f, G written: 9), the sums (f.f, G.G: 2; dF_i.dF_new, dF_i.f: 4 x 8) | 43 |
!<| nordsieck_stepper, Adams 12, a step (#11 5.1): the prediction (q and 12 columns read; 12 columns, the state and E written: 27), the second stage's state (E, R read, written: 3), the correction (R, 12 columns, E read; q, 12 columns, Delta written: 28) | 58 |
!<| nordsieck_stepper, Adams 5, a step: the same at q = 5 (13 + 3 + 14) | 30 |
!<| nordsieck_stepper, error_sums at q = 5 (#11 5.3): R, z_1, E, z_5 and Delta read, five reductions | 5 |
!<| nordsieck_stepper, set_step at q = 12: 12 columns and Delta read and written | 26 |
!<| nystrom_stepper rkn-64, a step (#11 6.1): stage k's state from q, p and k - 1 forces (k + 2, 33 over 6), the update (6 forces, q, p read; q, p written: 10) | 43 |
!<| stormer_stepper stormer-8, a step (#11 6.2): 8 forces, q and y_{n-1} read, q and y_{n-1} written | 12 |
!<| stormer_stepper cowell-4, a step (2 stages): E from 4 forces, q, y_{n-1} (7), the stage state (3), y_{n-1} = q (2), q = E + gamma R (3) | 15 |
!<| magnus_stepper cf4-2, the dense action, 5 x 5 blocks (#6 2.1): the blocks at 2 nodes (10 columns) and q read, q written | 12 |
!<| magnus_stepper cf4-2, the Krylov action, a step (#6 2.3): the caller's rotation at h lambda up to 1.94, K iterations per exponential measured (13 at 256 blocks) | 787 |
!<| SELAH stepper alexander-3 (#13 4.2), each implicit stage solved by 2 newton_solver 5 x 5 updates: stage i's state (q and i - 1 derivatives read, Y written: i + 1), E_i saved (2), 2 updates (18), K_i recovered in one pass (#15 2.1: E_i and Y read, K_i written: 3; before, a copy and a combination: 5), i = 1, 2, 3; the update (3 derivatives and q read, q written: 5) | 83 |
!<| kernels alexander-3: the same kernels and updates called by hand, without the stepper, K_i recovered by the copy and the combination of the stepper before #15 2.1 | 89 |
!<| SELAH stepper kc-ark-3 (#13 4.2), the IMEX pair, each implicit stage solved by 2 updates: stage 1 (q copied: 2); stage i = 2..4 (q and 2(i - 1) derivatives read, Y written: 2i; E_i saved 2; 2 updates 18; K^I_i recovered in one pass 3, #15 2.1); the update (8 derivatives and q read, q written: 10) | 99 |
!<| kernels kc-ark-3: the same kernels and updates called by hand, K^I_i recovered by a copy and a combination (5) | 105 |
!<| SELAH stepper, lsrk-54 in Williamson 2N (#14 2.3's reference): per stage dQ, r, q read, dQ, q written (5) | 25 |
!<| SELAH stepper, kcl-54-2r in KCL 2R+ with its estimate (#14 2.3): u^n kept (2), stage 1 (r, q read; x, q, e written: 5), stages 2-9 (e read too: 6), step_error (3) | 58 |
!<| SELAH stepper, rdpk-54-3s in 3S* with its estimate (#14 2.4): u^n kept (2), stage 1 (r, q, s3 read; s2, q, e written: 6), stages 2-10 (s2, e read too: 8), step_error (3) | 83 |
!<| SELAH stepper, rkc2-16 in FORM_RKC (#14 3.2): Y_0 kept (2), each of the 16 stages one pass of selah_rkc_stage (r, F(Y_0), Y_0, Y_{j-1}, Y_{j-2} read, Y_j written: 6) | 98 |
!<| newton_krylov, one GMRES(16) cycle per Krylov iteration (#11 4.3): iteration j the caller's R = -lambda U (3), U + eps z (3), J z (4), the fused sums (2j + 1), the subtraction (j + 2), the scaling (2): 15 + 3j, 40.5 on average; with the cycle's start and update, 42 | 42 |
!<| SELAH stepper lssp-5 in FORM_LINEAR_SSP_2R (#15 1.1): the start u(1) = alpha_1 q in one pass (#15 2.1: 2; before, the copy and u(1) = 0 q + alpha_1 u(1): 5), per stage q = q + theta dt R (3), stages 1-3 u(1) = u(1) + alpha_{k+1} q (3), stage 5 q = u(1) + alpha_5 q (3) | 29 |
!<| SELAH stepper dopri-54, fsal=.true., an accepted step (#15 1.1): the roles of registers 2 and 8 swapped, no copy (#15 2.3; before, the copy: 2), stage states 1-7 (q and the row's nonzero terms read, the state written: 2, 3, 4, 5, 6, 7, 7; #15 2.2: row 7's a_72 = 0), the update (b's 5 nonzero terms and q read, q written: 7) | 41 |
!<| SELAH stepper ab-3 dense_output at theta = 1/2 (#15 1.1): one kernel since #15 2.4 (q and the 3 residual levels read, u written; before, the copy and 3 axpy: 11) | 5 |
!<| newton_solver block 5 x 5 per cell, LAYOUT_V_FIRST (#15 1.1): op 25's fields in the components-first layout | 9 |
!<| SELAH stepper SSP(5,4) Butcher, its box on OpenACC queue 1 (#15 4.3): op 3, the launches asynchronous | 27 |
!<| magnus_stepper cf4-2, the dense action, 5 x 5 blocks, step 2.6 (#12 1.1): op 36's blocks and fields, the exponentials' norms 2.50 and 4.00 | 12 |
!<
!< Timing as in selah_bench_kernels: an unreported pass of every operation, then PASSES passes with the order of each
!< pair alternated; each operation 3 warm-up launches and the median of 7 trials of 20 launches, `!$acc wait` before
!< the clock is read (system_clock, never cpu_time).
!<
!< Work-precision mode (#18 1.4): `selah_bench_stepper NB PASSES wp` runs only the comparison of euler-ex-6,
!< midpoint-ex-6, midpoint-ex-8, butcher-6 and cooper-verner-8 (Butcher form) on the logistic equation
!< u' = lambda u (1 - u), u(0) = 1/2, lambda = 5 + 5 mod(b + i + j + k + v, 7) / 7 per value, to t = 1 (exact
!< u = 1 / (1 + exp(-lambda))): per scheme the smallest step count n of the grid round(2^(m/4)) whose largest error is
!< at most 1e-6, 1e-9, 1e-12 and n*, the step count at which the error meets it exactly (log-log interpolation between
!< the grid's bracketing counts), the time of a step with the residual (median of 7 trials of 20 steps, the median over
!< PASSES passes) and the time to each accuracy, n* times it; and the time of a step without the residual (the
!< integrator alone, as the other operations), against notes/extrapolation.md's estimate for euler-ex-6 (14 ms).
!<
!< Usage: selah_bench_stepper [NB [PASSES [wp]]]
use, intrinsic :: iso_c_binding, only : c_loc, c_f_pointer
use fundal, only : dev_alloc, dev_assign_to_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use penf, only : I4P, I8P, R8P
use selah
use adam_fnl_rk_kernels
use adam_flume_rk_residual
implicit none
integer(I4P), parameter :: NV=5, NI=16, NJ=16, NK=16, NGC=3, WARM=3, TRIALS=7, LAUNCHES=20, NOPS=51
real(R8P),    parameter :: DT=1.e-3_R8P
real(R8P),    parameter :: HK = 0.02_R8P     !< Op 37's step: h max(lambda) = 1.94.
! #12 1.1: op 51 is op 36 on the same blocks with the step HM: its exponentials' X = h (a_j1 A_1 + a_j2 A_2) have
! ||X||_1 = 0.961 h and 1.539 h (A_k = (w - v) (1 + k) / 10, cf4-2's a), 2.50 and 4.00 at HM, 0.96e-3 and 1.54e-3 at op 36's DT
real(R8P),    parameter :: HM = 2.6_R8P
! op 37's accesses per step, from its Krylov iterations (K per exponential, one sub-step each, measured at the start:
! 13 with 256 blocks, lambda up to 97; 11 with 2, lambda up to 51): the norm (1); per exponential v_1 = q / beta (2),
! iteration i: the caller's rotation (2), the i + 1 sums (2 i + 2), the subtraction (i + 2), the normalisation (2):
! 3 i + 8, then q = sum c_l v_l (K + 1); the table's entry below is the host's, replaced by the measured one
integer(I4P), parameter :: KRYLOV_ITERS = 11_I4P
integer(I4P), parameter :: KRYLOV_FIELDS = 1 + 2 * (2 + (3 * KRYLOV_ITERS * (KRYLOV_ITERS + 1)) / 2 + 8 * KRYLOV_ITERS + &
                                                    KRYLOV_ITERS + 1)
character(*), parameter :: OP_NAME(NOPS) = [character(48) :: &
                           'ADAM SSP(5,4) step',                               &
                           'ADAM FLUME SSP(5,4) step + residual kernel',       &
                           'SELAH stepper SSP(5,4) Butcher',                   &
                           'SELAH stepper SSP(5,4) Butcher + dq fused',        &
                           'SELAH SSP(5,4) + dq, stage 1 on q (kernels)',      &
                           'SELAH stepper SSP(10,4) Butcher',                  &
                           'SELAH stepper SSP(10,4) Ketcheson 2 registers',    &
                           'SELAH SSP(5,4) + dq (kernels, the control of 5)',  &
                           'stage state of stage 1 (no register): u = q + 0',  &
                           'copy u = q',                                       &
                           'SELAH stepper SSP(5,4) + dq, stages_on_q',         &
                           'SELAH stepper leapfrog',                           &
                           'SELAH stepper leapfrog-raw',                       &
                           'SELAH stepper ab-3 multistep',                     &
                           'SELAH stepper bdf-2, 3 fixed-point iterations',    &
                           'SELAH stepper dopri-54 step_error, scalar tol',    &
                           'SELAH stepper dopri-54 step_error, tol per comp',  &
                           'SELAH stepper ssp-43 two-register + estimate',     &
                           'SELAH stepper ssp-43 Butcher + step_error',        &
                           'SELAH stepper dopri-853 step_error (first)',       &
                           'SELAH stepper dopri-853 step_error, second',      &
                           'SELAH stepper dopri-54 dense_output',             &
                           'SELAH stepper dopri-54 hermite_output',           &
                           'SELAH stepper dopri-54 step_constraint',          &
                           'newton_solver block 5x5 update',                  &
                           'newton_solver diagonal perturb + update',         &
                           'anderson_mixing residual, 8 differences',         &
                           'newton_krylov GMRES(16), per Krylov iteration',   &
                           'nordsieck Adams 12, a step',                      &
                           'nordsieck Adams 5, a step',                       &
                           'nordsieck error_sums, q = 5',                     &
                           'nordsieck set_step, q = 12',                      &
                           'nystrom rkn-64, a step',                          &
                           'stormer-8, a step',                               &
                           'cowell-4, a step (2 stages)',                     &
                           'magnus cf4-2 dense 5 x 5, a step',                &
                           'magnus cf4-2 Krylov, a step',                     &
                           'SELAH stepper alexander-3, 2 Newton 5x5 / stage',  &
                           'kernels alexander-3, the same by hand',           &
                           'SELAH stepper kc-ark-3, 2 Newton 5x5 / stage',     &
                           'kernels kc-ark-3, the same by hand',              &
                           'SELAH stepper lsrk-54 Williamson 2N',             &
                           'SELAH stepper kcl-54-2r KCL 2R+ + estimate',      &
                           'SELAH stepper rdpk-54-3s 3S* + estimate',        &
                           'SELAH stepper rkc2-16 RKC',                      &
                           'SELAH stepper lssp-5 linear SSP 2R',             &
                           'SELAH stepper dopri-54 step, fsal=.true.',       &
                           'SELAH stepper ab-3 dense_output',                &
                           'newton_solver block 5x5 update, V_FIRST',        &
                           'SELAH stepper SSP(5,4) Butcher, queue 1',        &
                           'magnus cf4-2 dense 5 x 5, norm 4, a step']
integer(I4P), parameter :: OP_FIELDS(NOPS) = [47, 53, 27, 28, 26, 77, 39, 28, 2, 2, 26, 5, 5, 5, 15, 7, 7, &
                                               26, 25, 9, 9, 8, 8, 8, 9, 8, 43, 42, 58, 30, 5, 26, &
                                               43, 12, 15, 12, KRYLOV_FIELDS, 83, 89, 99, 105, 25, 58, 83, 98, &
                                               29, 41, 5, 9, 27, 12]
integer(I4P), parameter :: NK_CYCLE = 16_I4P !< GMRES's cycle in op 27.
integer(I4P)            :: nb
real(R8P), pointer      :: q_d(:,:,:,:,:)=>null(), r_d(:,:,:,:,:)=>null(), dq_d(:,:,:,:,:)=>null()
real(R8P), pointer      :: u_d(:,:,:,:,:)=>null()
real(R8P), pointer      :: q_rk_d(:,:,:,:,:,:)=>null(), reg54_d(:,:,:,:,:,:)=>null(), reg104_d(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: reg2_d(:,:,:,:,:,:)=>null(), regl_d(:,:,:,:,:,:)=>null(), regr_d(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: regab_d(:,:,:,:,:,:)=>null(), regbd_d(:,:,:,:,:,:)=>null(), regdp_d(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: reg43l_d(:,:,:,:,:,:)=>null(), reg43b_d(:,:,:,:,:,:)=>null(), reg853_d(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: alph_d(:,:)=>null(), beta_d(:)=>null(), at_d(:,:)=>null()
real(R8P), pointer      :: regdo_d(:,:,:,:,:,:)=>null(), jac_d(:,:,:,:,:,:)=>null(), y_d(:,:,:,:,:)=>null()
real(R8P), pointer      :: yp_d(:,:,:,:,:)=>null(), rp_d(:,:,:,:,:)=>null(), lam_d(:,:,:,:,:)=>null()
real(R8P), pointer      :: yk_d(:,:,:,:,:)=>null(), rk_d(:,:,:,:,:)=>null(), sums(:)
type(stepper)           :: stdo
type(newton_solver)     :: nwb, nwd
type(anderson_mixing)   :: aa
type(newton_krylov)     :: gm
! #13 4.2: the implicit and IMEX steps, through the stepper and by hand
type(stepper)           :: stdk, stim
real(R8P), pointer      :: regdk_d(:,:,:,:,:,:)=>null(), regim_d(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: atdk_d(:,:)=>null(), bdk_d(:)=>null(), atim_d(:,:)=>null(), bim_d(:)=>null()
type(butcher_tableau)   :: btdk, btim
type(nordsieck_stepper) :: nd12, nd5
type(nystrom_stepper)   :: ny64
type(stormer_stepper)   :: sm8, cw4
type(magnus_stepper)    :: mgd, mgk
real(R8P), pointer      :: mqd_d(:,:,:,:,:)=>null(), mqk_d(:,:,:,:,:)=>null(), blk(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: mx(:,:,:,:,:)=>null(), my(:,:,:,:,:)=>null()
integer(I4P)            :: mg_iterations, mg_k
integer(I4P)            :: accesses(NOPS) !< OP_FIELDS, op 37's from the iterations measured.
real(R8P), pointer      :: pv_d(:,:,:,:,:)=>null()
real(R8P)               :: nsums(5)
real(R8P)               :: dmax, ratio_c
real(R8P), pointer      :: pu(:,:,:,:,:), pr(:,:,:,:,:)
type(butcher_tableau)   :: bt54, bt104
type(box)               :: bx
type(stepper)           :: st54, st104, stk, stq, stl, str, stab, stbd, stdp, st43l, st43b, st853
type(stepper)           :: st2n, stkcl, st3s, strkc !< #14's low-storage forms, their 2N reference, the RKC form.
real(R8P), pointer      :: reg2n_d(:,:,:,:,:,:)=>null(), regkcl_d(:,:,:,:,:,:)=>null(), reg3s_d(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: regrkc_d(:,:,:,:,:,:)=>null() !< The RKC form's 5 registers, borrowed from reg54_d.
! #15 1.1: the linear-SSP form, an FSAL step, ab-3's dense output, and op 25 in LAYOUT_V_FIRST (its fields the same
! memory seen components first; op 36's twin in LAYOUT_V_FIRST is selah_bench_kernels': its 10 more fields would not
! fit the A30 here, job 1372972 lost newton_krylov's registers again)
type(stepper)           :: stls, stfs
type(box)               :: bxf
type(box)               :: bxq !< #15 4.3: bx on OpenACC queue 1 (op 50).
real(R8P), pointer      :: regls_d(:,:,:,:,:,:)=>null(), regfs_d(:,:,:,:,:,:)=>null(), jacf(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: dqf(:,:,:,:,:)=>null(), rf(:,:,:,:,:)=>null(), yf(:,:,:,:,:)=>null()
real(R8P)               :: e_max, e_sum
integer(I8P)            :: e_cells
real(R8P)               :: cells, t(NOPS), ratio
character(32)           :: arg
integer(I4P)            :: ierr, passes, pass, op

nb = 256 ; passes = 3
if (command_argument_count() > 0) then
   call get_command_argument(1, arg) ; read(arg, *) nb
endif
if (command_argument_count() > 1) then
   call get_command_argument(2, arg) ; read(arg, *) passes
endif
#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
bt54 = butcher(SCHEME_SSP_54) ; bt104 = butcher(SCHEME_SSP_104)
bx = box_interior(LAYOUT_V_LAST, NV, NI, NJ, NK, NGC, nb)
cells = real(NI, R8P) * NJ * NK * nb * NV ! updated values per field
if (command_argument_count() > 2) then
   call get_command_argument(3, arg)
   if (trim(arg) == 'wp') then
      call work_precision
      stop
   endif
endif
call field(q_d, 1._R8P) ; call field(r_d, 0.5_R8P) ; call field(dq_d, 0._R8P) ; call field(u_d, 0._R8P)
call registers(q_rk_d, bt54%stages) ; call registers(reg54_d, bt54%stages + 1_I4P)
call registers(reg104_d, bt104%stages + 1_I4P) ; call registers(reg2_d, 2_I4P)
call dev_assign_to_device(dst=alph_d, src=bt54%a) ; call dev_assign_to_device(dst=beta_d, src=bt54%b)
call dev_assign_to_device(dst=at_d, src=transpose(bt54%a)) ! column s = row s of A, contiguous
call st54%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=reg54_d)
call st104%initialize(SCHEME_SSP_104, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=reg104_d)
call stk%initialize(SCHEME_SSP_104, FORM_KETCHESON_2R, lb=lbound(q_d), ub=ubound(q_d), registers=reg2_d)
call stq%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=reg54_d, stages_on_q=.true.)
call registers(regl_d, 2_I4P) ; call registers(regr_d, 2_I4P)
call stl%initialize(SCHEME_LEAPFROG, FORM_LEAPFROG, lb=lbound(q_d), ub=ubound(q_d), registers=regl_d)
call str%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=lbound(q_d), ub=ubound(q_d), registers=regr_d)
call registers(regab_d, registers_needed('ab-3', FORM_MULTISTEP))
call stab%initialize('ab-3', FORM_MULTISTEP, lb=lbound(q_d), ub=ubound(q_d), registers=regab_d)
call registers(regbd_d, registers_needed('bdf-2', FORM_MULTISTEP))
call stbd%initialize('bdf-2', FORM_MULTISTEP, lb=lbound(q_d), ub=ubound(q_d), registers=regbd_d, iterations=3_I4P)
call registers(regdp_d, registers_needed(SCHEME_DOPRI_54, FORM_BUTCHER))
call stdp%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=regdp_d)
call registers(reg43l_d, registers_needed(SCHEME_SSP_43, FORM_SHU_OSHER_2R))
call st43l%initialize(SCHEME_SSP_43, FORM_SHU_OSHER_2R, lb=lbound(q_d), ub=ubound(q_d), registers=reg43l_d, &
                      fused_start=.true.) ! #15 2.5: the bench's caller leaves q untouched in stage 1
call registers(reg43b_d, registers_needed(SCHEME_SSP_43, FORM_BUTCHER))
call st43b%initialize(SCHEME_SSP_43, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=reg43b_d)
! #14 G2: the 2N reference and the KCL and 3S* forms borrow op 3's registers (6 fields hold their 2 and 4): 10 more
! fields would not fit the A30 beside the others (job 1372700: newton_krylov's registers then failed, as 1371902's);
! each form writes every register before it reads it within a step
reg2n_d(lbound(reg54_d,1):,lbound(reg54_d,2):,lbound(reg54_d,3):,lbound(reg54_d,4):,lbound(reg54_d,5):,1:) => &
   reg54_d(:,:,:,:,:,1:registers_needed(SCHEME_LSRK_54, FORM_WILLIAMSON_2N))
call st2n%initialize(SCHEME_LSRK_54, FORM_WILLIAMSON_2N, lb=lbound(q_d), ub=ubound(q_d), registers=reg2n_d)
regkcl_d(lbound(reg54_d,1):,lbound(reg54_d,2):,lbound(reg54_d,3):,lbound(reg54_d,4):,lbound(reg54_d,5):,1:) => &
   reg54_d(:,:,:,:,:,1:registers_needed(SCHEME_KCL_54_2R, FORM_KCL_2R))
call stkcl%initialize(SCHEME_KCL_54_2R, FORM_KCL_2R, lb=lbound(q_d), ub=ubound(q_d), registers=regkcl_d)
reg3s_d(lbound(reg54_d,1):,lbound(reg54_d,2):,lbound(reg54_d,3):,lbound(reg54_d,4):,lbound(reg54_d,5):,1:) => &
   reg54_d(:,:,:,:,:,1:registers_needed(SCHEME_RDPK_54_3S, FORM_KETCHESON_3S))
call st3s%initialize(SCHEME_RDPK_54_3S, FORM_KETCHESON_3S, lb=lbound(q_d), ub=ubound(q_d), registers=reg3s_d)
regrkc_d(lbound(reg54_d,1):,lbound(reg54_d,2):,lbound(reg54_d,3):,lbound(reg54_d,4):,lbound(reg54_d,5):,1:) => &
   reg54_d(:,:,:,:,:,1:registers_needed('rkc2-16', FORM_RKC))
call strkc%initialize('rkc2-16', FORM_RKC, lb=lbound(q_d), ub=ubound(q_d), registers=regrkc_d)
call registers(reg853_d, registers_needed(SCHEME_DOPRI_853, FORM_BUTCHER))
call st853%initialize(SCHEME_DOPRI_853, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=reg853_d)
call st853%begin_step(bx, q_d) ! its stages, the residuals left in the registers: its two step_error read them
do op=1, st853%stages()
   call st853%begin_stage(op, bx, DT, q_d) ; call st853%end_stage(op, bx, DT, q_d)
enddo
call stdp%begin_step(bx, q_d) ! the stages of one step, the residuals left in the registers: step_error reads them
do op=1, stdp%stages()
   call stdp%begin_stage(op, bx, DT, q_d) ; call stdp%end_stage(op, bx, DT, q_d)
enddo
! #11 phases 3-4: a finished dopri-54 step for the dense outputs; the solvers' fields
call registers(regdo_d, registers_needed(SCHEME_DOPRI_54, FORM_BUTCHER))
call stdo%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=regdo_d)
call field(y_d, 1._R8P)
call drive(stdo, .false.) ! q_d advanced once: dense_output and hermite_output read this step
call registers(jac_d, NV) ; call field(yp_d, 1._R8P) ; call field(rp_d, 0.5_R8P)
call nwb%initialize(NEWTON_BLOCK) ; call nwd%initialize(NEWTON_DIAGONAL)
call aa%initialize(8_I4P)
allocate(sums(aa%sums_size()))
call aa%start ; call aa%residual(bx, DT, dq_d, r_d, y_d, sums) ! its registers, allocated at the first call
call field(lam_d, 1._R8P) ; call field(yk_d, 1._R8P) ; call field(rk_d, 0._R8P)
call rates(lam_d)
call gm%initialize(m=NK_CYCLE, rtol=1.e-30_R8P, forcing=1.e-30_R8P, max_newton=huge(1_I4P))
call nd12%initialize(NORDSIECK_ADAMS, lb=lbound(q_d), ub=ubound(q_d)) ; call nd12%start(bx, DT, r_d, order=12_I4P)
call nd5%initialize(NORDSIECK_ADAMS, lb=lbound(q_d), ub=ubound(q_d), qmax=5_I4P) ; call nd5%start(bx, DT, r_d, order=5_I4P)
! #11 phase 6: the second-order steppers (their forces left as the registers hold them: the caller's work)
call field(pv_d, 0.5_R8P)
call ny64%initialize('rkn-64', lb=lbound(q_d), ub=ubound(q_d))
call sm8%initialize('stormer-8', lb=lbound(q_d), ub=ubound(q_d)) ; call sm8%resume
call cw4%initialize('cowell-4', lb=lbound(q_d), ub=ubound(q_d)) ; call cw4%resume
! #6: the Magnus steppers, the dense one's skew 5 x 5 blocks written once (at the nodes of a first step: the caller's
! work, not timed), the Krylov one's operator a rotation of the components (1, 2) and (3, 4) at the cells' lambda
call field(mqd_d, 1._R8P) ; call field(mqk_d, 1._R8P)
call mgd%initialize('cf4-2', lbound(q_d), ubound(q_d), MAGNUS_DENSE, ncomp=NV)
call mgd%begin_step(bx, DT, mqd_d)
do while (mgd%request() /= MAGNUS_DONE)
   blk => mgd%block_register() ; call skew_blocks(blk, real(mgd%node(), R8P))
   call mgd%advance(bx)
enddo
call mgk%initialize('cf4-2', lbound(q_d), ubound(q_d), MAGNUS_KRYLOV, skew=.true.)
! #13 4.2: alexander-3 (SDIRK3) and kc-ark-3 (ARK3), each implicit stage solved by the caller (iterations=0); their
! tableaux for the by-hand twins (kc-ark-3's interleaved as the stepper's registers are)
! their registers are ops 3's and 6's (ssp-54's 6 hold alexander-3's 5, ssp-104's 11 kc-ark-3's 10): 15 more fields
! did not fit the A30's 24 GB at 256 blocks beside the others, and newton_krylov's registers, allocated at its first
! start, then failed (job 1371902, an illegal address in its residual kernel)
btdk = butcher('alexander-3') ; btim = butcher('kc-ark-3')
regdk_d => reg54_d ; regim_d => reg104_d
call stdk%initialize('alexander-3', FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=regdk_d, iterations=0_I4P)
call stim%initialize('kc-ark-3', FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=regim_d, iterations=0_I4P)
call dev_assign_to_device(dst=atdk_d, src=transpose(btdk%a)) ; call dev_assign_to_device(dst=bdk_d, src=btdk%b)
block
   real(R8P) :: ati(8,4), bi(8)
   ati(1::2,:) = transpose(btim%a) ; ati(2::2,:) = transpose(btim%a_im)
   bi(1::2) = btim%b ; bi(2::2) = btim%b_im
   call dev_assign_to_device(dst=atim_d, src=ati) ; call dev_assign_to_device(dst=bim_d, src=bi)
endblock
call magnus_krylov_step
mg_iterations = mgk%krylov
! #15 1.1: lssp-5 and the FSAL dopri-54 borrow the registers of ops 3 and 6 (each writes a register before reading it,
! the FSAL copy reads a finite value); op 49 sees the fields of op 25 components first
regls_d(lbound(reg54_d,1):,lbound(reg54_d,2):,lbound(reg54_d,3):,lbound(reg54_d,4):,lbound(reg54_d,5):,1:) => &
   reg54_d(:,:,:,:,:,1:registers_needed('lssp-5', FORM_LINEAR_SSP_2R))
call stls%initialize('lssp-5', FORM_LINEAR_SSP_2R, lb=lbound(q_d), ub=ubound(q_d), registers=regls_d)
regfs_d(lbound(reg104_d,1):,lbound(reg104_d,2):,lbound(reg104_d,3):,lbound(reg104_d,4):,lbound(reg104_d,5):,1:) => &
   reg104_d(:,:,:,:,:,1:registers_needed(SCHEME_DOPRI_54, FORM_BUTCHER))
call stfs%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=regfs_d, fsal=.true.)
bxf = box_interior(LAYOUT_V_FIRST, NV, NI, NJ, NK, NGC, nb)
bxq = box_on(bx, queue=1_I4P)
dqf => first(dq_d) ; rf => first(r_d) ; yf => first(y_d) ; jacf => first_columns(jac_d, NV)

print '(A,I0,A,F7.1,A)', 'blocks ', nb, ', field ', 8._R8P*NV*(NI+2*NGC)*(NJ+2*NGC)*(NK+2*NGC)*nb/1.e6_R8P, ' MB'
print '(A,F6.3,A,F6.3)', 'SSP coefficients: SSP(5,4) ', bt54%ssp_coefficient, ', SSP(10,4) ', bt104%ssp_coefficient
accesses = OP_FIELDS
mg_k = mg_iterations / 2_I4P
accesses(37) = 1 + 2 * (2 + (3 * mg_k * (mg_k + 1)) / 2 + 8 * mg_k + mg_k + 1)
print '(A,I0,A,I0,A)', 'magnus Krylov: ', mg_iterations, ' iterations a step (', accesses(37), ' accesses)'
do op=1, NOPS ! an unreported pass of every operation first (see selah_bench_kernels)
   t(op) = timed(op)
enddo
do pass=1, passes
   print '(A,I0,A)', 'pass ', pass, merge(' (SELAH timed first)', ' (ADAM timed first) ', mod(pass, 2) == 1)
   if (mod(pass, 2) == 1) then
      do op=NOPS, 1, -1
         t(op) = timed(op)
      enddo
   else
      do op=1, NOPS
         t(op) = timed(op)
      enddo
   endif
   print '(A)', '| operation | accesses | time [ms] | GB/s |'
   print '(A)', '|---|---|---|---|'
   do op=1, NOPS
      print '(A,I0,A,F9.3,A,F8.1,A)', '| '//trim(OP_NAME(op))//' | ', accesses(op), ' | ', t(op), ' | ', &
            real(accesses(op), R8P) * 8._R8P * cells / (t(op) * 1.e-3_R8P) / 1.e9_R8P, ' |'
   enddo
   print '(A)', '| pair | access ratio | time ratio | time / access |'
   print '(A)', '|---|---|---|---|'
   call pair_out('SELAH + dq / ADAM FLUME', 4, 2)
   call pair_out('SELAH / ADAM', 3, 1)
   call pair_out('SELAH kernels / SELAH stepper, + dq', 8, 4)
   call pair_out('SELAH stage 1 on q / SELAH + dq, kernels', 5, 8)
   call pair_out('Ketcheson / Butcher SSP(10,4)', 7, 6)
   call pair_out('stage 1 stage state / copy', 9, 10)
   call pair_out('stepper stages_on_q / stepper, + dq', 11, 4)
   call pair_out('stepper stages_on_q / kernels stage 1 on q', 11, 5)
   call pair_out('stepper / kernels, alexander-3 + Newton', 38, 39)
   call pair_out('stepper / kernels, kc-ark-3 + Newton', 40, 41)
   call pair_out('Newton block 5x5, V_FIRST / V_LAST', 49, 25)
   call pair_out('SSP(5,4) Butcher on queue 1 / synchronous', 50, 3)
   call pair_out('magnus dense, norm 4 / norm 1e-3', 51, 36)
   ! equal simulated time, dt proportional to the SSP coefficient: steps per unit time scale as 1/C
   ratio = (t(7) / bt104%ssp_coefficient) / (t(3) / bt54%ssp_coefficient)
   print '(A,F6.3,A,F6.3,A,F6.3)', 'equal simulated time, SSP(10,4) Ketcheson / SSP(5,4) Butcher: integrator ', ratio, &
         ' (accesses ', (39._R8P / bt104%ssp_coefficient) / (27._R8P / bt54%ssp_coefficient), &
         '), residual evaluations ', (10._R8P / bt104%ssp_coefficient) / (5._R8P / bt54%ssp_coefficient)
enddo

contains
   subroutine pair_out(name, a, b)
   !< One row: access ratio, time ratio, and their quotient (1 when the time follows the accesses).
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: a, b
   real(R8P)                :: ra, rt

   ra = real(accesses(a), R8P) / accesses(b) ; rt = t(a) / t(b)
   print '(A,F6.3,A,F6.3,A,F6.3,A)', '| '//name//' | ', ra, ' | ', rt, ' | ', rt / ra, ' |'
   endsubroutine pair_out

   function first(a_d) result(p)
   !< The field a_d seen in LAYOUT_V_FIRST, (v, i, j, k, b) with the same bounds per dimension (the same memory).
   real(R8P), pointer, intent(in) :: a_d(:,:,:,:,:)
   real(R8P), pointer             :: p(:,:,:,:,:), f(:,:,:,:,:)

   call c_f_pointer(c_loc(a_d(1,1-NGC,1-NGC,1-NGC,1)), f, [NV, NI+2*NGC, NJ+2*NGC, NK+2*NGC, nb])
   p(1:,1-NGC:,1-NGC:,1-NGC:,1:) => f
   endfunction first

   function first_columns(a_d, n) result(p)
   !< n registers a_d seen in LAYOUT_V_FIRST, as first() sees a field.
   real(R8P), pointer, intent(in) :: a_d(:,:,:,:,:,:)
   integer(I4P),       intent(in) :: n
   real(R8P), pointer             :: p(:,:,:,:,:,:), f(:,:,:,:,:,:)

   call c_f_pointer(c_loc(a_d(1,1-NGC,1-NGC,1-NGC,1,1)), f, [NV, NI+2*NGC, NJ+2*NGC, NK+2*NGC, nb, n])
   p(1:,1-NGC:,1-NGC:,1-NGC:,1:,1:) => f
   endfunction first_columns

   subroutine field(a_d, v)
   !< A device field, initialised to v.
   real(R8P), pointer, intent(inout) :: a_d(:,:,:,:,:)
   real(R8P),          intent(in)    :: v
   integer(I4P)                      :: ierr

   call dev_alloc(fptr_dev=a_d, ubounds=[nb, NI+NGC, NJ+NGC, NK+NGC, NV], &
                  lbounds=[1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P], init_value=v, ierr=ierr)
   if (ierr /= 0) error stop 'selah_bench_stepper: dev_alloc failed'
   endsubroutine field

   subroutine registers(a_d, n)
   !< n device registers with the field's bounds, initialised to 0.25.
   real(R8P), pointer, intent(inout) :: a_d(:,:,:,:,:,:)
   integer(I4P),       intent(in)    :: n
   integer(I4P)                      :: ierr

   call dev_alloc(fptr_dev=a_d, ubounds=[nb, NI+NGC, NJ+NGC, NK+NGC, NV, n], &
                  lbounds=[1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P, 1_I4P], init_value=0.25_R8P, ierr=ierr)
   if (ierr /= 0) error stop 'selah_bench_stepper: dev_alloc failed'
   endsubroutine registers

   subroutine nordsieck_step(nd)
   !< One step of the Nordsieck form, the residual left in its register (the caller's work).
   type(nordsieck_stepper), intent(inout) :: nd
   integer(I4P)                           :: k

   if (nd%in_step) call nd%reject_step(bx)
   call nd%begin_step(bx, q_d)
   do k=1, nd%stages()
      call nd%begin_stage(k, bx) ; call nd%end_stage(k)
   enddo
   call nd%finish_step(bx, q_d)
   endsubroutine nordsieck_step

   subroutine nystrom_step
   !< One rkn-64 step on (q, p), the forces left in the registers (the caller's work).
   integer(I4P) :: k

   call ny64%begin_step
   do k=1, ny64%stages()
      call ny64%begin_stage(k, bx, DT, u_d, pv_d) ; call ny64%end_stage(k)
   enddo
   call ny64%finish_step(bx, DT, u_d, pv_d)
   endsubroutine nystrom_step

   subroutine stormer_step(sm)
   !< One step of a Stormer or Cowell scheme, the forces left in the ring (the caller's work).
   type(stormer_stepper), intent(inout) :: sm
   integer(I4P)                         :: k

   call sm%begin_step
   do k=1, sm%stages()
      call sm%begin_stage(k, bx, DT, u_d) ; call sm%end_stage(k)
   enddo
   call sm%finish_step(bx, DT, u_d)
   endsubroutine stormer_step

   subroutine rates(lam)
   !< lambda = 1 + mod(i + j + k + b, 97): 97 distinct rates over the cells (GMRES needs its whole cycle).
   real(R8P), intent(inout) :: lam(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   integer(I4P)             :: b, i, j, k, v

   !$acc parallel loop collapse(5) DEVICEVAR(lam)
   do v=1, NV
      do k=1, NK
         do j=1, NJ
            do i=1, NI
               do b=1, nb
                  lam(b,i,j,k,v) = 1._R8P + mod(b + i + j + k, 97)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine rates

   subroutine magnus_krylov_step
   !< One cf4-2 step of the Krylov action, the caller's operator a rotation, its sums one box's (no reduction to do).
   integer(I4P) :: k
   real(R8P)    :: w

   call mgk%begin_step(bx, HK, mqk_d)
   do while (mgk%request() /= MAGNUS_DONE)
      if (mgk%request() == MAGNUS_APPLY) then
         w = 0._R8P
         do k=1, mgk%nodes()
            w = w + mgk%weight(mgk%exponential(), k)
         enddo
         mx => mgk%apply_in() ; my => mgk%apply_out()
         call rotate(mx, my, lam_d, w)
      endif
      call mgk%advance(bx)
   enddo
   endsubroutine magnus_krylov_step

   subroutine rotate(x, y, lam, w)
   !< The caller's operator of op 37: y = w lambda R x, R the rotation of the components (1, 2) and (3, 4).
   real(R8P), intent(in)    :: x(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(inout) :: y(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(in)    :: lam(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(in)    :: w
   integer(I4P)             :: b, i, j, k

   !$acc parallel loop collapse(4) DEVICEVAR(x, y, lam)
   do k=1, NK
      do j=1, NJ
         do i=1, NI
            do b=1, nb
               y(b,i,j,k,1) = -w * lam(b,i,j,k,1) * x(b,i,j,k,2)
               y(b,i,j,k,2) = w * lam(b,i,j,k,1) * x(b,i,j,k,1)
               y(b,i,j,k,3) = -w * lam(b,i,j,k,1) * x(b,i,j,k,4)
               y(b,i,j,k,4) = w * lam(b,i,j,k,1) * x(b,i,j,k,3)
               y(b,i,j,k,5) = 0._R8P
            enddo
         enddo
      enddo
   enddo
   endsubroutine rotate

   subroutine skew_blocks(blk, node)
   !< Op 36's blocks: A_vw = (w - v) (1 + node) / 10, skew-symmetric, in every cell.
   real(R8P), intent(inout) :: blk(1:,1-NGC:,1-NGC:,1-NGC:,1:,1:)
   real(R8P), intent(in)    :: node
   integer(I4P)             :: b, i, j, k, v, w

   !$acc parallel loop collapse(6) DEVICEVAR(blk)
   do w=1, NV
      do v=1, NV
         do k=1, NK
            do j=1, NJ
               do i=1, NI
                  do b=1, nb
                     blk(b,i,j,k,v,w) = (w - v) * (1._R8P + node) / 10._R8P
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine skew_blocks

   subroutine work_precision
   !< #18 1.4: the work-precision comparison (see the header).
   integer(I4P), parameter :: NSCH = 5, NTGT = 3
   character(SCHEME_NAME_LEN), parameter :: WP_SCHEMES(NSCH) = [character(SCHEME_NAME_LEN) :: SCHEME_EULER_EX_6, &
                                                               SCHEME_MIDPOINT_EX_6, SCHEME_MIDPOINT_EX_8, &
                                                               SCHEME_BUTCHER_6, SCHEME_COOPER_VERNER_8]
   real(R8P),    parameter :: TARGETS(NTGT) = [1.e-6_R8P, 1.e-9_R8P, 1.e-12_R8P]
   real(R8P), pointer      :: regwp_d(:,:,:,:,:,:)=>null(), rw(:,:,:,:,:,:)=>null()
   type(stepper)           :: sw
   real(R8P)               :: tfull(passes), tint(passes), tf, ti, err, errn(NTGT), nstar(NTGT), eprev
   integer(I4P)            :: s, m, n, ntg(NTGT), g, p, nprev

   call field(q_d, 0.5_R8P)
   call registers(regwp_d, 18_I4P) ! midpoint-ex-8's 17 stages and q's register
   print '(A,I0,A,F7.1,A)', 'work-precision (#18 1.4): blocks ', nb, ', field ', &
         8._R8P*NV*(NI+2*NGC)*(NJ+2*NGC)*(NK+2*NGC)*nb/1.e6_R8P, ' MB'
   print '(A)', '| scheme | stages | step, integrator [ms] | step, with residual [ms] | ' // &
                'n, n* (1e-6) | time [ms] | n, n* (1e-9) | time [ms] | n, n* (1e-12) | time [ms] |'
   print '(A)', '|---|---|---|---|---|---|---|---|---|---|'
   do s=1, NSCH
      rw(lbound(regwp_d,1):,lbound(regwp_d,2):,lbound(regwp_d,3):,lbound(regwp_d,4):,lbound(regwp_d,5):,1:) => &
         regwp_d(:,:,:,:,:,1:registers_needed(trim(WP_SCHEMES(s)), FORM_BUTCHER))
      call sw%initialize(trim(WP_SCHEMES(s)), FORM_BUTCHER, lb=lbound(q_d), ub=ubound(q_d), registers=rw)
      ntg = 0 ; errn = 0._R8P ; nprev = 0 ; eprev = huge(1._R8P) ; nstar = 0._R8P
      do m=0, 48 ! the step counts round(2^(m/4)), up to 4096
         n = nint(2._R8P**(m / 4._R8P), I4P)
         if (n == nprev) cycle
         err = logistic_error(sw, n)
         do g=1, NTGT
            if (ntg(g) == 0 .and. err <= TARGETS(g)) then
               ntg(g) = n ; errn(g) = err
               if (nprev > 0 .and. eprev < huge(1._R8P) .and. eprev > err) then ! log-log between the bracket
                  nstar(g) = nprev * exp(log(real(n, R8P) / nprev) * log(eprev / TARGETS(g)) / log(eprev / err))
               else
                  nstar(g) = n
               endif
            endif
         enddo
         nprev = n ; eprev = err
         if (all(ntg > 0)) exit
      enddo
      do p=1, passes
         tfull(p) = step_time(sw, .true.) ; tint(p) = step_time(sw, .false.)
      enddo
      tf = median(tfull) ; ti = median(tint)
      print '(A,I0,A,F9.3,A,F9.3,3(A,I0,A,F7.1,A,F10.2),A)', '| '//trim(WP_SCHEMES(s))//' | ', sw%stages(), ' | ', ti, &
            ' | ', tf, (' | ', ntg(g), ', ', nstar(g), ' | ', nstar(g) * tf, g=1, NTGT), ' |'
      call sw%destroy
   enddo
   endsubroutine work_precision

   function logistic_error(sw, n) result(err)
   !< n steps of 1/n from u = 1/2 to t = 1 of the logistic equation; the largest error against the exact solution.
   type(stepper), intent(inout) :: sw
   integer(I4P),  intent(in)    :: n
   real(R8P)                    :: err, h
   integer(I4P)                 :: step

   call set_field(q_d, 0.5_R8P)
   h = 1._R8P / n
   do step=1, n
      call logistic_step(sw, h)
   enddo
   err = logistic_max_error(q_d)
   endfunction logistic_error

   subroutine logistic_step(sw, h)
   !< One step of the logistic equation through the stepper, the residual evaluated at every stage.
   type(stepper), intent(inout) :: sw
   real(R8P),     intent(in)    :: h
   real(R8P), pointer           :: y(:,:,:,:,:)
   integer(I4P)                 :: k

   call sw%begin_step(bx, q_d)
   do k=1, sw%stages()
      call sw%begin_stage(k, bx, h, q_d)
      if (sw%stage_state_is_q(k)) then
         y => q_d
      else
         y => sw%stage_state()
      endif
      call logistic(y, sw%rhs_register())
      call sw%end_stage(k, bx, h, q_d)
   enddo
   call sw%finish_step(bx, h, q_d)
   endsubroutine logistic_step

   function step_time(sw, with_residual) result(ms)
   !< A step's time [ms]: 3 warm-up steps, the median of 7 trials of 20 steps (dt = 1/64), `!$acc wait` before the clock.
   type(stepper), intent(inout) :: sw
   logical,       intent(in)    :: with_residual
   real(R8P)                    :: ms, tt(TRIALS)
   integer(I8P)                 :: c0, c1, rate
   integer(I4P)                 :: k, l

   call set_field(q_d, 0.5_R8P)
   do l=1, WARM
      call wp_one(sw, with_residual)
   enddo
   !$acc wait
   do k=1, TRIALS
      call system_clock(c0, rate)
      do l=1, LAUNCHES
         call wp_one(sw, with_residual)
      enddo
      !$acc wait
      call system_clock(c1)
      tt(k) = real(c1 - c0, R8P) / real(rate, R8P) / LAUNCHES * 1.e3_R8P
   enddo
   ms = median(tt)
   endfunction step_time

   subroutine wp_one(sw, with_residual)
   !< One step of step_time: with the logistic residual at dt = 1/64, or the integrator alone (the residual left in its
   !< register, as the other operations).
   type(stepper), intent(inout) :: sw
   logical,       intent(in)    :: with_residual
   integer(I4P)                 :: k

   if (with_residual) then
      call logistic_step(sw, 1._R8P / 64._R8P)
   else
      call sw%begin_step(bx, q_d)
      do k=1, sw%stages()
         call sw%begin_stage(k, bx, DT, q_d) ; call sw%end_stage(k, bx, DT, q_d)
      enddo
      call sw%finish_step(bx, DT, q_d)
   endif
   endsubroutine wp_one

   subroutine set_field(u, v)
   !< u = v over the interior.
   real(R8P), intent(inout) :: u(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(in)    :: v
   integer(I4P)             :: b, i, j, k, w

   !$acc parallel loop collapse(5) DEVICEVAR(u)
   do w=1, NV
      do k=1, NK
         do j=1, NJ
            do i=1, NI
               do b=1, nb
                  u(b,i,j,k,w) = v
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine set_field

   subroutine logistic(u, r)
   !< The residual of the work-precision mode: r = lambda u (1 - u), lambda = 5 + 5 mod(b + i + j + k + v, 7) / 7.
   real(R8P), intent(in)    :: u(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(inout) :: r(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   integer(I4P)             :: b, i, j, k, v

   !$acc parallel loop collapse(5) DEVICEVAR(u, r)
   do v=1, NV
      do k=1, NK
         do j=1, NJ
            do i=1, NI
               do b=1, nb
                  r(b,i,j,k,v) = (5._R8P + 5._R8P * mod(b + i + j + k + v, 7) / 7._R8P) * u(b,i,j,k,v) * (1._R8P - u(b,i,j,k,v))
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine logistic

   function logistic_max_error(u) result(e)
   !< The largest |u - 1 / (1 + exp(-lambda))| over the interior (t = 1, u(0) = 1/2).
   real(R8P), intent(in) :: u(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P)             :: e
   integer(I4P)          :: b, i, j, k, v

   e = 0._R8P
   !$acc parallel loop collapse(5) reduction(max:e) DEVICEVAR(u)
   do v=1, NV
      do k=1, NK
         do j=1, NJ
            do i=1, NI
               do b=1, nb
                  e = max(e, abs(u(b,i,j,k,v) - 1._R8P / (1._R8P + exp(-(5._R8P + 5._R8P * mod(b + i + j + k + v, 7) / 7._R8P)))))
               enddo
            enddo
         enddo
      enddo
   enddo
   endfunction logistic_max_error

   subroutine decay(u, r, lam)
   !< The caller's residual of op 28: r = -lambda u over the interior.
   real(R8P), intent(in)    :: u(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(inout) :: r(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(in)    :: lam(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   integer(I4P)             :: b, i, j, k, v

   !$acc parallel loop collapse(5) DEVICEVAR(u, r, lam)
   do v=1, NV
      do k=1, NK
         do j=1, NJ
            do i=1, NI
               do b=1, nb
                  r(b,i,j,k,v) = -lam(b,i,j,k,v) * u(b,i,j,k,v)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine decay

   subroutine drive(st, with_dq)
   !< One step through the stepper, as a solver drives it; the caller's residual is left in the register.
   type(stepper), intent(inout) :: st
   logical,       intent(in)    :: with_dq
   integer(I4P)                 :: k

   call st%begin_step(bx, q_d)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, q_d)
      call st%end_stage(k, bx, DT, q_d)
   enddo
   if (with_dq) then
      call st%finish_step(bx, DT, q_d, dq=dq_d)
   else
      call st%finish_step(bx, DT, q_d)
   endif
   endsubroutine drive

   subroutine drive_box(st, b)
   !< drive(st, .false.) with the box b (#15 4.3: the box on a queue).
   type(stepper), intent(inout) :: st
   type(box),     intent(in)    :: b
   integer(I4P)                 :: k

   call st%begin_step(b, q_d)
   do k=1, st%stages()
      call st%begin_stage(k, b, DT, q_d)
      call st%end_stage(k, b, DT, q_d)
   enddo
   call st%finish_step(b, DT, q_d)
   endsubroutine drive_box

   subroutine implicit_step(st)
   !< One step of a DIRK or an IMEX pair through the stepper (#13 4.2), each implicit stage solved by 2 newton_solver
   !< 5 x 5 updates from E_i (the residual left in its register: the caller's work, not timed), the derivative recovered.
   type(stepper), intent(inout) :: st
   integer(I4P)                 :: k
   real(R8P), pointer           :: y(:,:,:,:,:), e(:,:,:,:,:), r(:,:,:,:,:)

   call st%begin_step(bx, q_d)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, q_d)
      if (.not. st%stage_needs_residual(k)) then ! an implicit stage: 2 Newton updates in place
         y => st%stage_state() ; e => st%explicit_part()
         r => st%rhs_implicit_register() ; if (.not. associated(r)) r => st%rhs_register()
         dmax = nwb%update(bx, DT * st%stage_gamma(k), e, r, y, jac=jac_d)
         dmax = nwb%update(bx, DT * st%stage_gamma(k), e, r, y, jac=jac_d)
      endif
      call st%end_stage(k, bx, DT, q_d)
   enddo
   call st%finish_step(bx, DT, q_d)
   endsubroutine implicit_step

   subroutine drive_err(st)
   !< One step of an embedded pair through the stepper with its error estimate, accepted: the stages, step_error,
   !< finish_step.
   type(stepper), intent(inout) :: st
   integer(I4P)                 :: k

   call st%begin_step(bx, q_d)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, q_d)
      call st%end_stage(k, bx, DT, q_d)
   enddo
   call st%step_error(bx, DT, q_d, 1.e-6_R8P, 1.e-3_R8P, e_max, e_sum, e_cells)
   call st%finish_step(bx, DT, q_d)
   endsubroutine drive_err

   subroutine launch(op)
   !< One step of operation op.
   integer(I4P), intent(in) :: op
   integer(I4P)             :: s

   select case(op)
   case(1, 2) ! ADAM: q copied into every stage, the stages in place, the residuals assigned, the update
      call rk_initialize_stages_dev(NI, NJ, NK, NGC, NV, nb, q_d, q_rk_d)
      do s=1, 5
         call rk_compute_stage_dev(NI, NJ, NK, NGC, NV, nb, s, DT, alph_d, q_rk_gpu=q_rk_d)
         call rk_assign_stage_dev(NI, NJ, NK, NGC, NV, nb, s, q_gpu=r_d, q_rk_gpu=q_rk_d)
      enddo
      call rk_update_q_dev(NI, NJ, NK, NGC, NV, nb, 5_I4P, DT, beta_d, q_rk_gpu=q_rk_d, q_gpu=q_d)
      if (op == 2) call compute_rk_ssp_residual_dev(NI, NJ, NK, NGC, NV, nb, 5_I4P, beta_d, q_rk_d, dq_d)
   case(3) ; call drive(st54, .false.)
   case(4) ; call drive(st54, .true.)
   case(5) ! stage 1 evaluated on q itself: stage states 2..5 from q, then the update with dq
      do s=2, 5
         call selah_stage_state(bx, s-1, DT, at_d(:,s), q_d, reg54_d(:,:,:,:,:,2:), u_d)
      enddo
      call selah_step_update(bx, 5_I4P, DT, beta_d, reg54_d(:,:,:,:,:,2:), q_d, dq=dq_d)
   case(6) ; call drive(st104, .false.)
   case(7) ; call drive(stk, .false.)
   case(9) ; call selah_stage_state(bx, 0_I4P, DT, at_d(:,1), q_d, reg54_d(:,:,:,:,:,2:), u_d)
   case(10); call selah_copy(bx, q_d, u_d)
   case(11); call drive(stq, .true.)
   case(12); call drive(stl, .false.)   ! the first launch is the start-up (ssp-22), in the unreported pass
   case(13); call drive(str, .false.)
   case(14); call drive(stab, .false.)  ! the first two launches are the start-up (ssp-22)
   case(15); call drive(stbd, .false.)  ! the first launch is the start-up (euler)
   case(16); call stdp%step_error(bx, DT, q_d, 1.e-6_R8P, 1.e-3_R8P, e_max, e_sum, e_cells)
   case(17); call stdp%step_error(bx, DT, q_d, [(1.e-6_R8P, s=1, NV)], [(1.e-3_R8P, s=1, NV)], e_max, e_sum, e_cells)
   case(18); call drive_err(st43l)
   case(19); call drive_err(st43b)
   case(20); call st853%step_error(bx, DT, q_d, 1.e-6_R8P, 1.e-3_R8P, e_max, e_sum, e_cells)
   case(21); call st853%step_error(bx, DT, q_d, 1.e-6_R8P, 1.e-3_R8P, e_max, e_sum, e_cells, second=.true.)
   case(22); call stdo%dense_output(0.5_R8P, bx, DT, q_d, u_d)
   case(23); call stdo%hermite_output(0.5_R8P, bx, DT, q_d, u_d)
   case(24); call stdp%step_constraint(bx, DT, q_d, [(CONSTRAINT_NONNEGATIVE, s=1, NV)], ratio_c)
   case(25); dmax = nwb%update(bx, DT, dq_d, r_d, y_d, jac=jac_d)
   case(26)
      call nwd%perturb(bx, y_d, yp_d)
      dmax = nwd%update(bx, DT, dq_d, r_d, y_d, rp=rp_d, yp=yp_d)
   case(27) ! the ring full: the sums over the 8 differences held
      aa%mk = 8_I4P ; aa%newest = 8_I4P ; aa%iterations = 5_I4P
      call aa%residual(bx, DT, dq_d, r_d, y_d, sums)
   case(29) ; call nordsieck_step(nd12)
   case(30) ; call nordsieck_step(nd5)
   case(31) ! the error sums of a finished stage loop (nd5 left inside its step for this operation)
      if (.not. nd5%in_step) then
         call nd5%begin_step(bx, q_d)
         do s=1, nd5%stages()
            call nd5%begin_stage(s, bx) ; call nd5%end_stage(s)
         enddo
      endif
      call nd5%error_sums(bx, q_d, 1.e-6_R8P, 1.e-3_R8P, nsums)
   case(32) ; call nd12%set_step(bx, merge(DT, 2._R8P * DT, nd12%h > DT)) ! alternately twice and half
   case(33) ; call nystrom_step
   case(34) ; call stormer_step(sm8)
   case(35) ; call stormer_step(cw4)
   case(36) ! the nodes (the blocks as the first step left them: the caller's work), then every exponential per cell
      call mgd%begin_step(bx, DT, mqd_d)
      do while (mgd%request() /= MAGNUS_DONE)
         call mgd%advance(bx)
      enddo
   case(51) ! op 36 at the step HM: the exponentials' norms 2.50 and 4.00 (two squarings at degree 8)
      call mgd%begin_step(bx, HM, mqd_d)
      do while (mgd%request() /= MAGNUS_DONE)
         call mgd%advance(bx)
      enddo
   case(37) ; call magnus_krylov_step
   case(38) ; call implicit_step(stdk)
   case(39) ! alexander-3 by hand: stage i's state, E_i saved, 2 updates, K_i recovered; the update
      do s=1, 3
         call selah_stage_state(bx, s-1_I4P, DT, atdk_d(:,s), q_d, regdk_d(:,:,:,:,:,2:), regdk_d(:,:,:,:,:,1))
         call selah_copy(bx, regdk_d(:,:,:,:,:,1), regdk_d(:,:,:,:,:,5))
         dmax = nwb%update(bx, DT * btdk%a(s,s), regdk_d(:,:,:,:,:,5), regdk_d(:,:,:,:,:,s+1), regdk_d(:,:,:,:,:,1), &
                           jac=jac_d)
         dmax = nwb%update(bx, DT * btdk%a(s,s), regdk_d(:,:,:,:,:,5), regdk_d(:,:,:,:,:,s+1), regdk_d(:,:,:,:,:,1), &
                           jac=jac_d)
         call selah_copy(bx, regdk_d(:,:,:,:,:,1), regdk_d(:,:,:,:,:,s+1))
         call selah_lincomb(bx, -1._R8P / (DT * btdk%a(s,s)), regdk_d(:,:,:,:,:,5), 1._R8P / (DT * btdk%a(s,s)), &
                            regdk_d(:,:,:,:,:,s+1))
      enddo
      call selah_step_update(bx, 3_I4P, DT, bdk_d, regdk_d(:,:,:,:,:,2:), q_d)
   case(40) ; call implicit_step(stim)
   case(41) ! kc-ark-3 by hand: stage 1 copied; stages 2..4 as op 39's over the interleaved registers; the update
      call selah_stage_state(bx, 0_I4P, DT, atim_d(:,1), q_d, regim_d(:,:,:,:,:,2:), regim_d(:,:,:,:,:,1))
      do s=2, 4
         call selah_stage_state(bx, 2_I4P*(s-1_I4P), DT, atim_d(:,s), q_d, regim_d(:,:,:,:,:,2:), regim_d(:,:,:,:,:,1))
         call selah_copy(bx, regim_d(:,:,:,:,:,1), regim_d(:,:,:,:,:,10))
         dmax = nwb%update(bx, DT * btim%a_im(s,s), regim_d(:,:,:,:,:,10), regim_d(:,:,:,:,:,2*s+1), &
                           regim_d(:,:,:,:,:,1), jac=jac_d)
         dmax = nwb%update(bx, DT * btim%a_im(s,s), regim_d(:,:,:,:,:,10), regim_d(:,:,:,:,:,2*s+1), &
                           regim_d(:,:,:,:,:,1), jac=jac_d)
         call selah_copy(bx, regim_d(:,:,:,:,:,1), regim_d(:,:,:,:,:,2*s+1))
         call selah_lincomb(bx, -1._R8P / (DT * btim%a_im(s,s)), regim_d(:,:,:,:,:,10), 1._R8P / (DT * btim%a_im(s,s)), &
                            regim_d(:,:,:,:,:,2*s+1))
      enddo
      call selah_step_update(bx, 8_I4P, DT, bim_d, regim_d(:,:,:,:,:,2:), q_d)
   case(28) ! one GMRES(16) cycle on R(U) = -lambda U (lambda from 1 to 97 over the cells), the forcing unreachable
      call gm%start(100._R8P, dq_d, yk_d, rk_d)
      do while (gm%krylov < NK_CYCLE .or. gm%request() /= NK_RESIDUAL)
         if (gm%request() == NK_RESIDUAL) then
            pu => gm%state_view() ; pr => gm%residual_view()
            call decay(pu, pr, lam_d)
         endif
         call gm%advance(bx)
      enddo
   case(8) ! op 4 without the stepper: stage states 1..5 from q, then the update with dq
      do s=1, 5
         call selah_stage_state(bx, s-1, DT, at_d(:,s), q_d, reg54_d(:,:,:,:,:,2:), u_d)
      enddo
      call selah_step_update(bx, 5_I4P, DT, beta_d, reg54_d(:,:,:,:,:,2:), q_d, dq=dq_d)
   case(42) ; call drive(st2n, .false.)
   case(43) ; call drive_err(stkcl)
   case(44) ; call drive_err(st3s)
   case(45) ; call drive(strkc, .false.)
   case(46) ; call drive(stls, .false.)
   case(47) ; call drive(stfs, .false.) ! an accepted step of an FSAL scheme: registers 2 and 8 swap roles (#15 2.3)
   case(48) ; call stab%dense_output(0.5_R8P, bx, DT, q_d, u_d) ! after op 14's steps (the first pass runs op 14 first)
   case(49) ; dmax = nwb%update(bxf, DT, dqf, rf, yf, jac=jacf)
   case(50) ; call drive_box(st54, bxq) ! timed() waits on every queue before it reads the clock
   endselect
   endsubroutine launch

   function timed(op) result(ms)
   !< Median over TRIALS of the time per launch [ms], after WARM launches.
   integer(I4P), intent(in) :: op
   real(R8P)                :: ms
   real(R8P)                :: tt(TRIALS)
   integer(I8P)             :: c0, c1, rate
   integer(I4P)             :: k, l

   do k=1, WARM
      call launch(op)
   enddo
   !$acc wait
   do k=1, TRIALS
      call system_clock(c0, rate)
      do l=1, LAUNCHES
         call launch(op)
      enddo
      !$acc wait
      call system_clock(c1)
      tt(k) = real(c1 - c0, R8P) / real(rate, R8P) / LAUNCHES * 1.e3_R8P
   enddo
   ms = median(tt)
   if (op == 28) ms = ms / NK_CYCLE ! per Krylov iteration
   endfunction timed

   pure function median(x) result(m)
   real(R8P), intent(in) :: x(:)
   real(R8P)             :: m, s(size(x)), tmp
   integer(I4P)          :: i, j

   s = x
   do i=2, size(s)
      tmp = s(i) ; j = i - 1
      do while (j >= 1)
         if (s(j) <= tmp) exit
         s(j+1) = s(j) ; j = j - 1
      enddo
      s(j+1) = tmp
   enddo
   m = s((size(s)+1)/2)
   endfunction median
endprogram selah_bench_stepper
