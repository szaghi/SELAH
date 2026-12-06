!< SELAH test: the IMEX (additive) Runge–Kutta stages of the stepper (#13, step 3.1).

#include "fundal.H"
program selah_test_imex
!< SELAH test: the IMEX (additive) Runge–Kutta stages of the stepper (#13, step 3.1).
!<
!< Every pair of IMEX_SCHEMES, on u' = lambda_E u + lambda_I u per cell (8 cells, 2 ghost cells each side, u^n = 0.5 ...
!< 0.94), the first term explicit (rhs_register()) and the second implicit (rhs_implicit_register()):
!<+ **The coefficients**, as stored: each tableau's own order conditions (rooted trees) up to the pair's order in
!<  quadruple precision (selah_test_tools tree_residuals) within 64 eps scaled by each condition's absolute sum; the
!<  explicit tableau strictly lower triangular; c = A 1 for both. The coupling conditions are notes/dirk-imex-check.py's
!<  (100 digits, before the module is generated) and the observed orders' (selah_vv_imex).
!<+ **The stage contract** (docs/reference/stepper.md, § IMEX stages). is_additive, not is_explicit; registers_needed
!<  = 2s + 2; with the caller's solve (iterations=0) stages() = s, stage_gamma(k) = a^I_kk, stage_time(k) = c^E_k,
!<  stage_time_implicit(k) = c^I_k, stage_weight(k) = b^E_k, stage_weight_implicit(k) = b^I_k, the implicit residual
!<  needed on an explicit row only and the explicit one on every stage; with iterations=3, 3 stages per implicit row,
!<  the explicit residual and the weights on a row's last iteration only. rhs_implicit_register() is null outside a
!<  stage window, and for a DIRK and an explicit scheme.
!<+ **The caller's solve.** The test solves U = E + gamma lambda_I U exactly per cell from explicit_part() and
!<  stage_gamma(k), writes it into the stage state and R^E(U) into rhs_register(): the step equals the pair's
!<  R(z_E, z_I) u^n (forward substitution of Y_i = 1 + sum_{j<i} (z_E a^E_ij + z_I a^I_ij) Y_j + z_I a^I_ii Y_i,
!<  R = 1 + sum_i (z_E b^E_i + z_I b^I_i) Y_i) within 64 eps (u^n + sum_i |b^E_i K^E_i| + |b^I_i K^I_i|) per cell
!<  (R4P: 2e-6), at (z_E, z_I) = (-1/2, -1/2), (1/2, -10), (-1/5, -1e6). With z_E = 0 the step is the implicit
!<  tableau's R_I(z_I), with z_I = 0 the explicit tableau's R_E(z_E) (each by its own forward substitution).
!<+ **Fixed-point stages.** With iterations=40 at (z_E, z_I) = (-1/10, -1/10), the step converges to R(z_E, z_I) u^n
!<  within 1e-13 relative (R4P: 2e-6).
!<+ **The axis bounds** of a pair are its explicit tableau's (R^E's eigenvalues; R^I is solved).
!<+ **A rejected step** begun again: a pair whose first row is zero in both tableaux keeps stage 1's residuals; one
!<  whose first row is implicit (pr-ssp2-222) evaluates them again.
!<+ **Ghost cells.** The ghost cells of q, filled with sentinels, are untouched.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures, tree_residuals
implicit none
integer(I4P), parameter :: M = 8, NG = 2
real(R_P),    parameter :: SQ = -777._R_P
real(R_P)               :: tol, tol_fp          !< Tolerances.
integer(I4P)            :: n                    !< Pair.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (R_P == R8P) then
   tol = 64._R_P * epsilon(1._R_P) ; tol_fp = 1.e-13_R_P
else
   tol = 2.e-6_R_P ; tol_fp = 2.e-6_R_P
endif
do n=1, size(IMEX_SCHEMES)
   call conditions(trim(IMEX_SCHEMES(n)))
   call contract(trim(IMEX_SCHEMES(n)))
   call solved(trim(IMEX_SCHEMES(n)), -0.5_R_P, -0.5_R_P)
   call solved(trim(IMEX_SCHEMES(n)), 0.5_R_P, -10._R_P)
   call solved(trim(IMEX_SCHEMES(n)), -0.2_R_P, -1.e6_R_P)
   call solved(trim(IMEX_SCHEMES(n)), 0._R_P, -10._R_P)
   call solved(trim(IMEX_SCHEMES(n)), -0.5_R_P, 0._R_P)
   call fixed_point(trim(IMEX_SCHEMES(n)))
   call bounds(trim(IMEX_SCHEMES(n)))
enddo
call registers
call rejected
if (failures > 0) error stop 'selah_test_imex: failed'
print '(A)', 'selah_test_imex: ok'

contains
   subroutine conditions(scheme)
   !< The stored coefficients, in quadruple precision: each tableau's rooted trees up to the pair's order, c = A 1.
   character(*), intent(in) :: scheme !< Scheme.
   type(butcher_tableau)    :: bt, te, ti !< The pair, its explicit and its implicit tableau.
   integer(I4P)             :: i      !< Row.
   logical                  :: lower  !< The explicit tableau is strictly lower triangular.

   bt = butcher(scheme)
   call check(is_additive(bt) .and. .not. is_explicit(bt), scheme//': an additive pair, not explicit')
   te = explicit_tableau(bt)
   ti = implicit_tableau(bt)
   lower = .true.
   do i=1, bt%stages
      lower = lower .and. all(bt%a(i,i:) == 0._R_P) .and. all(bt%a_im(i,i+1:) == 0._R_P)
   enddo
   call check(lower, scheme//': the explicit tableau strictly lower triangular, the implicit one lower')
   call weights(scheme, te, te%b, bt%order, 'b (explicit)')
   call weights(scheme, ti, ti%b, bt%order, 'b (implicit)')
   if (allocated(bt%b_hat)) then
      call weights(scheme, te, bt%b_hat, bt%embedded_order, 'b_hat (explicit)')
      call weights(scheme, ti, bt%b_hat_im, bt%embedded_order, 'b_hat (implicit)')
   endif
   call check(maxval(abs(bt%c - sum(bt%a, dim=2))) <= 64._R_P * epsilon(1._R_P) * max(1._R_P, maxval(sum(abs(bt%a), &
              dim=2))) .and. maxval(abs(bt%c_im - sum(bt%a_im, dim=2))) <= 64._R_P * epsilon(1._R_P) * &
              max(1._R_P, maxval(sum(abs(bt%a_im), dim=2))), scheme//': c = A 1, both tableaux')
   endsubroutine conditions

   subroutine weights(scheme, bt, w, p, label)
   !< The order conditions of the weights w at their order p.
   character(*),          intent(in) :: scheme !< Scheme.
   type(butcher_tableau), intent(in) :: bt     !< The tableau.
   real(R_P),             intent(in) :: w(:)   !< Weights.
   integer(I4P),          intent(in) :: p      !< Their order.
   character(*),          intent(in) :: label  !< Their name.
   real(R8P)                         :: res(p), sc(p) !< Residuals, absolute sums.

   res = tree_residuals(bt, w, p, .false.)
   sc  = tree_residuals(bt, w, p, .true.)
   call check(all(res <= 64._R8P * real(epsilon(1._R_P), R8P) * max(1._R8P, sc)), &
              scheme//' '//label//': order conditions up to the pair''s order (64 eps, times the absolute sum above 1)')
   endsubroutine weights

   subroutine contract(scheme)
   !< is_additive, registers_needed, stages(), the stage queries in both modes, rhs_implicit_register().
   character(*), intent(in) :: scheme !< Scheme.
   type(stepper)            :: st     !< Stepper.
   type(butcher_tableau)    :: bt     !< Its tableaux.
   integer(I4P)             :: k, i, l, nimp, s !< Stage, row, iteration, implicit rows, stages.
   logical                  :: ok     !< Check.

   bt = butcher(scheme)
   s = bt%stages
   nimp = count([(bt%a_im(i,i) /= 0._R_P, i=1, s)])
   call check(registers_needed(scheme, FORM_BUTCHER) == 2_I4P * s + 2_I4P, &
              scheme//': registers_needed = 2s + 2 (the stage state, K^E and K^I per stage, E_i)')
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   ok = st%stages() == s .and. .not. associated(st%rhs_implicit_register())
   do k=1, s
      ok = ok .and. st%stage_gamma(k) == bt%a_im(k,k) .and. st%stage_time(k) == bt%c(k) .and. &
           st%stage_time_implicit(k) == bt%c_im(k) .and. st%stage_weight(k) == bt%b(k) .and. &
           st%stage_weight_implicit(k) == bt%b_im(k) .and. (st%stage_needs_residual(k) .eqv. bt%a_im(k,k) == 0._R_P) &
           .and. st%stage_needs_explicit_residual(k)
   enddo
   call check(ok, scheme//', the caller''s solve: s stages, stage_gamma = a^I_kk, stage_time = c^E_k, '// &
              'stage_time_implicit = c^I_k, the weights b^E_k and b^I_k, R^I on an explicit row only, R^E on each')
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=3_I4P)
   ok = st%stages() == s + 2_I4P * nimp
   k = 0
   do i=1, s
      if (bt%a_im(i,i) == 0._R_P) then
         k = k + 1
         ok = ok .and. st%stage_gamma(k) == 0._R_P .and. st%stage_weight(k) == bt%b(i) .and. &
              st%stage_weight_implicit(k) == bt%b_im(i) .and. st%stage_needs_residual(k) .and. &
              st%stage_needs_explicit_residual(k)
      else
         do l=1, 3
            ok = ok .and. st%stage_gamma(k+l) == bt%a_im(i,i) .and. st%stage_time(k+l) == bt%c(i) .and. &
                 st%stage_time_implicit(k+l) == bt%c_im(i) .and. st%stage_needs_residual(k+l) .and. &
                 (st%stage_needs_explicit_residual(k+l) .eqv. l == 3) .and. &
                 st%stage_weight(k+l) == merge(bt%b(i), 0._R_P, l == 3) .and. &
                 st%stage_weight_implicit(k+l) == merge(bt%b_im(i), 0._R_P, l == 3)
         enddo
         k = k + 3
      endif
   enddo
   call check(ok, scheme//', 3 fixed-point iterations: 3 stages per implicit row, R^I on each, R^E and the '// &
              'weights on the last')
   call st%destroy
   endsubroutine contract

   subroutine registers
   !< rhs_implicit_register() inside a stage window of a pair, null for a DIRK and an explicit scheme.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   real(R_P), pointer       :: q(:) => null(), r(:), ri(:) !< Solution, the two residual registers.
   real(R_P)                :: qh(1-NG:M+NG) !< Host data.
   integer(I4P)             :: ierr   !< Status.

   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   qh = 1._R_P
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   call st%initialize('ars-222', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   call st%begin_step(bx, q)
   call st%begin_stage(1_I4P, bx, 1._R_P, q)
   call st%rhs_register_view(r)
   call st%rhs_implicit_register_view(ri)
   call check(associated(r) .and. associated(ri), 'ars-222: both residual registers inside the window of stage 1')
   if (associated(r) .and. associated(ri)) call check(.not. associated(r, ri), 'ars-222: two distinct registers')
   call st%end_stage(1_I4P, bx, 1._R_P, q)
   call check(.not. associated(st%rhs_implicit_register()), 'ars-222: rhs_implicit_register() null outside a window')
   call st%initialize('alexander-3', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   call st%begin_step(bx, q)
   call st%begin_stage(1_I4P, bx, 1._R_P, q)
   call st%rhs_implicit_register_view(ri)
   call check(.not. associated(ri) .and. &
              (st%stage_needs_explicit_residual(1_I4P) .eqv. st%stage_needs_residual(1_I4P)), &
              'alexander-3 (a DIRK): rhs_implicit_register() null, stage_needs_explicit_residual = stage_needs_residual')
   call st%end_stage(1_I4P, bx, 1._R_P, q)
   call st%initialize('rk4', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false.)
   call st%begin_step(bx, q)
   call st%begin_stage(1_I4P, bx, 1._R_P, q)
   call check(.not. associated(st%rhs_implicit_register()) .and. st%stage_time_implicit(2_I4P) == st%stage_time(2_I4P) &
              .and. st%stage_weight_implicit(2_I4P) == st%stage_weight(2_I4P), &
              'rk4: rhs_implicit_register() null, stage_time_implicit and stage_weight_implicit as the explicit ones')
   call st%end_stage(1_I4P, bx, 1._R_P, q)
   call st%destroy
   call dev_free(q)
   endsubroutine registers

   subroutine solved(scheme, ze, zi)
   !< One step with the caller's exact solve per cell: R(z_E, z_I) u^n.
   character(*), intent(in) :: scheme !< Scheme.
   real(R_P),    intent(in) :: ze, zi !< lambda_E dt, lambda_I dt.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   type(butcher_tableau)    :: bt     !< Its tableaux.
   real(R_P), pointer       :: q(:) => null(), r(:), ri(:), us(:), e(:) !< Solution, residuals, stage state, E.
   real(R_P)                :: u0(M), qh(1-NG:M+NG), amp, ref, ee(M), ke(M, 20), ki(M, 20), scale(M) !< Host data.
   integer(I4P)             :: k, i, j, ierr  !< Counters, status.
   character(48)            :: label          !< The case.

   bt = butcher(scheme)
   amp = stability_pair(bt, ze, zi)
   write(label, '(A,ES9.1,A,ES9.1,A)') ' (z_E, z_I) = (', ze, ',', zi, ')'
   if (ze == 0._R_P) then ! the implicit tableau alone
      ref = stability(implicit_tableau(bt), zi)
      call check(abs(amp - ref) <= tol * max(1._R_P, abs(ref)), scheme//trim(label)//': R(0, z_I) = R_I(z_I)')
   elseif (zi == 0._R_P) then ! the explicit tableau alone
      ref = stability(explicit_tableau(bt), ze)
      call check(abs(amp - ref) <= tol * max(1._R_P, abs(ref)), scheme//trim(label)//': R(z_E, 0) = R_E(z_E)')
   endif
   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   qh = SQ ; qh(1:M) = u0
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, 1._R_P, q)
      call st%rhs_register_view(r)
      call st%rhs_implicit_register_view(ri)
      if (st%stage_state_is_q(k)) then
         us => q
      else
         call st%stage_state_view(us)
      endif
      ee = u0 ! E_k on the host
      do j=1, k-1
         ee = ee + bt%a(k,j) * ke(:,j) + bt%a_im(k,j) * ki(:,j)
      enddo
      if (st%stage_needs_residual(k)) then ! an explicit row: both residuals at E_k
         call residual(M, zi, us, ri)
         ki(:,k) = zi * ee
      else
         call st%explicit_part_view(e)
         call solve(M, zi * st%stage_gamma(k), e, us)
         ki(:,k) = zi * ee / (1._R_P - zi * bt%a_im(k,k))
         ee = ee / (1._R_P - zi * bt%a_im(k,k))
      endif
      if (st%stage_needs_explicit_residual(k)) call residual(M, ze, us, r)
      ke(:,k) = ze * ee
      call st%end_stage(k, bx, 1._R_P, q)
   enddo
   call st%finish_step(bx, 1._R_P, q)
   call dev_memcpy_from_device(dst=qh, src=q)
   scale = u0 + matmul(abs(ke(:,1:bt%stages)), abs(bt%b)) + matmul(abs(ki(:,1:bt%stages)), abs(bt%b_im))
   print '(A,A12,A,A,ES10.2,A,ES9.2)', '        ', scheme, trim(label), ': R =', amp, ', relative error', &
         maxval(abs(qh(1:M) - amp * u0) / scale)
   call check(all(abs(qh(1:M) - amp * u0) <= tol * scale), scheme//trim(label)//': the caller''s exact solve gives '// &
              'R(z_E, z_I) u^n')
   call check(all(qh(1-NG:0) == SQ) .and. all(qh(M+1:) == SQ), scheme//': the ghost cells of q are untouched')
   call dev_free(q)
   call st%destroy
   endsubroutine solved

   subroutine fixed_point(scheme)
   !< 40 fixed-point iterations per implicit row at (z_E, z_I) = (-1/10, -1/10): the step converges to R(z_E, z_I) u^n.
   character(*), intent(in) :: scheme !< Scheme.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   real(R_P), pointer       :: q(:) => null(), r(:), ri(:), us(:) !< Solution, residuals, stage state.
   real(R_P)                :: u0(M), qh(1-NG:M+NG), amp, z !< Host data.
   integer(I4P)             :: k, i, ierr      !< Counters, status.

   z = -0.1_R_P
   amp = stability_pair(butcher(scheme), z, z)
   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=40_I4P)
   qh = SQ ; qh(1:M) = u0
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, 1._R_P, q)
      call st%rhs_register_view(r)
      call st%rhs_implicit_register_view(ri)
      if (st%stage_state_is_q(k)) then
         us => q
      else
         call st%stage_state_view(us)
      endif
      if (st%stage_needs_residual(k)) call residual(M, z, us, ri)
      if (st%stage_needs_explicit_residual(k)) call residual(M, z, us, r)
      call st%end_stage(k, bx, 1._R_P, q)
   enddo
   call st%finish_step(bx, 1._R_P, q)
   call dev_memcpy_from_device(dst=qh, src=q)
   call check(maxval(abs(qh(1:M) - amp * u0) / (abs(amp) * u0)) <= tol_fp, &
              scheme//': 40 fixed-point iterations per implicit row converge to R(z_E, z_I) u^n')
   call dev_free(q)
   call st%destroy
   endsubroutine fixed_point

   subroutine bounds(scheme)
   !< The axis bounds of a pair: its explicit tableau's.
   character(*), intent(in) :: scheme !< Scheme.
   type(stepper)            :: st     !< Stepper.
   type(butcher_tableau)    :: te     !< The explicit tableau.

   te = explicit_tableau(butcher(scheme))
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   call check(st%real_axis_bound() == real_axis_bound(te) .and. st%imag_axis_bound() == imag_axis_bound(te), &
              scheme//': the axis bounds are the explicit tableau''s')
   call st%destroy
   endsubroutine bounds

   subroutine rejected
   !< A step begun again: a pair whose first row is zero in both tableaux keeps stage 1's residuals, an implicit one not.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   real(R_P), pointer       :: q(:) => null(), r(:), ri(:) !< Solution, residuals.
   real(R_P)                :: qh(1-NG:M+NG) !< Host data.
   integer(I4P)             :: ierr          !< Status.

   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   qh = 1._R_P
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   call st%initialize('ars-343', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   call st%begin_step(bx, q)
   call st%begin_stage(1_I4P, bx, 1._R_P, q)
   call st%rhs_register_view(r)
   call st%rhs_implicit_register_view(ri)
   call residual(M, -1._R_P, q, r)
   call residual(M, -1._R_P, q, ri)
   call st%end_stage(1_I4P, bx, 1._R_P, q)
   call st%begin_step(bx, q) ! rejected, begun again
   call check(.not. st%stage_needs_residual(1_I4P) .and. .not. st%stage_needs_explicit_residual(1_I4P), &
              'ars-343: a step begun again keeps stage 1''s two residuals')
   call st%initialize('pr-ssp2-222', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=2_I4P)
   call st%begin_step(bx, q)
   call st%begin_stage(1_I4P, bx, 1._R_P, q)
   call st%rhs_register_view(r)
   call st%rhs_implicit_register_view(ri)
   call residual(M, -1._R_P, q, ri)
   call st%end_stage(1_I4P, bx, 1._R_P, q)
   call st%begin_step(bx, q)
   call check(st%stage_needs_residual(1_I4P), 'pr-ssp2-222: a step begun again evaluates stage 1 again (implicit row)')
   call st%destroy
   call dev_free(q)
   endsubroutine rejected

   pure function explicit_tableau(bt) result(te)
   !< The explicit tableau of a pair, as a tableau of its own.
   type(butcher_tableau), intent(in) :: bt !< The pair.
   type(butcher_tableau)             :: te !< Its explicit tableau.

   te%stages = bt%stages ; te%order = bt%order
   te%a = bt%a ; te%b = bt%b ; te%c = bt%c
   endfunction explicit_tableau

   pure function implicit_tableau(bt) result(ti)
   !< The implicit tableau of a pair, as a tableau of its own.
   type(butcher_tableau), intent(in) :: bt !< The pair.
   type(butcher_tableau)             :: ti !< Its implicit tableau.

   ti%stages = bt%stages ; ti%order = bt%order
   ti%a = bt%a_im ; ti%b = bt%b_im ; ti%c = bt%c_im
   endfunction implicit_tableau

   pure function stability(bt, z) result(rz)
   !< R(z) = 1 + z b^T (I - z A)^-1 1 by forward substitution (A lower triangular).
   type(butcher_tableau), intent(in) :: bt  !< Tableau.
   real(R_P),             intent(in) :: z   !< Argument.
   real(R_P)                         :: rz  !< R(z).
   real(R_P)                         :: y(bt%stages) !< (I - z A)^-1 1.
   integer(I4P)                      :: ir  !< Row.

   do ir=1, bt%stages
      y(ir) = (1._R_P + z * sum(bt%a(ir,1:ir-1) * y(1:ir-1))) / (1._R_P - z * bt%a(ir,ir))
   enddo
   rz = 1._R_P + z * sum(bt%b * y)
   endfunction stability

   pure function stability_pair(bt, ze, zi) result(rz)
   !< R(z_E, z_I) of a pair on u' = lambda_E u + lambda_I u, by forward substitution.
   type(butcher_tableau), intent(in) :: bt     !< The pair.
   real(R_P),             intent(in) :: ze, zi !< z_E, z_I.
   real(R_P)                         :: rz     !< R(z_E, z_I).
   real(R_P)                         :: y(bt%stages) !< The stages, per unit u^n.
   integer(I4P)                      :: ir     !< Row.

   do ir=1, bt%stages
      y(ir) = (1._R_P + sum((ze * bt%a(ir,1:ir-1) + zi * bt%a_im(ir,1:ir-1)) * y(1:ir-1))) / &
              (1._R_P - zi * bt%a_im(ir,ir))
   enddo
   rz = 1._R_P + sum((ze * bt%b + zi * bt%b_im) * y)
   endfunction stability_pair

   subroutine residual(n, z, q, r)
   !< R = lambda q over the cells (dt = 1, lambda = z).
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: z           !< lambda.
   real(R_P),    intent(in)    :: q(1-NG:)    !< State.
   real(R_P),    intent(inout) :: r(1-NG:)    !< Residual.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(q, r)
   !$omp OMPLOOP DEVICEPTR(q, r)
   do j=1, n
      r(j) = z * q(j)
   enddo
   endsubroutine residual

   subroutine solve(n, g, e, u)
   !< The caller's exact solve of U = E + g U (g = gamma lambda_I): U = E / (1 - g).
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: g           !< gamma lambda_I.
   real(R_P),    intent(in)    :: e(1-NG:)    !< Explicit part.
   real(R_P),    intent(inout) :: u(1-NG:)    !< Stage state.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(e, u)
   !$omp OMPLOOP DEVICEPTR(e, u)
   do j=1, n
      u(j) = e(j) / (1._R_P - g)
   enddo
   endsubroutine solve
endprogram selah_test_imex
