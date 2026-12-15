!< SELAH test: the diagonally implicit Runge–Kutta stages of the stepper (#13, step 2.1).

#include "fundal.H"
program selah_test_dirk
!< SELAH test: the diagonally implicit Runge–Kutta stages of the stepper (#13, step 2.1).
!<
!< Every scheme of DIRK_SCHEMES, on u' = lambda u per cell (8 cells, 2 ghost cells each side, u^n = 0.5 ... 0.94):
!<+ **The coefficients**, as stored: the order conditions in quadruple precision (selah_test_tools tree_residuals, A
!<  with its diagonal) within 64 eps scaled by each condition's absolute sum, one of the next order missed by 1e-6; the
!<  embedded weights at their order; c = A 1.
!<+ **The stage contract** (docs/reference/stepper.md, § Implicit Runge–Kutta stages). registers_needed = s + 2;
!<  with the caller's solve (iterations=0) stages() = s, stage_gamma(k) = a_kk, stage_time(k) = c_k, stage_weight(k) =
!<  b_k, stage_needs_residual false on an implicit row and true on an explicit one; with iterations=3, 3 stages per
!<  implicit row, the weight b_i on a row's last iteration and 0 on the others, a_ii on each.
!<+ **The caller's solve.** The test solves U = E + gamma lambda U exactly per cell from explicit_part() and
!<  stage_gamma(k) (U = E / (1 - gamma lambda)), writes it into the stage state and no residual: the step equals
!<  R(lambda dt) u^n, R the tableau's stability function by forward substitution, at lambda dt = -1/2, -10 and -1e6,
!<  within 64 eps (u^n + sum_i |b_i K_i|) per cell (R4P: 2e-6): the rounding of the step's sum, whose terms reach
!<  |lambda dt| u^n (the trapezoid's explicit first stage) while an L-stable R(-1e6) is near 1e-6; explicit_part() at an
!<  implicit stage is E_i = u^n + sum_j a_ij K_j with the derivatives the stepper holds (evaluated, or recovered from the
!<  stage states read back): built from the exact derivatives instead, the recovery's rounding grows by about |a| / a_ii
!<  per stage at lambda dt = -1e6, past 64 k eps for kc-esdirk-437 (seven stages, a_ii = 0.1235).
!<+ **Fixed-point stages.** With iterations=40 at lambda dt = -1/10 (|gamma lambda dt| < 1), the step converges to the
!<  same R(lambda dt) u^n within 1e-13 relative (R4P: 2e-6).
!<+ **The recovered derivative (D2).** Backward Euler at lambda dt = -1e2 and -1e6, the stage solved with a relative
!<  error of 1e-8 (R4P: 1e-4): the step's error, less the update's own rounding 16 eps u^n (u^n + (Y - E) cancels to the
!<  small Y), stays within twice that error at both, while the derivative evaluated at the stage (computed by the test,
!<  as the step would be with K = lambda U) multiplies it by |lambda dt|.
!<+ **The axis bounds.** With the caller's solve, every scheme of DIRK_SCHEMES is A-stable: real and imaginary bounds
!<  100 (the scan's end), but Ketcheson, Macdonald & Gottlieb's third-order SSP family (`sspirk-<m>3`, #14), whose
!<  |R(-inf)| > 1 (notes/dirk-imex-check.txt): not A-stable, |R(iy)| > 1 from the origin (imaginary bound below 0.01)
!<  and a real bound below 100 for m <= 4 (12.93, 37.10, 60.98); with one fixed-point iteration, backward Euler is forward Euler: real 2, imaginary 0.
!<+ **A rejected step** begun again: an explicit first row (trapezoid) keeps its residual (stage_needs_residual(1)
!<  false), an implicit one (alexander-3, fixed-point stages) evaluates it again.
!<+ **Ghost cells.** The ghost cells of q, filled with sentinels, are untouched.
!<+ **The fully implicit tableaux** (FIRK_SCHEMES, #17 1.1), as stored: the same order conditions and c = A 1 (A full),
!<  is_fully_implicit true (and false for every DIRK), and no Butcher form: registers_needed = -1, since no stage follows
!<  from the ones before it (the stepper runs them in the form of #17 1.2).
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
real(R_P)               :: tol, tol_fp, delta   !< Tolerances, the inexact solve's relative error.
integer(I4P)            :: n                    !< Scheme.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (R_P == R8P) then
   tol = 64._R_P * epsilon(1._R_P) ; tol_fp = 1.e-13_R_P ; delta = 1.e-8_R_P
else
   tol = 2.e-6_R_P ; tol_fp = 2.e-6_R_P ; delta = 1.e-4_R_P
endif
do n=1, size(DIRK_SCHEMES)
   call conditions(trim(DIRK_SCHEMES(n)))
   call contract(trim(DIRK_SCHEMES(n)))
   call solved(trim(DIRK_SCHEMES(n)), -0.5_R_P)
   call solved(trim(DIRK_SCHEMES(n)), -10._R_P)
   call solved(trim(DIRK_SCHEMES(n)), -1.e6_R_P)
   call fixed_point(trim(DIRK_SCHEMES(n)))
   call bounds(trim(DIRK_SCHEMES(n)))
   call check(.not. is_fully_implicit(butcher(trim(DIRK_SCHEMES(n)))), trim(DIRK_SCHEMES(n))//': not fully implicit')
enddo
do n=1, size(FIRK_SCHEMES)
   call conditions(trim(FIRK_SCHEMES(n)))
   call check(is_fully_implicit(butcher(trim(FIRK_SCHEMES(n)))) .and. &
              registers_needed(trim(FIRK_SCHEMES(n)), FORM_BUTCHER) == -1_I4P, &
              trim(FIRK_SCHEMES(n))//': fully implicit, no Butcher form (registers_needed = -1)')
enddo
call recovered
call rejected
if (failures > 0) error stop 'selah_test_dirk: failed'
print '(A)', 'selah_test_dirk: ok'

contains
   subroutine conditions(scheme)
   !< The stored coefficients, in quadruple precision: every rooted tree up to the order (A with its diagonal) within
   !< 64 eps times the condition's absolute sum where it exceeds 1, a condition of the next order missed by 1e-6 of its
   !< target; the same for the embedded weights; c = A 1.
   character(*), intent(in) :: scheme !< Scheme.
   type(butcher_tableau)    :: bt     !< Its tableau.

   bt = butcher(scheme)
   call weights(scheme, bt, bt%b, bt%order, 'b')
   if (allocated(bt%b_hat)) call weights(scheme, bt, bt%b_hat, bt%embedded_order, 'b_hat')
   call check(maxval(abs(bt%c - sum(bt%a, dim=2))) <= 64._R_P * epsilon(1._R_P) * max(1._R_P, maxval(sum(abs(bt%a), &
              dim=2))), scheme//': c = A 1')
   endsubroutine conditions

   subroutine weights(scheme, bt, w, p, label)
   !< The order conditions of the weights w at their order p.
   character(*),          intent(in) :: scheme !< Scheme.
   type(butcher_tableau), intent(in) :: bt     !< Its tableau.
   real(R_P),             intent(in) :: w(:)   !< Weights.
   integer(I4P),          intent(in) :: p      !< Their order.
   character(*),          intent(in) :: label  !< Their name.
   real(R8P)                         :: res(p+1), sc(p+1), rel(p+1) !< Residuals, absolute sums, relative residuals.

   res = tree_residuals(bt, w, p + 1_I4P, .false.)
   sc  = tree_residuals(bt, w, p + 1_I4P, .true.)
   rel = tree_residuals(bt, w, p + 1_I4P, .false., relative=.true.)
   call check(all(res(1:p) <= 64._R8P * real(epsilon(1._R_P), R8P) * max(1._R8P, sc(1:p))), &
              scheme//' '//label//': order conditions up to its order (64 eps, times the absolute sum above 1)')
   call check(rel(p+1) > 1.e-6_R8P, scheme//' '//label//': a condition of the next order fails (the order is exact)')
   endsubroutine weights

   subroutine contract(scheme)
   !< registers_needed, stages(), stage_gamma, stage_time, stage_weight, stage_needs_residual, both modes.
   character(*), intent(in) :: scheme !< Scheme.
   type(stepper)            :: st     !< Stepper.
   type(butcher_tableau)    :: bt     !< Its tableau.
   integer(I4P)             :: k, i, nimp, s !< Stage, row, implicit rows, stages.
   logical                  :: ok     !< Check.

   bt = butcher(scheme)
   s = bt%stages
   nimp = count([(bt%a(i,i) /= 0._R_P, i=1, s)])
   call check(.not. is_explicit(bt) .and. registers_needed(scheme, FORM_BUTCHER) == s + 2_I4P, &
              scheme//': implicit, registers_needed = s + 2 (the stage state, s derivatives, E_i)')
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   ok = st%stages() == s
   do k=1, s
      ok = ok .and. st%stage_gamma(k) == bt%a(k,k) .and. st%stage_time(k) == bt%c(k) .and. &
           st%stage_weight(k) == bt%b(k) .and. (st%stage_needs_residual(k) .eqv. bt%a(k,k) == 0._R_P)
   enddo
   call check(ok, scheme//', the caller''s solve: s stages, stage_gamma = a_kk, stage_time = c_k, stage_weight = '// &
              'b_k, no residual on an implicit row')
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=3_I4P)
   ok = st%stages() == s + 2_I4P * nimp
   k = 0
   do i=1, s
      if (bt%a(i,i) == 0._R_P) then
         k = k + 1
         ok = ok .and. st%stage_gamma(k) == 0._R_P .and. st%stage_weight(k) == bt%b(i)
      else
         ok = ok .and. all([st%stage_gamma(k+1), st%stage_gamma(k+2), st%stage_gamma(k+3)] == bt%a(i,i)) .and. &
              st%stage_weight(k+1) == 0._R_P .and. st%stage_weight(k+2) == 0._R_P .and. &
              st%stage_weight(k+3) == bt%b(i) .and. st%stage_time(k+2) == bt%c(i) .and. st%stage_needs_residual(k+1)
         k = k + 3
      endif
   enddo
   call check(ok, scheme//', 3 fixed-point iterations: 3 stages per implicit row, b_i on the last, a_ii on each')
   call st%destroy
   endsubroutine contract

   subroutine solved(scheme, z)
   !< One step with the caller's exact solve per cell: R(z) u^n.
   character(*), intent(in) :: scheme !< Scheme.
   real(R_P),    intent(in) :: z      !< lambda dt.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   type(butcher_tableau)    :: bt     !< Its tableau.
   real(R_P), pointer       :: q(:) => null(), r(:), us(:), e(:) !< Solution, residual, stage state, E.
   real(R_P)                :: u0(M), qh(1-NG:M+NG), eh(1-NG:M+NG), yh(1-NG:M+NG), amp, ee(M), kk(M, 20), escale(M) !< Host.
   integer(I4P)             :: k, i, j, ierr  !< Counters, status.
   logical                  :: e_ok           !< explicit_part() = E_i.

   bt = butcher(scheme)
   amp = stability(bt, z)
   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   qh = SQ ; qh(1:M) = u0
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   e_ok = .true.
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, 1._R_P, q)
      call st%rhs_register_view(r)
      if (st%stage_state_is_q(k)) then
         us => q
      else
         call st%stage_state_view(us)
      endif
      ee = u0 ! E_i on the host, from the derivatives the stepper holds for the earlier stages (dt = 1, lambda = z):
      do j=1, k-1 ! lambda Y_j evaluated, or (Y_j - E_j) / a_jj recovered, from the stage states read back
         ee = ee + bt%a(k,j) * kk(:,j)
      enddo
      if (st%stage_needs_residual(k)) then
         call residual(M, z, us, r)
         call dev_memcpy_from_device(dst=eh, src=us)
         kk(:,k) = z * eh(1:M)
      else
         call st%explicit_part_view(e)
         call dev_memcpy_from_device(dst=eh, src=e)
         escale = u0
         do j=1, k-1
            escale = escale + abs(bt%a(k,j) * kk(:,j))
         enddo
         e_ok = e_ok .and. all(abs(eh(1:M) - ee) <= tol * k * escale) ! the rounding of the sum's k terms
         call solve(M, z * st%stage_gamma(k), e, us)
         call dev_memcpy_from_device(dst=yh, src=us)
         kk(:,k) = (yh(1:M) - eh(1:M)) / bt%a(k,k) ! the recovered derivative, as the stepper forms it (D2)
      endif
      call st%end_stage(k, bx, 1._R_P, q)
   enddo
   call st%finish_step(bx, 1._R_P, q)
   call dev_memcpy_from_device(dst=qh, src=q)
   print '(A,A12,A,ES9.1,A,ES10.2,A,ES9.2)', '        ', scheme, ' lambda dt =', z, ': R =', amp, &
         ', relative error', maxval(abs(qh(1:M) - amp * u0)) / (max(abs(amp), 1.e-12_R_P) * maxval(u0))
   call check(all(abs(qh(1:M) - amp * u0) <= tol * (u0 + matmul(abs(kk(:,1:bt%stages)), abs(bt%b)))), &
              scheme//': the caller''s exact solve gives R(lambda dt) u^n')
   call check(e_ok, scheme//': explicit_part() at an implicit stage is E_i')
   call check(all(qh(1-NG:0) == SQ) .and. all(qh(M+1:) == SQ), scheme//': the ghost cells of q are untouched')
   call dev_free(q)
   call st%destroy
   endsubroutine solved

   subroutine fixed_point(scheme)
   !< 40 fixed-point iterations per implicit row at lambda dt = -1/10: the step converges to R(lambda dt) u^n.
   character(*), intent(in) :: scheme !< Scheme.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   real(R_P), pointer       :: q(:) => null(), r(:), us(:) !< Solution, residual, stage state.
   real(R_P)                :: u0(M), qh(1-NG:M+NG), amp, z !< Host data.
   integer(I4P)             :: k, i, ierr      !< Counters, status.

   z = -0.1_R_P
   amp = stability(butcher(scheme), z)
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
      if (st%stage_state_is_q(k)) then
         us => q
      else
         call st%stage_state_view(us)
      endif
      call residual(M, z, us, r)
      call st%end_stage(k, bx, 1._R_P, q)
   enddo
   call st%finish_step(bx, 1._R_P, q)
   call dev_memcpy_from_device(dst=qh, src=q)
   call check(maxval(abs(qh(1:M) - amp * u0) / (abs(amp) * u0)) <= tol_fp, &
              scheme//': 40 fixed-point iterations per implicit row converge to R(lambda dt) u^n')
   call dev_free(q)
   call st%destroy
   endsubroutine fixed_point

   subroutine bounds(scheme)
   !< A-stable with the caller's solve: the scan's end on both axes.
   character(*), intent(in) :: scheme !< Scheme.
   type(stepper)            :: st     !< Stepper.

   call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   if (index(scheme, 'sspirk-') == 1 .and. scheme(len(scheme):) == '3') then ! KMG's third-order family: |R(-inf)| > 1
      ! (notes/dirk-imex-check.txt): unstable on the real axis from beyond the scan's end (|z| = 100) for m >= 5, so
      ! no bound is asserted; the imaginary axis is stable to the scan's end
      print '(A,2F12.4)', '        '//scheme//', the caller''s solve: real and imaginary bounds', st%real_axis_bound(), &
            st%imag_axis_bound()
      ! |R(iy)| - 1 grows as y^4 from the origin (50 digits: 6.4e-11 at y = 0.01 for m = 2): the scan's first points
      ! only, within its tolerance; the real axis leaves |R| <= 1 at 12.93, 37.10, 60.98 for m = 2, 3, 4, past 100 after
      ! (R4P: its rounded coefficients keep |R(iy)| within the bound's tolerance to y = 0.16 .. 0.28: 0.5)
      call check(st%imag_axis_bound() < merge(0.01_R_P, 0.5_R_P, R_P == R8P) .and. (st%real_axis_bound() < 100._R_P .eqv. &
                 any(scheme == ['sspirk-23', 'sspirk-33', 'sspirk-43'])), &
                 scheme//', the caller''s solve: not A-stable (imaginary bound below 0.01, R4P 0.5; real bound below 100 '// &
                 'for m <= 4)')
   else
      call check(st%real_axis_bound() == 100._R_P .and. st%imag_axis_bound() == 100._R_P, &
                 scheme//', the caller''s solve: A-stable, axis bounds 100 (the scan''s end)')
   endif
   call st%destroy
   if (scheme == 'backward-euler') then
      call st%initialize(scheme, FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=1_I4P)
      call check(abs(st%real_axis_bound() - 2._R_P) <= 1.e-6_R_P .and. st%imag_axis_bound() == 0._R_P, &
                 'backward-euler, one fixed-point iteration: forward Euler''s bounds, real 2, imaginary 0')
      call st%destroy
   endif
   endsubroutine bounds

   subroutine recovered
   !< D2: the derivative recovered from an inexact solve does not amplify its error by the stiffness.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   real(R_P), pointer       :: q(:) => null(), us(:), e(:) !< Solution, stage state, E.
   real(R_P)                :: u0(M), qh(1-NG:M+NG), zs(2), err(2), erre(2), exact(M) !< Host data.
   integer(I4P)             :: i, l, ierr      !< Counters, status.

   zs = [-1.e2_R_P, -1.e6_R_P]
   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   do l=1, 2
      exact = u0 / (1._R_P - zs(l))
      call st%initialize('backward-euler', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., &
                         iterations=0_I4P)
      qh = SQ ; qh(1:M) = u0
      call dev_memcpy_to_device(dst=q, src=qh)
      call st%begin_step(bx, q)
      call st%begin_stage(1_I4P, bx, 1._R_P, q)
      call st%stage_state_view(us)
      call st%explicit_part_view(e)
      call solve(M, zs(l) * st%stage_gamma(1_I4P), e, us)
      call perturb(M, delta, us) ! an inexact solve: U (1 + delta)
      call st%end_stage(1_I4P, bx, 1._R_P, q)
      call st%finish_step(bx, 1._R_P, q)
      call dev_memcpy_from_device(dst=qh, src=q)
      err(l) = max(0._R_P, maxval((abs(qh(1:M) - exact) - 16._R_P * epsilon(1._R_P) * u0) / exact)) ! less its rounding,
                                                                                       ! eps u^n: u^n + (Y - E)
      ! the same step with the derivative evaluated at the stage: q = u^n + dt lambda U (1 + delta)
      erre(l) = maxval(abs(u0 + zs(l) * exact * (1._R_P + delta) - exact) / exact)
      call st%destroy
   enddo
   print '(A,2ES10.2,A,2ES10.2)', '        backward Euler, solve error 1 + delta: recovered', err, ', evaluated', erre
   call check(all(err <= 2._R_P * delta), 'backward-euler: the recovered derivative keeps the step''s error within '// &
              'twice the solve''s, at lambda dt = -1e2 and -1e6')
   call check(erre(2) >= 1.e5_R_P * delta, 'backward-euler: the evaluated derivative would multiply it by |lambda dt|')
   call dev_free(q)
   endsubroutine recovered

   subroutine rejected
   !< A step begun again: an explicit first row keeps its residual, an implicit one does not.
   type(stepper)            :: st     !< Stepper.
   type(box)                :: bx     !< Box.
   real(R_P), pointer       :: q(:) => null(), r(:) !< Solution, residual.
   real(R_P)                :: qh(1-NG:M+NG) !< Host data.
   integer(I4P)             :: ierr          !< Status.

   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   qh = 1._R_P
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   call st%initialize('trapezoid', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=0_I4P)
   call st%begin_step(bx, q)
   call st%begin_stage(1_I4P, bx, 1._R_P, q)
   call st%rhs_register_view(r)
   call residual(M, -1._R_P, q, r)
   call st%end_stage(1_I4P, bx, 1._R_P, q)
   call st%begin_step(bx, q) ! rejected, begun again
   call check(.not. st%stage_needs_residual(1_I4P), 'trapezoid: a step begun again keeps stage 1''s residual')
   call st%initialize('alexander-3', FORM_BUTCHER, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=2_I4P)
   call st%begin_step(bx, q)
   call st%begin_stage(1_I4P, bx, 1._R_P, q)
   call st%rhs_register_view(r)
   call residual(M, -1._R_P, q, r)
   call st%end_stage(1_I4P, bx, 1._R_P, q)
   call st%begin_step(bx, q)
   call check(st%stage_needs_residual(1_I4P), 'alexander-3: a step begun again evaluates stage 1 again (implicit row)')
   call st%destroy
   call dev_free(q)
   endsubroutine rejected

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
   !< The caller's exact solve of U = E + g U (g = gamma lambda): U = E / (1 - g).
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: g           !< gamma lambda.
   real(R_P),    intent(in)    :: e(1-NG:)    !< Explicit part.
   real(R_P),    intent(inout) :: u(1-NG:)    !< Stage state.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(e, u)
   !$omp OMPLOOP DEVICEPTR(e, u)
   do j=1, n
      u(j) = e(j) / (1._R_P - g)
   enddo
   endsubroutine solve

   subroutine perturb(n, d, u)
   !< An inexact solve: U (1 + d).
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: d           !< Relative error.
   real(R_P),    intent(inout) :: u(1-NG:)    !< Stage state.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(u)
   !$omp OMPLOOP DEVICEPTR(u)
   do j=1, n
      u(j) = u(j) * (1._R_P + d)
   enddo
   endsubroutine perturb
endprogram selah_test_dirk
