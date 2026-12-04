!< SELAH test: the fixed-point stages of an implicit multistep step (FORM_MULTISTEP, am-<k>).

#include "fundal.H"
program selah_test_fixed_point
!< SELAH test: the fixed-point stages of an implicit multistep step (FORM_MULTISTEP, am-<k>).
!<
!< On u' = lambda u per cell (8 cells, 2 ghost cells each side, U^n = 0.5 ... 0.94), lambda dt = -1/2, with am-1 (the
!< trapezoid rule), whose implicit step is U^{n+1} = (1 + lambda dt/2)/(1 - lambda dt/2) U^n:
!<+ **Converged.** With 50 iterations (50 stages), one step gives the closed-form implicit solution within 1e-14
!<  relative (R4P: 2e-6); 20 steps give U^n times its 20th power within 1e-13 (R4P: 1e-5).
!<+ **Contraction.** The error of the stage states E + gamma R(Y) against that solution falls by |gamma lambda| = 1/4
!<  per stage, within 1e-12 (R4P: 1e-4), over the stages 2 to 5 (the errors stay far above round-off).
!<+ **The stage contract.** stages() = the iterations; stage_time 0 for stage 1, 1 for the others; stage_gamma(k) = b_0
!<  = 1/2 for k >= 2, 0 for stage 1; explicit_part() = (1 + lambda dt/2) U^n from begin_stage(2); stage 1 on q, the
!<  others in a register (stage_state_is_q); registers_needed = 4 (two stage registers, E, R^n).
!<+ **A caller's Newton step.** With 2 iterations, the caller writes the solution of U = E + gamma lambda U into the
!<  state of stage 2, from explicit_part() and stage_gamma(2): the step returns it, within 1e-14 (R4P: 2e-6).
!<+ **The axis bounds** are those of the step the iterations make: 1 iteration forward Euler (real 2, imaginary 0), 2
!<  Heun's (2, 0), 3 the cubic 1 + z + z^2/2 + z^3/4 (2, 2), within 1e-6; the converged scheme's (lmm_*_axis_bound) is
!<  A-stable (100, the scan's end).
!<+ **Ghost cells.** The ghost cells of q, filled with sentinels, are untouched.
!<+ **BDF on a stiff mode** (#10, step 4.4). bdf-<k>, k = 1..6, one step of u' = lambda u, lambda dt = -100, from a
!<  history written by the caller: a caller's Newton step in stage 2 (iterations=2) gives the closed-form implicit step
!<  sum_j a_j U^{n+1-j} / (1 - beta lambda dt) within 1e-12 (R4P: 1e-4); the stepper's own fixed-point iterations
!<  (the default, k) diverge there, |gamma lambda| = 100 beta > 1: the error grows past the solution itself.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8, NG = 2
real(R_P),    parameter :: DT = 0.01_R_P, LAMBDA = -50._R_P, SQ = -777._R_P
real(R_P)               :: tol_conv, tol_run, tol_rate !< Tolerances (R8P, R4P).

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (R_P == R8P) then
   tol_conv = 1.e-14_R_P ; tol_run = 1.e-13_R_P ; tol_rate = 1.e-12_R_P
else
   tol_conv = 2.e-6_R_P ; tol_run = 1.e-5_R_P ; tol_rate = 1.e-4_R_P
endif
call converged
call newton
call bounds
call bdf_stiff
#if !defined _R_P_IS_R4P
call anderson
#else
print '(A)', '  skip  anderson: converged to 1e-12, beyond R4P'
#endif
if (failures > 0) error stop 'selah_test_fixed_point: failed'
print '(A)', 'selah_test_fixed_point: ok'

contains
   subroutine converged
   !< 50 iterations: one step, the stage contract, the contraction, 20 steps.
   integer(I4P), parameter :: NIT = 50, NS = 20 !< Iterations, steps.
   type(stepper)           :: st                !< Stepper.
   type(box)               :: bx                !< Box.
   real(R_P)               :: u0(M), qh(1-NG:M+NG), yh(1-NG:M+NG), eh(1-NG:M+NG), ustar(M), err(NIT), amp
   real(R_P), pointer      :: q(:) => null(), r(:), us(:), e(:) !< Solution (device), residual, stage state, E.
   integer(I4P)            :: kk, i, s, ierr   !< Counters, status.
   logical                 :: contract_ok, ok  !< Checks.

   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   amp = (1._R_P + 0.5_R_P * LAMBDA * DT) / (1._R_P - 0.5_R_P * LAMBDA * DT)
   ustar = amp * u0
   call check(registers_needed('am-1', FORM_MULTISTEP) == 4_I4P, 'am-1: registers_needed = 4 (two stage registers, E, R^n)')
   call st%initialize('am-1', FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=NIT)
   ok = st%history_is_ready() .and. st%stages() == NIT .and. st%stage_state_is_q(1_I4P) .and. &
        .not. st%stage_state_is_q(2_I4P) .and. st%stage_time(1_I4P) == 0._R_P .and. st%stage_time(2_I4P) == 1._R_P &
        .and. st%stage_time(NIT) == 1._R_P .and. st%stage_gamma(1_I4P) == 0._R_P .and. &
        st%stage_gamma(2_I4P) == 0.5_R_P .and. st%stage_gamma(NIT) == 0.5_R_P
   call check(ok, 'am-1: stages() = iterations, stage 1 on q at t^n, the others in a register at t^{n+1}, '// &
              'stage_gamma = 1/2 past stage 1')
   qh = SQ ; qh(1:M) = u0
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   ! one step, the stage states recorded
   call st%begin_step(bx, q)
   do kk=1, st%stages()
      call st%begin_stage(kk, bx, DT, q)
      call st%rhs_register_view(r)
      if (st%stage_state_is_q(kk)) then
         us => q
      else
         call st%stage_state_view(us)
         call dev_memcpy_from_device(dst=yh, src=us)
         err(kk) = maxval(abs(yh(1:M) - ustar) / ustar)
      endif
      if (kk == 2_I4P) then
         call st%explicit_part_view(e)
         call dev_memcpy_from_device(dst=eh, src=e)
         call check(maxval(abs(eh(1:M) - (1._R_P + 0.5_R_P * LAMBDA * DT) * u0) / u0) <= tol_conv, &
                    'am-1: explicit_part() = (1 + lambda dt/2) U^n')
      endif
      call residual(M, us, r)
      call st%end_stage(kk, bx, DT, q)
   enddo
   call st%finish_step(bx, DT, q)
   call dev_memcpy_from_device(dst=qh, src=q)
   print '(A,ES11.3)', '        am-1, 50 iterations: relative error against the implicit step', &
         maxval(abs(qh(1:M) - ustar) / ustar)
   call check(maxval(abs(qh(1:M) - ustar) / ustar) <= tol_conv, &
              'am-1: 50 iterations give the closed-form implicit step (1 + lambda dt/2)/(1 - lambda dt/2) U^n')
   contract_ok = .true.
   do kk=3, 5
      print '(A,I3,ES24.16)', '        stage', kk, err(kk) / err(kk-1)
      contract_ok = contract_ok .and. abs(err(kk) / err(kk-1) - abs(0.5_R_P * LAMBDA * DT)) <= tol_rate
   enddo
   call check(contract_ok, 'am-1: the error falls by |gamma lambda| = 1/4 per fixed-point stage')
   call check(all(qh(1-NG:0) == SQ) .and. all(qh(M+1:) == SQ), 'am-1: the ghost cells of q are untouched')
   ! NS steps from u0
   qh = SQ ; qh(1:M) = u0
   call dev_memcpy_to_device(dst=q, src=qh)
   do s=1, NS
      call st%begin_step(bx, q)
      do kk=1, st%stages()
         call st%begin_stage(kk, bx, DT, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(kk)) then
            us => q
         else
            call st%stage_state_view(us)
         endif
         call residual(M, us, r)
         call st%end_stage(kk, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
   enddo
   call dev_memcpy_from_device(dst=qh, src=q)
   call check(maxval(abs(qh(1:M) - amp**NS * u0) / (amp**NS * u0)) <= tol_run, &
              'am-1: 20 steps give U^0 times the 20th power of the implicit amplification')
   call check(all(qh(1-NG:0) == SQ) .and. all(qh(M+1:) == SQ), 'am-1: the ghost cells of q are untouched (20 steps)')
   call dev_free(q)
   call st%destroy
   endsubroutine converged

   subroutine newton
   !< 2 iterations, the caller's solve in stage 2.
   type(stepper)           :: st                !< Stepper.
   type(box)               :: bx                !< Box.
   real(R_P)               :: u0(M), qh(1-NG:M+NG), eh(1-NG:M+NG), ustar(M), gam
   real(R_P), pointer      :: q(:) => null(), r(:), us(:), e(:) !< Solution (device), residual, stage state, E.
   integer(I4P)            :: kk, i, ierr      !< Counters, status.

   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   ustar = (1._R_P + 0.5_R_P * LAMBDA * DT) / (1._R_P - 0.5_R_P * LAMBDA * DT) * u0
   call st%initialize('am-1', FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=2_I4P)
   qh = SQ ; qh(1:M) = u0
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=qh)
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   call st%begin_step(bx, q)
   do kk=1, st%stages()
      call st%begin_stage(kk, bx, DT, q)
      call st%rhs_register_view(r)
      if (st%stage_state_is_q(kk)) then
         us => q
      else ! the caller's solve of U = E + gamma lambda U (linear: one Newton step), written into the stage state
         call st%stage_state_view(us)
         call st%explicit_part_view(e)
         gam = DT * st%stage_gamma(kk)
         call dev_memcpy_from_device(dst=eh, src=e)
         eh(1:M) = eh(1:M) / (1._R_P - gam * LAMBDA)
         call dev_memcpy_to_device(dst=us, src=eh)
      endif
      call residual(M, us, r)
      call st%end_stage(kk, bx, DT, q)
   enddo
   call st%finish_step(bx, DT, q)
   call dev_memcpy_from_device(dst=qh, src=q)
   print '(A,ES11.3)', '        am-1, a caller''s Newton step in stage 2: relative error', &
         maxval(abs(qh(1:M) - ustar) / ustar)
   call check(maxval(abs(qh(1:M) - ustar) / ustar) <= tol_conv, &
              'am-1: a caller''s Newton step through explicit_part() and stage_gamma() gives the implicit step')
   call dev_free(q)
   call st%destroy
   endsubroutine newton

   subroutine bounds
   !< The axis bounds of the iterated steps.
   type(stepper)          :: st   !< Stepper.
   type(lmm_coefficients) :: none !< No predictor.
   real(R_P)              :: br(3), bi(3) !< Bounds for 1, 2, 3 iterations.
   integer(I4P)           :: it   !< Iterations.

   none%k = 0_I4P
   do it=1, 3
      call st%initialize('am-1', FORM_MULTISTEP, lb=[1_I4P], ub=[4_I4P], components=.false., iterations=it)
      br(it) = st%real_axis_bound() ; bi(it) = st%imag_axis_bound()
      call st%destroy
      print '(A,I2,2F12.8)', '        am-1, iterations, real and imaginary bounds', it, br(it), bi(it)
   enddo
   call check(all(abs(br - 2._R_P) <= 1.e-6_R_P) .and. all(abs(bi - [0._R_P, 0._R_P, 2._R_P]) <= 1.e-6_R_P), &
              'am-1: the bounds of 1, 2, 3 iterations are forward Euler''s, Heun''s and the cubic''s')
   call check(abs(fixed_point_real_axis_bound(lmm('am-1'), none, 2_I4P) - br(2)) == 0._R_P, &
              'am-1: the stepper''s bounds are selah_lmm fixed_point_*_axis_bound')
   call check(lmm_real_axis_bound(lmm('am-1')) == 100._R_P .and. lmm_imag_axis_bound(lmm('am-1')) == 100._R_P, &
              'am-1 converged: A-stable (both bounds at the scan''s end, 100)')
   endsubroutine bounds

   subroutine bdf_stiff
   !< bdf-<k> on lambda dt = -100: the caller's Newton step against the stepper's fixed point.
   real(R_P), parameter    :: LS = -1.e4_R_P   !< lambda: lambda dt = -100.
   type(stepper)           :: st               !< Stepper.
   type(box)               :: bx               !< Box.
   type(lmm_coefficients)  :: c                !< Coefficients.
   real(R_P)               :: u0(M), qh(1-NG:M+NG), lh(1-NG:M+NG), eh(1-NG:M+NG), ustar(M), err(2), tol, gam
   real(R_P), pointer      :: q(:) => null(), r(:), us(:), e(:), lev(:) !< Solution (device), registers, a level.
   integer(I4P)            :: k, kk, j, i, how, ierr !< Counters, status.

   tol = merge(1.e-12_R_P, 1.e-4_R_P, R_P == R8P)
   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   do k=1, BDF_MAX_STEPS
      c = lmm(bdf_name(k))
      ustar = c%a(1) * u0                                ! the closed-form step: U^{n-j} = (1 + j/10) U^n
      do j=1, k - 1
         ustar = ustar + c%a(j+1) * (1._R_P + 0.1_R_P * j) * u0
      enddo
      ustar = ustar / (1._R_P - c%b(0) * LS * DT)
      do how=1, 2                                        ! 1: the caller's Newton; 2: the default iterations
         if (how == 1) then
            call st%initialize(bdf_name(k), FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false., &
                               iterations=2_I4P)
         else
            call st%initialize(bdf_name(k), FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false.)
         endif
         do j=1, st%history_levels()                     ! the solution levels U^{n-j}
            lh = SQ ; lh(1:M) = (1._R_P + 0.1_R_P * j) * u0
            call st%history_view(lev, j)
            call dev_memcpy_to_device(dst=lev, src=lh)
         enddo
         call st%resume_history(DT)
         qh = SQ ; qh(1:M) = u0
         call dev_memcpy_to_device(dst=q, src=qh)
         call st%begin_step(bx, q)
         do kk=1, st%stages()
            call st%begin_stage(kk, bx, DT, q)
            call st%rhs_register_view(r)
            if (st%stage_state_is_q(kk)) then
               us => q
            else
               call st%stage_state_view(us)
               if (how == 1) then                       ! U = E + gamma lambda U: U = E / (1 - gamma lambda)
                  call st%explicit_part_view(e)
                  gam = DT * st%stage_gamma(kk)
                  call dev_memcpy_from_device(dst=eh, src=e)
                  eh(1:M) = eh(1:M) / (1._R_P - gam * LS)
                  call dev_memcpy_to_device(dst=us, src=eh)
               endif
            endif
            call stiff_residual(M, LS, us, r)
            call st%end_stage(kk, bx, DT, q)
         enddo
         call st%finish_step(bx, DT, q)
         call dev_memcpy_from_device(dst=qh, src=q)
         err(how) = maxval(abs(qh(1:M) - ustar) / abs(ustar))
         call st%destroy
      enddo
      print '(A,ES10.2,A,ES10.2)', '        '//bdf_name(k)//', lambda dt = -100: Newton, relative error', err(1), &
            '; the default fixed point', err(2)
      call check(err(1) <= tol, bdf_name(k)//': a caller''s Newton step gives the closed-form implicit step')
      call check(err(2) > 1._R_P, bdf_name(k)//': the fixed-point iterations diverge at |gamma lambda| > 1')
   enddo
   call dev_free(q)
   endsubroutine bdf_stiff

   subroutine anderson
   !< am-1, iterations=2, one step of u' = lambda u: stage 2 solved by Anderson's acceleration (depth 8, rtol 1e-13)
   !< against the plain iteration U <- E + gamma R(U), the caller's loop in that stage either way.
   integer(I4P), parameter :: NCASE = 6           !< Cases.
   real(R_P),    parameter :: GL(NCASE) = [-0.5_R_P, -0.9_R_P, -2._R_P, -5._R_P, -20._R_P, 0._R_P] !< gamma lambda.
   type(stepper)           :: st                  !< Stepper.
   type(anderson_mixing)   :: aa                  !< Anderson.
   type(box)               :: bx                  !< Box.
   real(R_P)               :: u0(M), qh(1-NG:M+NG), ustar(M), lam(M), gl_cell(M), sums(18), err, gam, gl0, ratio
   real(R_P), pointer      :: q(:) => null(), r(:), us(:), e(:)
   integer(I4P)            :: kk, i, ic, how, it(2), ierr
   character(32)           :: label

   u0 = [(0.5_R_P + 0.0625_R_P * (i - 1), i=1, M)]
   call dev_alloc(fptr_dev=q, ubounds=[M+NG], lbounds=[1_I4P-NG], ierr=ierr)
   bx = box_interior(lb=[1_I4P-NG], ub=[M+NG], ngc=NG, components=.false.)
   call aa%initialize(8_I4P, rtol=1.e-13_R_P, max_iterations=2000_I4P)
   do ic=1, NCASE
      if (ic < NCASE) then                         ! one gamma lambda in every cell
         gl0 = GL(ic) ; ratio = 1._R_P
         write(label, '(A,F6.1)') 'gamma lambda =', GL(ic)
      else                                         ! a spectrum: gamma lambda from -0.5 to -20 over the cells
         gl0 = -0.5_R_P ; ratio = 40._R_P
         label = 'gamma lambda = -0.5 .. -20'
      endif
      gl_cell = [(gl0 * ratio**(real(i - 1, R_P) / (M - 1)), i=1, M)]
      lam = gl_cell / (0.5_R_P * DT)
      ustar = (1._R_P + 0.5_R_P * lam * DT) / (1._R_P - 0.5_R_P * lam * DT) * u0
      it = 0
      do how=1, 2                                  ! 1: Anderson; 2: the plain iteration (where it converges)
         if (how == 2 .and. any(abs(gl_cell) >= 1._R_P)) cycle
         call st%initialize('am-1', FORM_MULTISTEP, lb=[1_I4P-NG], ub=[M+NG], components=.false., iterations=2_I4P)
         qh = SQ ; qh(1:M) = u0
         call dev_memcpy_to_device(dst=q, src=qh)
         call st%begin_step(bx, q)
         do kk=1, st%stages()
            call st%begin_stage(kk, bx, DT, q)
            call st%rhs_register_view(r)
            if (st%stage_state_is_q(kk)) then
               us => q
            else
               call st%stage_state_view(us)
               call st%explicit_part_view(e)
               gam = DT * st%stage_gamma(kk)
               call aa%start
               do
                  call cell_residual(M, gl0, ratio, us, r)
                  call aa%residual(bx, gam, st%explicit_part(), st%rhs_register(), st%stage_state(), sums)
                  if (aa%converged(sums)) exit     ! with MPI: sums reduced (summed) over the ranks first
                  if (how == 1) then
                     call aa%mix(bx, st%stage_state(), sums)
                  else
                     call plain(M, gam, e, r, us)
                  endif
               enddo
               it(how) = aa%iterations
            endif
            call cell_residual(M, gl0, ratio, us, r)
            call st%end_stage(kk, bx, DT, q)
         enddo
         call st%finish_step(bx, DT, q)
         call dev_memcpy_from_device(dst=qh, src=q)
         err = maxval(abs(qh(1:M) - ustar)) / maxval(abs(ustar))
         if (how == 1) then
            print '(A,ES10.2,A,I4)', '        Anderson, '//label//': error', err, ', residuals', it(1)
            call check(err <= 1.e-12_R_P, 'anderson, '//trim(label)//': the implicit step within 1e-12')
         endif
         call st%destroy
      enddo
      if (it(2) > 0) then
         print '(A,I4)', '        plain iteration, '//label//': residuals', it(2)
         call check(2 * it(1) <= it(2), 'anderson, '//trim(label)//': at most half the plain iteration''s residuals')
      endif
   enddo
   call aa%destroy
   call dev_free(q)
   endsubroutine anderson

   subroutine cell_residual(n, gl0, ratio, q, r)
   !< R = lambda_j q per cell, lambda_j dt / 2 = gl0 ratio^((j - 1)/(n - 1)).
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: gl0, ratio  !< gamma lambda of cell 1, the ratio over the cells.
   real(R_P),    intent(in)    :: q(1-NG:)    !< State.
   real(R_P),    intent(inout) :: r(1-NG:)    !< Residual.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(q, r)
   !$omp OMPLOOP DEVICEPTR(q, r)
   do j=1, n
      r(j) = gl0 * ratio**((j - 1._R_P) / (n - 1)) / (0.5_R_P * DT) * q(j)
   enddo
   endsubroutine cell_residual

   subroutine plain(n, gam, e, r, us)
   !< The plain fixed-point iteration: us = e + gam r.
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: gam         !< gamma.
   real(R_P),    intent(in)    :: e(1-NG:)    !< E.
   real(R_P),    intent(in)    :: r(1-NG:)    !< R(us).
   real(R_P),    intent(inout) :: us(1-NG:)   !< Iterate.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(e, r, us)
   !$omp OMPLOOP DEVICEPTR(e, r, us)
   do j=1, n
      us(j) = e(j) + gam * r(j)
   enddo
   endsubroutine plain

   subroutine stiff_residual(n, ls, q, r)
   !< R = ls q over the cells.
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: ls          !< Rate.
   real(R_P),    intent(in)    :: q(1-NG:)    !< State.
   real(R_P),    intent(inout) :: r(1-NG:)    !< Residual.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(q, r)
   !$omp OMPLOOP DEVICEPTR(q, r)
   do j=1, n
      r(j) = ls * q(j)
   enddo
   endsubroutine stiff_residual

   subroutine residual(n, q, r)
   !< R = lambda q over the cells.
   integer(I4P), intent(in)    :: n           !< Cells.
   real(R_P),    intent(in)    :: q(1-NG:)    !< State.
   real(R_P),    intent(inout) :: r(1-NG:)    !< Residual.
   integer(I4P)                :: j           !< Cell.

   !$acc parallel loop independent DEVICEVAR(q, r)
   !$omp OMPLOOP DEVICEPTR(q, r)
   do j=1, n
      r(j) = LAMBDA * q(j)
   enddo
   endsubroutine residual
endprogram selah_test_fixed_point
