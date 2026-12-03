!< SELAH test: the SSP linear multistep schemes, fixed and variable step (lmm-ssp-*, lmm-ssp-vss-*), in the stepper.

#include "fundal.H"
program selah_test_lmm_ssp
!< SELAH test: the SSP linear multistep schemes, fixed and variable step (lmm-ssp-*, lmm-ssp-vss-*), in the stepper.
!<
!< On y' = -y^2, y(0) = 1 (exact y = 1/(1 + t)), through FORM_MULTISTEP with its built-in (SSP) start-up:
!<+ **The coefficients.** At a constant step lmm(name) is the fixed-step scheme: order 2 or 3 by polynomial exactness;
!<  the SSP coefficients 1/2, 1/3, 1/2 of lmm-ssp-32, -43, -53 (the stepper's ssp_coefficient() the same, and its
!<  stage_euler_fraction(1) = b_1/a_1 = 1/C); the variable-step formula at omega = k - 1 has FOODIE's fixed-step
!<  literals to one rounding (3/4, 1/4, 3/2; 16/27, 11/27, 16/9, 4/9; 25/32, 7/32, 25/16, 5/16).
!<+ **Fixed = variable step at a constant step.** 40 steps of lmm-ssp-32, -43, -53 and of their -vss- twins: q
!<  bitwise equal (one implementation, omega = k - 1 exactly).
!<+ **The observed order with a varying step** (R8P), n .. 8 n steps of mean dt = 1/n to about t = 1: the steps cycle
!<  x1, x1.5, x2/3 (FOODIE's defect F1 test, audit §2) for lmm-ssp-vss-32, -43, -53 (n = 32); for lmm-ssp-vss-22 and
!<  -33, whose coefficients need omega >= 1 and omega >= 2 to be non-negative (a cycling step breaks both), the step
!<  decreases smoothly (dt_n = h (1 - 0.4 t_n)). The finest pair of resolutions within 0.15 of the order. lmm-ssp-vss-33
!<  runs n = 48 .. 384: near omega = 2 its spurious roots are the cube roots of unity, on the unit circle, so the
!<  start-up's O(dt^3) perturbation survives as an oscillation of period 3 steps, whose phase at the end depends on the
!<  step count mod 3 (32 .. 256 gave 4.1, 2.0, 4.2; with an exact history, 2.8 .. 3.0 at any count). FOODIE's formula,
!<  the previous step's dt and ratios off by one, gave 0.3 to 1.6 on the cycling step.
!<+ **A restart with the steps.** lmm-ssp-vss-43 on the cycling step, checkpointed after 20 steps (q, every level,
!<  history_step(1..3)) and restarted with resume_history(dts): bitwise the uninterrupted run.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
character(SCHEME_NAME_LEN), parameter :: FIXED(3) = [character(SCHEME_NAME_LEN) :: SCHEME_LMM_SSP_32, &
                                                     SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_53]
character(SCHEME_NAME_LEN), parameter :: TWIN(3) = [character(SCHEME_NAME_LEN) :: SCHEME_LMM_SSP_VSS_32, &
                                                    SCHEME_LMM_SSP_VSS_43, SCHEME_LMM_SSP_VSS_53]
real(R_P), parameter :: CSSP(3) = [0.5_R_P, 1._R_P / 3._R_P, 0.5_R_P]
type(lmm_coefficients) :: c
type(stepper)          :: st
integer(I4P)           :: i, k, p
logical                :: vss
real(R_P)              :: qa, qb, ta, tb

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
! the coefficients at a constant step
do i=1, 3
   c = lmm(trim(FIXED(i)))
   call lmm_ssp_family(trim(FIXED(i)), k, p, vss)
   call check(lmm_order(c) == p .and. .not. vss, trim(FIXED(i))//': exact to its order, not beyond')
   call check(abs(lmm_ssp_coefficient(c) - CSSP(i)) <= 4._R_P * epsilon(1._R_P), trim(FIXED(i))//': SSP coefficient')
   call st%initialize(trim(FIXED(i)), FORM_MULTISTEP, lb=[1_I4P], ub=[1_I4P], components=.false.)
   call check(abs(st%ssp_coefficient() - CSSP(i)) <= 4._R_P * epsilon(1._R_P), &
              trim(FIXED(i))//': the stepper''s ssp_coefficient()')
   call st%destroy
enddo
c = lmm(SCHEME_LMM_SSP_32)
call check(c%a(1) == 3._R_P/4._R_P .and. c%a(3) == 1._R_P/4._R_P .and. c%b(1) == 3._R_P/2._R_P, &
           'lmm-ssp-32: 3/4, 1/4, 3/2')
c = lmm(SCHEME_LMM_SSP_43)
call check(c%a(1) == 16._R_P/27._R_P .and. c%a(4) == 11._R_P/27._R_P .and. c%b(1) == 16._R_P/9._R_P .and. &
           c%b(4) == 4._R_P/9._R_P, 'lmm-ssp-43: 16/27, 11/27, 16/9, 4/9')
c = lmm(SCHEME_LMM_SSP_53)
call check(c%a(1) == 25._R_P/32._R_P .and. c%a(5) == 7._R_P/32._R_P .and. c%b(1) == 25._R_P/16._R_P .and. &
           c%b(5) == 5._R_P/16._R_P, 'lmm-ssp-53: 25/32, 7/32, 25/16, 5/16')
c = lmm(SCHEME_LMM_SSP_VSS_33)
call check(lmm_order(c) == 3 .and. lmm_ssp_coefficient(c) == 0._R_P, &
           'lmm-ssp-vss-33 at a constant step: order 3, not SSP (the coefficient of u^n is 0)')
! fixed = variable step at a constant step
do i=1, 3
   call run(trim(FIXED(i)), 0, 40, qa, ta)
   call run(trim(TWIN(i)), 0, 40, qb, tb)
   call check(qa == qb .and. ta == tb, trim(FIXED(i))//' = '//trim(TWIN(i))//' at a constant step, bitwise')
enddo
! the observed orders with a varying step
#ifndef _R_P_IS_R4P
call order(SCHEME_LMM_SSP_VSS_32, 1, 32, 2._R8P)
call order(SCHEME_LMM_SSP_VSS_43, 1, 32, 3._R8P)
call order(SCHEME_LMM_SSP_VSS_53, 1, 32, 3._R8P)
call order(SCHEME_LMM_SSP_VSS_33, 2, 48, 3._R8P)
call order(SCHEME_LMM_SSP_VSS_22, 2, 32, 2._R8P)
#endif
call restart
if (failures > 0) error stop 'selah_test_lmm_ssp: failed'
print '(A)', 'selah_test_lmm_ssp: ok'

contains
   pure function step_of(pattern, h, s, t) result(dt)
   !< The step s of a pattern: 0 constant h; 1 cycling h, 1.5 h, h/1.5; 2 decreasing h (1 - 0.4 t).
   integer(I4P), intent(in) :: pattern !< Pattern.
   real(R_P),    intent(in) :: h       !< Mean step.
   integer(I4P), intent(in) :: s       !< Step, from 1.
   real(R_P),    intent(in) :: t       !< Time at its start.
   real(R_P)                :: dt      !< Step.
   real(R_P), parameter     :: CYCLE3(3) = [1._R_P, 1.5_R_P, 1._R_P / 1.5_R_P] !< The cycling ratios.

   select case(pattern)
   case(1)
      dt = h * CYCLE3(mod(s - 1_I4P, 3_I4P) + 1_I4P)
   case(2)
      dt = h * (1._R_P - 0.4_R_P * t)
   case default
      dt = h
   endselect
   endfunction step_of

   subroutine run(name, pattern, n, y, t)
   !< n steps of y' = -y^2 from y(0) = 1, mean step 1/n.
   character(*), intent(in)  :: name    !< Scheme.
   integer(I4P), intent(in)  :: pattern !< Step pattern.
   integer(I4P), intent(in)  :: n       !< Steps.
   real(R_P),    intent(out) :: y       !< y at the end.
   real(R_P),    intent(out) :: t       !< Time at the end.
   type(stepper)             :: sm      !< Stepper.
   real(R_P), pointer        :: q(:) => null() !< State (device memory in a device build).
   real(R_P)                 :: hq(1)   !< Its host copy.
   integer(I4P)              :: s, ierr !< Step, status.

   call sm%initialize(name, FORM_MULTISTEP, lb=[1_I4P], ub=[1_I4P], components=.false.)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   hq = 1._R_P ; t = 0._R_P
   call dev_memcpy_to_device(dst=q, src=hq)
   do s=1, n
      call advance(sm, q, t, step_of(pattern, 1._R_P / n, s, t))
   enddo
   call dev_memcpy_from_device(dst=hq, src=q)
   y = hq(1)
   call dev_free(q)
   call sm%destroy
   endsubroutine run

   subroutine advance(sm, q, t, dt)
   !< One step of y' = -y^2.
   type(stepper), intent(inout)     :: sm    !< Stepper.
   real(R_P),     pointer, intent(inout) :: q(:) !< State (device memory in a device build).
   real(R_P),     intent(inout)     :: t     !< Time.
   real(R_P),     intent(in)        :: dt    !< Step.
   type(box)                        :: bx    !< Box.
   real(R_P), pointer               :: r(:), u(:) !< Residual register, stage state.
   integer(I4P)                     :: k     !< Stage.

   bx = box_interior(lb=[1_I4P], ub=[1_I4P], ngc=0_I4P, components=.false.)
   call sm%begin_step(bx, q)
   do k=1, sm%stages()
      call sm%begin_stage(k, bx, dt, q)
      if (sm%stage_state_is_q(k)) then
         u => q
      else
         call sm%stage_state_view(u)
      endif
      call sm%rhs_register_view(r)
      call residual(u, r)
      call sm%end_stage(k, bx, dt, q)
   enddo
   call sm%finish_step(bx, dt, q)
   t = t + dt
   endsubroutine advance

   subroutine order(name, pattern, n0, p)
   !< The observed order on y' = -y^2 with a step pattern, n0 .. 8 n0 steps.
   character(*), intent(in) :: name    !< Scheme.
   integer(I4P), intent(in) :: pattern !< Step pattern.
   integer(I4P), intent(in) :: n0      !< Steps of the coarsest run.
   real(R8P),    intent(in) :: p       !< Order.
   integer(I4P), parameter  :: NR = 4  !< Resolutions.
   real(R8P)                :: e(NR), o(NR-1) !< Errors, orders.
   real(R_P)                :: y, t    !< End state and time.
   integer(I4P)             :: j       !< Resolution.

   do j=1, NR
      call run(name, pattern, n0 * 2**(j - 1), y, t)
      e(j) = abs(real(y, R8P) - 1._R8P / (1._R8P + real(t, R8P)))
   enddo
   o = log(e(1:NR-1) / e(2:NR)) / log(2._R8P)
   print '(A,4ES11.3,A,3F7.3)', '        '//name//': errors', e, '  orders', o
   call check(abs(o(NR-1) - p) <= 0.15_R8P, name//': the observed order with a varying step, within 0.15')
   endsubroutine order

   subroutine restart
   !< lmm-ssp-vss-43 on the cycling step: a checkpoint (q, every level, the steps) and a restart, bitwise.
   type(stepper)          :: sa, sb       !< Uninterrupted, restarted.
   real(R_P), pointer     :: qa(:) => null(), qb(:) => null() !< States (device memory in a device build).
   real(R_P), pointer     :: h(:)         !< A level.
   real(R_P), allocatable :: lev(:), dts(:) !< The checkpoint's levels and steps.
   real(R_P)              :: ta, tb, ha(1), hb(1) !< Times, host copies.
   integer(I4P)           :: s, j, n, ierr !< Step, level, levels, status.

   call dev_alloc(fptr_dev=qa, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=qb, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   call sa%initialize(SCHEME_LMM_SSP_VSS_43, FORM_MULTISTEP, lb=[1_I4P], ub=[1_I4P], components=.false.)
   ha = 1._R_P ; ta = 0._R_P
   call dev_memcpy_to_device(dst=qa, src=ha)
   do s=1, 20
      call advance(sa, qa, ta, step_of(1_I4P, 0.01_R_P, s, ta))
   enddo
   n = sa%history_levels()
   allocate(lev(n), dts(3))
   do j=1, n
      call sa%history_view(h, j)
      call dev_memcpy_from_device(dst=lev(j:j), src=h)
   enddo
   dts = [(sa%history_step(j), j=1, 3)]
   call sb%initialize(SCHEME_LMM_SSP_VSS_43, FORM_MULTISTEP, lb=[1_I4P], ub=[1_I4P], components=.false.)
   do j=1, n
      call sb%history_view(h, j)
      call dev_memcpy_to_device(dst=h, src=lev(j:j))
   enddo
   call sb%resume_history(dts)
   call dev_memcpy_from_device(dst=ha, src=qa)
   call dev_memcpy_to_device(dst=qb, src=ha)
   tb = ta
   do s=21, 40
      call advance(sa, qa, ta, step_of(1_I4P, 0.01_R_P, s, ta))
      call advance(sb, qb, tb, step_of(1_I4P, 0.01_R_P, s, tb))
   enddo
   call dev_memcpy_from_device(dst=ha, src=qa)
   call dev_memcpy_from_device(dst=hb, src=qb)
   call check(n == 6 .and. all(ha == hb) .and. ta == tb, &
              'lmm-ssp-vss-43: restarted with its levels and steps (resume_history(dts)), bitwise')
   call dev_free(qa) ; call dev_free(qb)
   call sa%destroy ; call sb%destroy
   endsubroutine restart

   subroutine residual(u, r)
   !< r = -u^2 on the one cell, on the host or the device.
   real(R_P), intent(in)    :: u(1:) !< State.
   real(R_P), intent(inout) :: r(1:) !< Residual.
   integer(I4P)             :: j     !< Cell.

   !$acc parallel loop independent DEVICEVAR(u, r)
   !$omp OMPLOOP DEVICEPTR(u, r)
   do j=1, 1
      r(j) = -u(j)**2
   enddo
   endsubroutine residual
endprogram selah_test_lmm_ssp
