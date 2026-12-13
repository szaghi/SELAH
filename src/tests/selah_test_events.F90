!< SELAH test: event location on the step's dense output, on the host or the device.

#include "fundal.H"
program selah_test_events
!< SELAH test: event location on the step's dense output, on the host or the device.
!<
!< dopri-54 at a fixed step, its continuous extension giving the events' values at the locator's trial points (two
!< values of a rank-1 field, copied to the host), tolerance 1e-10 of the step:
!<+ **Zeros.** y'' = -y (y = cos t, y' = -sin t): the 20 zeros of y, t = (k + 1/2) pi, each within 10 times the
!<  interpolant's error there (its largest over the trial points against cos t) plus the tolerance; at most 8 trial
!<  points per zero.
!<+ **Two in one step.** y - 1/2 and y + 1/2 cross in the same step of 1.5 from t = 0.75 (at pi/3 and 2 pi/3): both
!<  found, in order, the second after `resume` (within 1e-2 of pi/3 and 2 pi/3: the step's own error is 5e-3).
!<+ **A bouncing ball.** y' = v, v' = -9.81 from y = 1, v = 0, the impact a terminal event falling only (v -> -0.8 v,
!<  restart): the first 5 impacts at their exact times within 1e-8 (the extension reproduces the parabola).
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
real(R_P), parameter :: PI = acos(-1._R_P)
integer, parameter   :: P_OSC = 1, P_BALL = 2 !< The residuals.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
#if !defined _R_P_IS_R4P
call zeros
call two_in_one_step
call bouncing_ball
#else
print '(A)', '  skip  events: located to 1e-10 of the step, beyond R4P'
#endif

if (failures > 0) error stop 'selah_test_events: failed'
print '(A)', 'selah_test_events: ok'

contains
   subroutine zeros
   !< The 20 zeros of y = cos t.
   type(stepper)       :: st
   type(event_locator) :: ev
   type(box)           :: bx
   real(R_P), pointer  :: u(:)=>null(), v(:)=>null()
   real(R_P)           :: h(2), t, dt, err_i, worst, theta
   integer(I4P)        :: nfound, maxeval, ierr

   call dev_alloc(fptr_dev=u, ubounds=[2_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[2_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=[1._R_P, 0._R_P])
   bx = box_interior(lb=[1_I4P], ub=[2_I4P], ngc=0_I4P, components=.false.)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[2_I4P], components=.false.)
   call ev%initialize(1_I4P)
   call ev%start([1._R_P])
   dt = 0.1_R_P ; t = 0._R_P ; nfound = 0 ; maxeval = 0 ; err_i = 0._R_P ; worst = 0._R_P
   do while (nfound < 20)
      call one_step(st, bx, t, dt, u, P_OSC)
      call dev_memcpy_from_device(dst=h, src=u)
      call ev%step(t, dt, [h(1)])
      do while (ev%locating())
         theta = ev%next_theta()
         call st%dense_output(theta, bx, dt, u, v)
         call dev_memcpy_from_device(dst=h, src=v)
         err_i = max(err_i, abs(h(1) - cos(t + theta * dt)))
         call ev%update([h(1)])
         if (ev%event() > 0) then
            nfound = nfound + 1
            maxeval = max(maxeval, ev%evaluations)
            worst = max(worst, abs(ev%event_time() - (nfound - 0.5_R_P) * PI))
            call ev%resume
         endif
      enddo
      t = t + dt
   enddo
   print '(A,ES10.2,A,ES10.2,A,I3)', '        zeros of cos t: largest time error', worst, ', interpolant error', err_i, &
                                     ', trial points per zero at most', maxeval
   call check(worst <= 10._R_P * err_i + 1.e-10_R_P * dt, 'zeros: the 20 zeros of cos t within 10 times the '// &
              'interpolant''s error plus the tolerance')
   call check(maxeval <= 8, 'zeros: at most 8 trial points per zero at tolerance 1e-10')
   call st%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine zeros

   subroutine two_in_one_step
   !< y - 1/2 and y + 1/2 in one step: both, in order.
   type(stepper)       :: st
   type(event_locator) :: ev
   type(box)           :: bx
   real(R_P), pointer  :: u(:)=>null(), v(:)=>null()
   real(R_P)           :: h(2), t, dt, te(2)
   integer(I4P)        :: ie(2), nfound, ierr

   call dev_alloc(fptr_dev=u, ubounds=[2_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[2_I4P], lbounds=[1_I4P], ierr=ierr)
   t = 0.75_R_P ; dt = 1.5_R_P
   call dev_memcpy_to_device(dst=u, src=[cos(t), -sin(t)])
   bx = box_interior(lb=[1_I4P], ub=[2_I4P], ngc=0_I4P, components=.false.)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[2_I4P], components=.false.)
   call ev%initialize(2_I4P)
   call ev%start([cos(t) - 0.5_R_P, cos(t) + 0.5_R_P])
   call one_step(st, bx, t, dt, u, P_OSC)
   call dev_memcpy_from_device(dst=h, src=u)
   call ev%step(t, dt, [h(1) - 0.5_R_P, h(1) + 0.5_R_P])
   nfound = 0 ; te = 0._R_P ; ie = 0
   do while (ev%locating())
      call st%dense_output(ev%next_theta(), bx, dt, u, v)
      call dev_memcpy_from_device(dst=h, src=v)
      call ev%update([h(1) - 0.5_R_P, h(1) + 0.5_R_P])
      if (ev%event() > 0) then
         nfound = nfound + 1
         if (nfound <= 2) then
            te(nfound) = ev%event_time() ; ie(nfound) = ev%event()
         endif
         call ev%resume
      endif
   enddo
   print '(A,2(I2,F10.6))', '        two in one step (event, time):', ie(1), te(1), ie(2), te(2)
   ! the step of 1.5 has an error of its own of 5e-3: the times are those of its dense output, within 1e-2 of the exact
   call check(nfound == 2 .and. all(ie == [1_I4P, 2_I4P]) .and. abs(te(1) - PI / 3._R_P) < 1.e-2_R_P .and. &
              abs(te(2) - 2._R_P * PI / 3._R_P) < 1.e-2_R_P, 'two in one step: both found, in order')
   call st%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine two_in_one_step

   subroutine bouncing_ball
   !< y' = v, v' = -9.81; impacts terminal, falling only; v -> -0.8 v.
   real(R_P), parameter :: G = 9.81_R_P, E = 0.8_R_P
   type(stepper)        :: st
   type(event_locator)  :: ev
   type(box)            :: bx
   real(R_P), pointer   :: u(:)=>null(), v(:)=>null()
   real(R_P)            :: h(2), t, dt, t_exact, v_up, worst
   integer(I4P)         :: nimpact, ierr

   call dev_alloc(fptr_dev=u, ubounds=[2_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=v, ubounds=[2_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=u, src=[1._R_P, 0._R_P])
   bx = box_interior(lb=[1_I4P], ub=[2_I4P], ngc=0_I4P, components=.false.)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[2_I4P], components=.false.)
   call ev%initialize(1_I4P, direction=[-1_I4P], terminal=[.true.])
   call ev%start([1._R_P])
   dt = 0.05_R_P ; t = 0._R_P ; nimpact = 0 ; worst = 0._R_P
   t_exact = sqrt(2._R_P / G) ; v_up = G * t_exact * E
   do while (nimpact < 5)
      call one_step(st, bx, t, dt, u, P_BALL)
      call dev_memcpy_from_device(dst=h, src=u)
      call ev%step(t, dt, [h(1)])
      do while (ev%locating())
         call st%dense_output(ev%next_theta(), bx, dt, u, v)
         call dev_memcpy_from_device(dst=h, src=v)
         call ev%update([h(1)])
      enddo
      if (ev%event() > 0) then ! the impact: restart from it, the ball on the ground going up
         nimpact = nimpact + 1
         worst = max(worst, abs(ev%event_time() - t_exact))
         call st%dense_output(ev%event_theta(), bx, dt, u, v)
         call dev_memcpy_from_device(dst=h, src=v)
         call dev_memcpy_to_device(dst=u, src=[0._R_P, -E * h(2)])
         t = ev%event_time()
         call ev%start([0._R_P])
         t_exact = t_exact + 2._R_P * v_up / G ; v_up = E * v_up
      else
         t = t + dt
      endif
   enddo
   print '(A,ES10.2)', '        bouncing ball: the largest error of the 5 impact times', worst
   call check(worst <= 1.e-8_R_P, 'bouncing ball: 5 impacts at their exact times within 1e-8')
   call st%destroy
   call dev_free(u) ; call dev_free(v)
   endsubroutine bouncing_ball

   subroutine one_step(st, bx, t, dt, u, problem)
   !< One dopri-54 step of the problem, from t.
   type(stepper),      intent(inout) :: st
   type(box),          intent(in)    :: bx
   real(R_P),          intent(in)    :: t, dt
   real(R_P), pointer, intent(inout) :: u(:)
   integer,            intent(in)    :: problem
   real(R_P), pointer                :: us(:), r(:)
   integer(I4P)                      :: k

   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      call residual(us, r, problem)
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%finish_step(bx, dt, u)
   endsubroutine one_step

   subroutine residual(us, r, problem)
   !< y'' = -y (problem 1) or the falling ball (2), as a first-order system of the field's two values.
   real(R_P), intent(in)    :: us(1:)
   real(R_P), intent(inout) :: r(1:)
   integer,   intent(in)    :: problem

   !$acc serial DEVICEVAR(us, r)
#if defined DEV_OMP
   !$omp target DEVICEPTR(us, r)
#endif
   r(1) = us(2)
   if (problem == P_OSC) then
      r(2) = -us(1)
   else
      r(2) = -9.81_R_P
   endif
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine residual
endprogram selah_test_events
