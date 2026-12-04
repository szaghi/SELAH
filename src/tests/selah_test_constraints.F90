!< SELAH test: inequality constraints on a step's result (stepper%step_constraint), on the host or the device.

#include "fundal.H"
program selah_test_constraints
!< SELAH test: inequality constraints on a step's result (stepper%step_constraint), on the host or the device.
!<
!< A field of 3 components on 4 cells, `bs-32` with the PI controller (atol = rtol = 1e-3) over [0, 2]: y1' = -100 y1
!< from 1 (non-negative), y2' = -1 from 1 (it crosses 0: no constraint), y3' = -100 y3 from -1 (non-positive):
!<+ **The premise.** Without constraints the controller's steps take y1 below 0 and y3 above 0 (the steps grow to
!<  the stability bound once the decay is below the tolerance, where bs-32's R(z) is negative).
!<+ **Constrained.** With [CONSTRAINT_NONNEGATIVE, CONSTRAINT_NONE, CONSTRAINT_NONPOSITIVE] a step whose ratio is
!<  below 1 is rejected and redone with dt 0.9 ratio: y1 >= 0 and y3 <= 0 after every step; y2 ends at -1 within 1e-6
!<  (R4P: 1e-4; its exact solution is linear, the scheme exact on it).
!<+ **The unconstrained path is bitwise unchanged.** On y' = -y (from 1, 2 and -3: admissible, far from 0), a run
!<  calling step_constraint after every step (its ratio always 1) takes the same steps and ends on the same q,
!<  bitwise, as a run that never calls it.
use penf, only : I4P, I8P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: NV = 3_I4P, NC = 4_I4P, NMAX = 5000_I4P !< Components, cells, steps at most.
real(R_P)               :: dts0(NMAX), dts1(NMAX), q0(NV,NC), q1(NV,NC), y1min, y3max, y2end
integer(I4P)            :: n0, n1, nred

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call run(100._R_P, .false., dts0, n0, q0, y1min, y3max, y2end, nred)
print '(A,ES12.3E3,A,ES12.3E3,A,I5)', '        unconstrained: min y1', y1min, ', max y3', y3max, ', steps', n0
call check(y1min < 0._R_P .and. y3max > 0._R_P, 'premise: without constraints the steps take y1 below 0 and y3 above 0')
call run(100._R_P, .true., dts0, n0, q0, y1min, y3max, y2end, nred)
print '(A,ES12.3E3,A,ES12.3E3,A,I5,A,I4,A,F12.8)', '        constrained:   min y1', y1min, ', max y3', y3max, ', steps', &
      n0, ', redone by the constraint', nred, ', y2(2)', y2end
call check(y1min >= 0._R_P .and. y3max <= 0._R_P, 'constrained: y1 >= 0 and y3 <= 0 after every step')
call check(nred > 0, 'constrained: some steps redone by the constraint')
call check(abs(y2end + 1._R_P) <= merge(1.e-6_R_P, 1.e-4_R_P, R_P == R8P), &
           'constrained: the unconstrained component unaffected (y2(2) = -1)')
call run(1._R_P, .false., dts0, n0, q0, y1min, y3max, y2end, nred, smooth=.true.)
call run(1._R_P, .true., dts1, n1, q1, y1min, y3max, y2end, nred, smooth=.true.)
print '(A,2I5,A,I3)', '        smooth: steps without and with step_constraint', n0, n1, ', redone', nred
call check(n0 == n1 .and. all(dts0(1:n0) == dts1(1:n1)) .and. all(q0 == q1) .and. nred == 0, &
           'the unconstrained path is bitwise unchanged by step_constraint')
if (failures > 0) error stop 'selah_test_constraints: failed'
print '(A)', 'selah_test_constraints: ok'

contains
   subroutine run(lam, constrained, dts, n, qend, y1min, y3max, y2end, nred, smooth)
   !< The adaptive run over [0, 2] (smooth: every component y' = -y from 1, 2, -3).
   real(R_P),    intent(in)           :: lam          !< Decay rate.
   logical,      intent(in)           :: constrained  !< Call step_constraint.
   real(R_P),    intent(out)          :: dts(:)       !< The accepted steps.
   integer(I4P), intent(out)          :: n            !< Their number.
   real(R_P),    intent(out)          :: qend(NV,NC)  !< The last q.
   real(R_P),    intent(out)          :: y1min, y3max, y2end !< Extremes of y1 and y3, y2 at the end.
   integer(I4P), intent(out)          :: nred         !< Steps redone by the constraint.
   logical,      intent(in), optional :: smooth       !< The smooth problem.
   type(stepper)                      :: st
   type(step_controller)              :: ctl
   type(box)                          :: bx
   real(R_P), pointer                 :: u(:,:) => null(), us(:,:), r(:,:)
   real(R_P)                          :: h(NV,NC), t, dt, dt_try, emax, esum, ratio
   integer(I8P)                       :: ncells
   integer(I4P)                       :: k, ierr
   logical                            :: accept, sm

   sm = .false. ; if (present(smooth)) sm = smooth
   call dev_alloc(fptr_dev=u, ubounds=[NV, NC], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   if (sm) then
      h(1,:) = 1._R_P ; h(2,:) = 2._R_P ; h(3,:) = -3._R_P
   else
      h(1,:) = 1._R_P ; h(2,:) = 1._R_P ; h(3,:) = -1._R_P
   endif
   call dev_memcpy_to_device(dst=u, src=h)
   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[NV, NC], ngc=0_I4P, components=.true.)
   call st%initialize('bs-32', FORM_BUTCHER, lb=[1_I4P, 1_I4P], ub=[NV, NC], components=.true.)
   call ctl%initialize(CONTROL_PI, 3_I4P)
   t = 0._R_P ; dt = 1.e-3_R_P ; n = 0 ; nred = 0 ; y1min = 1._R_P ; y3max = -1._R_P
   do while (t < 2._R_P .and. n < size(dts))
      dt_try = min(dt, 2._R_P - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         if (st%stage_needs_residual(k)) call residual(lam, sm, us, r)
         call st%end_stage(k, bx, dt_try, u)
      enddo
      if (constrained) then                       ! the constraint first: a step it limits is redone, not judged
         call st%step_constraint(bx, dt_try, u, [CONSTRAINT_NONNEGATIVE, CONSTRAINT_NONE, CONSTRAINT_NONPOSITIVE], &
                                 ratio)
         if (ratio <= 0._R_P) error stop 'selah_test_constraints: q itself is not admissible'
         if (ratio < 1._R_P) then
            call st%reject_step(bx, u)
            dt = 0.9_R_P * ratio * dt_try ; nred = nred + 1
            cycle
         endif
      endif
      call st%step_error(bx, dt_try, u, 1.e-3_R_P, 1.e-3_R_P, emax, esum, ncells)
      call ctl%propose(dt_try, emax, dt, accept)
      if (accept) then
         call st%finish_step(bx, dt_try, u)
         n = n + 1 ; dts(n) = dt_try ; t = t + dt_try
         call dev_memcpy_from_device(dst=h, src=u)
         y1min = min(y1min, minval(h(1,:))) ; y3max = max(y3max, maxval(h(3,:)))
      else
         call st%reject_step(bx, u)
      endif
   enddo
   call dev_memcpy_from_device(dst=h, src=u)
   qend = h ; y2end = h(2,1)
   call st%destroy
   call dev_free(u)
   endsubroutine run

   subroutine residual(lam, smooth, us, r)
   !< y1' = -lam y1, y2' = -1, y3' = -lam y3 (smooth: y' = -y every component).
   real(R_P), intent(in)    :: lam           !< Rate.
   logical,   intent(in)    :: smooth        !< The smooth problem.
   real(R_P), intent(in)    :: us(1:,1:)     !< State.
   real(R_P), intent(inout) :: r(1:,1:)      !< Residual.
   integer(I4P)             :: i             !< Cell.

   !$acc parallel loop independent DEVICEVAR(us, r)
   !$omp OMPLOOP DEVICEPTR(us, r)
   do i=1, NC
      if (smooth) then
         r(1,i) = -us(1,i) ; r(2,i) = -us(2,i) ; r(3,i) = -us(3,i)
      else
         r(1,i) = -lam * us(1,i) ; r(2,i) = -1._R_P ; r(3,i) = -lam * us(3,i)
      endif
   enddo
   endsubroutine residual
endprogram selah_test_constraints
