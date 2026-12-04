!run adaptive-step-constraints cookbook_adaptive_constraints
program cookbook_adaptive_constraints
!< Cookbook, an adaptive step with an inequality constraint: a decaying concentration that must stay non-negative.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells; component 1 decays, component 2 is free
real(R_P),    parameter :: K_DECAY=100._R_P                  ! c' = -100 c: below the tolerance, the steps grow
type(stepper)           :: st
type(box)               :: bx
type(step_controller)   :: ctl
real(R_P), allocatable, target :: u(:,:)
real(R_P), pointer      :: us(:,:), r(:,:)
real(R_P)               :: t, dt, dt_try, emax, esum, ratio, cmin
integer(I8P)            :: ncells
integer(I4P)            :: k, how, nstep, nredo
logical                 :: accept

print '(A,5I3)', 'the codes of none, >= 0, > 0, <= 0, < 0:', CONSTRAINT_NONE, CONSTRAINT_NONNEGATIVE, &
      CONSTRAINT_POSITIVE, CONSTRAINT_NONPOSITIVE, CONSTRAINT_NEGATIVE
print '(A)', '                      steps  redone   smallest c over the run'
do how=1, 2                                                ! 1: no constraint; 2: c >= 0
   !region loop
   allocate(u(2,M)) ; u(1,:) = 1._R_P ; u(2,:) = 1._R_P   ! (component, cell): c, and a free quantity
   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[2_I4P, M], ngc=0_I4P, components=.true.)
   call st%initialize('bs-32', FORM_BUTCHER, lb=[1_I4P, 1_I4P], ub=[2_I4P, M], components=.true.)
   call ctl%initialize(CONTROL_PI, 3_I4P)
   t = 0._R_P ; dt = 1.e-3_R_P ; nstep = 0 ; nredo = 0 ; cmin = 1._R_P
   do while (t < 1._R_P)
      dt_try = min(dt, 1._R_P - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then
            us => u
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         if (st%stage_needs_residual(k)) then              ! a redone step reuses stage 1's residual
            r(1,:) = -K_DECAY * us(1,:) ; r(2,:) = -1._R_P
         endif
         call st%end_stage(k, bx, dt_try, u)
      enddo
      if (how == 2) then                                   ! the constraint before the error estimate
         call st%step_constraint(bx, dt_try, u, [CONSTRAINT_NONNEGATIVE, CONSTRAINT_NONE], ratio)
         ! with MPI: ratio reduced (min) over the ranks first
         if (ratio < 1._R_P) then                          ! redo it shorter: the step's path is not straight
            call st%reject_step(bx, u)
            dt = 0.9_R_P * ratio * dt_try ; nredo = nredo + 1
            cycle
         endif
      endif
      call st%step_error(bx, dt_try, u, 1.e-3_R_P, 1.e-3_R_P, emax, esum, ncells)
      call ctl%propose(dt_try, emax, dt, accept)
      if (accept) then
         call st%finish_step(bx, dt_try, u)
         t = t + dt_try ; nstep = nstep + 1 ; cmin = min(cmin, minval(u(1,:)))
      else
         call st%reject_step(bx, u)
      endif
   enddo
   !endregion loop
   print '(A,2I8,ES26.3E3)', merge('no constraint', 'c >= 0       ', how == 1), nstep, nredo, cmin
   call st%destroy
   deallocate(u)
enddo
endprogram cookbook_adaptive_constraints
