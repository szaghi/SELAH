!run adaptive-step cookbook_adaptive_step
program cookbook_adaptive_step
!< Cookbook, an adaptive step: an embedded pair's error estimate and a PI controller drive the step, in the caller's
!< loop.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells of u' = t u^2, u(0) = 0.25, ..., 1
real(R_P),    parameter :: TOL=1.e-8_R_P                     ! the tolerance on the largest scaled error
type(stepper)           :: st
type(box)               :: bx
type(butcher_tableau)   :: bt
type(step_controller)   :: ctl
real(R_P), allocatable, target :: u(:)
real(R_P), pointer      :: us(:), r(:)
real(R_P)               :: u0(M), t, dt, dt_try, emax, esum, dt_min, dt_max
integer(I8P)            :: ncells
integer(I4P)            :: k, j, nres
logical                 :: accept

u0 = [(0.25_R_P * j, j=1, M)] ; u = u0
bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false., fsal=.true.)
bt = butcher(SCHEME_DOPRI_54)
call ctl%initialize(CONTROL_PI, bt%embedded_order)      ! the PI controller of the pair's order
t = 0._R_P ; dt = 1.e-3_R_P ; dt_min = huge(1._R_P) ; dt_max = 0._R_P ; nres = 0
!region loop
do while (t < 1._R_P)
   dt_try = min(dt, 1._R_P - t)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt_try, u)
      if (st%stage_needs_residual(k)) then                   ! not stage 1 of a step redone, or after an accepted one
         if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
         call st%rhs_register_view(r)
         r = (t + st%stage_time(k) * dt_try) * us**2         ! the caller's residual
         nres = nres + 1
      endif
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, 0._R_P, emax, esum, ncells)  ! atol = TOL, rtol = 0
   ! with several boxes or ranks: emax = the max over all of them (MPI_Allreduce, MPI_MAX) here
   call ctl%propose(dt_try, emax, dt, accept)               ! accept or reject, and the next step
   if (accept) then
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try ; dt_min = min(dt_min, dt_try) ; dt_max = max(dt_max, dt_try)
      if (any(u < 0._R_P)) then                              ! a limiter changing u: the carried residual is stale
         u = max(u, 0._R_P) ; call st%invalidate_residuals
      endif
   endif                                                     ! rejected: u is still u^n, redone with dt
enddo
!endregion loop
print '(A,I4,A,I4)', 'steps accepted', ctl%accepted, ', rejected', ctl%rejected
print '(A,ES9.1,A,ES9.1)', 'steps from', dt_min, ' to', dt_max
print '(A,I5,A,I5)', 'residuals evaluated', nres, ' of', st%stages() * (ctl%accepted + ctl%rejected)
print '(A,ES9.1)', 'largest error at t = 1: ', maxval(abs(u - 1._R_P / (1._R_P / u0 - 0.5_R_P)))
call st%destroy
endprogram cookbook_adaptive_step
