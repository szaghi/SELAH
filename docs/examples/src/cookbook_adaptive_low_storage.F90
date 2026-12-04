!run adaptive-step-low-storage cookbook_adaptive_low_storage
program cookbook_adaptive_low_storage
!< Cookbook, an adaptive step: an embedded SSP pair in the two-register form plus its error accumulator; a rejected
!< step puts q^n back with reject_step.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells of u' = t u^2, u(0) = 0.25, ..., 1
real(R_P),    parameter :: TOL=1.e-6_R_P                     ! the tolerance on the largest scaled error
type(stepper)           :: st
type(box)               :: bx
type(butcher_tableau)   :: bt
type(step_controller)   :: ctl
real(R_P), allocatable, target :: u(:)
real(R_P), pointer      :: r(:)
real(R_P)               :: u0(M), t, dt, dt_try, emax, esum
integer(I8P)            :: ncells
integer(I4P)            :: k, j
logical                 :: accept

u0 = [(0.25_R_P * j, j=1, M)] ; u = u0
bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
call st%initialize(SCHEME_SSP_43, FORM_SHU_OSHER_2R, lb=[1_I4P], ub=[M], components=.false.)
bt = butcher(SCHEME_SSP_43)
call ctl%initialize(CONTROL_PI, bt%embedded_order)
print '(A,I2,A,I2)', 'registers: two-register form', registers_needed(SCHEME_SSP_43, FORM_SHU_OSHER_2R), &
      ', Butcher form', registers_needed(SCHEME_SSP_43, FORM_BUTCHER)
t = 0._R_P ; dt = 0.25_R_P                                  ! too large a first step: rejected
!region loop
do while (t < 1._R_P)
   dt_try = min(dt, 1._R_P - t)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt_try, u)
      call st%rhs_register_view(r)
      r = (t + st%stage_time(k) * dt_try) * u**2             ! every stage state is u itself in this form
      call st%end_stage(k, bx, dt_try, u)
   enddo
   call st%step_error(bx, dt_try, u, TOL, 0._R_P, emax, esum, ncells)  ! u is already u^{n+1} here
   call ctl%propose(dt_try, emax, dt, accept)
   if (accept) then
      call st%finish_step(bx, dt_try, u)
      t = t + dt_try
   else
      call st%reject_step(bx, u)                              ! u^n back, then the step again with dt
   endif
enddo
!endregion loop
print '(A,I4,A,I4)', 'steps accepted', ctl%accepted, ', rejected', ctl%rejected
print '(A,ES9.1)', 'largest error at t = 1: ', maxval(abs(u - 1._R_P / (1._R_P / u0 - 0.5_R_P)))
call st%destroy
endprogram cookbook_adaptive_low_storage
