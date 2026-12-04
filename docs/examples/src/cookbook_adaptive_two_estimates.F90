!run adaptive-step-two-estimates cookbook_adaptive_two_estimates
program cookbook_adaptive_two_estimates
!< Cookbook, an adaptive step: pairs with two error estimates. dopri-853 combines its fifth- and third-order estimates
!< (dop853_error); bs-54 accepts a step when both of its fourth-order estimates do.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells of u' = t u^2, u(0) = 0.25, ..., 1
real(R_P),    parameter :: TOL=1.e-9_R_P
character(SCHEME_NAME_LEN), parameter :: PAIRS(2) = [character(SCHEME_NAME_LEN) :: SCHEME_DOPRI_853, SCHEME_BS_54]
type(stepper)           :: st
type(box)               :: bx
type(butcher_tableau)   :: bt
type(step_controller)   :: ctl
real(R_P), allocatable, target :: u(:)
real(R_P), pointer      :: us(:), r(:)
real(R_P)               :: u0(M), t, dt, dt_try, emax, esum, emax2, esum2, err
integer(I8P)            :: ncells
integer(I4P)            :: k, j, p
logical                 :: accept

u0 = [(0.25_R_P * j, j=1, M)]
bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
print '(A)', 'pair        estimates  steps accepted  rejected  largest error at t = 1'
do p=1, size(PAIRS)
   u = u0
   call st%initialize(trim(PAIRS(p)), FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   bt = butcher(trim(PAIRS(p)))
   call ctl%initialize(CONTROL_PI, min(bt%order, bt%embedded_order))
   t = 0._R_P ; dt = 1.e-2_R_P
   !region loop
   do while (t < 1._R_P)
      dt_try = min(dt, 1._R_P - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
         call st%rhs_register_view(r)
         r = (t + st%stage_time(k) * dt_try) * us**2
         call st%end_stage(k, bx, dt_try, u)
      enddo
      call st%step_error(bx, dt_try, u, TOL, TOL, emax, esum, ncells)                  ! the first estimate
      call st%step_error(bx, dt_try, u, TOL, TOL, emax2, esum2, ncells, second=.true.) ! the second
      ! with several boxes or ranks: reduce emax, emax2 (max), esum, esum2, ncells (sums) here
      if (PAIRS(p) == SCHEME_DOPRI_853) then
         err = dop853_error(esum, esum2, ncells)              ! DOP853's combination of the two
      else
         err = sqrt(max(esum, esum2) / ncells)                 ! bs-54: both estimates must pass
      endif
      call ctl%propose(dt_try, err, dt, accept)
      if (accept) then
         call st%finish_step(bx, dt_try, u)
         t = t + dt_try
      endif
   enddo
   !endregion loop
   print '(A10,I11,I16,I10,ES20.2)', PAIRS(p), merge(2, 1, allocated(bt%b_hat2)), ctl%accepted, ctl%rejected, &
         maxval(abs(u - 1._R_P / (1._R_P / u0 - 0.5_R_P)))
   call st%destroy
enddo
endprogram cookbook_adaptive_two_estimates
