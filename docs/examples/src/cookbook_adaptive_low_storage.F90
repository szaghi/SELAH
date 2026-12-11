!run adaptive-step-low-storage cookbook_adaptive_low_storage
program cookbook_adaptive_low_storage
!< Cookbook, an adaptive step: embedded pairs in low-storage forms plus their error accumulator, the SSP pair ssp-43 in
!< the two-register form and Kennedy, Carpenter & Lewis's pairs in their 2R+ and 3R+ forms; a rejected step puts q^n
!< back with reject_step.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells of u' = t u^2, u(0) = 0.25, ..., 1
real(R_P),    parameter :: TOL=1.e-6_R_P                     ! the tolerance on the largest scaled error
integer(I4P)            :: s

if (any(KCL2R_SCHEMES /= [character(SCHEME_NAME_LEN) :: SCHEME_KCL_32_2R, SCHEME_KCL_43_2R, SCHEME_KCL_54_2R]) .or. &
    any(KCL3R_SCHEMES /= [character(SCHEME_NAME_LEN) :: SCHEME_KCL_43_3R, SCHEME_KCL_54_3R]) .or. &
    any(KETCHESON3S_PAIRS /= [character(SCHEME_NAME_LEN) :: SCHEME_KETCHESON_43_3S, SCHEME_RDPK_32_3S, &
                              SCHEME_RDPK_43_3S, SCHEME_RDPK_54_3S])) &
   error stop 'adaptive low storage: the KCL lists differ'
print '(A)', 'pair        form            registers (Butcher)  accepted  rejected  largest error at t = 1'
call run(SCHEME_SSP_43, FORM_SHU_OSHER_2R)
do s=1, size(KCL2R_SCHEMES)
   call run(trim(KCL2R_SCHEMES(s)), FORM_KCL_2R)
enddo
do s=1, size(KCL3R_SCHEMES)
   call run(trim(KCL3R_SCHEMES(s)), FORM_KCL_3R)
enddo
do s=1, size(KETCHESON3S_PAIRS)                              ! the 3S* pairs: every stage on u, S3 = u^n kept
   call run(trim(KETCHESON3S_PAIRS(s)), FORM_KETCHESON_3S)
enddo

contains
   subroutine run(scheme, form)
   !< u' = t u^2 to t = 1 with the scheme in its low-storage form, the PI controller on its estimate.
   character(*), intent(in) :: scheme, form
   type(stepper)           :: st
   type(box)               :: bx
   type(butcher_tableau)   :: bt
   type(step_controller)   :: ctl
   real(R_P), allocatable, target :: u(:)
   real(R_P), pointer      :: r(:), us(:)
   real(R_P)               :: u0(M), t, dt, dt_try, emax, esum
   integer(I8P)            :: ncells
   integer(I4P)            :: k, j
   logical                 :: accept

   u0 = [(0.25_R_P * j, j=1, M)] ; u = u0
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(scheme, form, lb=[1_I4P], ub=[M], components=.false.)
   bt = butcher(scheme)
   call ctl%initialize(CONTROL_PI, bt%embedded_order)
   t = 0._R_P ; dt = 0.25_R_P                                  ! too large a first step: rejected
   !region loop
   do while (t < 1._R_P)
      dt_try = min(dt, 1._R_P - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then                     ! the two-register form: every stage on u itself;
            us => u                                           ! the KCL forms: stage 1 on u, then in a register
         else
            call st%stage_state_view(us)
         endif
         call st%rhs_register_view(r)
         r = (t + st%stage_time(k) * dt_try) * us**2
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
   print '(A12,A16,I4,I13,I10,I10,ES17.1)', scheme, form, registers_needed(scheme, form), &
         registers_needed(scheme, FORM_BUTCHER), ctl%accepted, ctl%rejected, maxval(abs(u - 1._R_P / (1._R_P / u0 - 0.5_R_P)))
   call st%destroy
   endsubroutine run
endprogram cookbook_adaptive_low_storage
