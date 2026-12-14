!run extrapolation extrapolation
program extrapolation
!< Schemes reference, extrapolation and deferred correction (#18): the nine tableaux, then each extrapolation pair
!< under the PI controller and each IDC scheme at two fixed steps, on u' = t u^2, u(0) = 0.25 ... 1, to t = 1.
use selah
implicit none
integer(I4P), parameter :: M=4
real(R_P),    parameter :: TOL=1.e-8_R_P
character(SCHEME_NAME_LEN), parameter :: PAIRS(7) = [character(SCHEME_NAME_LEN) :: SCHEME_EULER_EX_3, &
                                                     SCHEME_EULER_EX_4, SCHEME_EULER_EX_5, SCHEME_EULER_EX_6, &
                                                     SCHEME_MIDPOINT_EX_4, SCHEME_MIDPOINT_EX_6, SCHEME_MIDPOINT_EX_8]
character(SCHEME_NAME_LEN), parameter :: IDC(2) = [character(SCHEME_NAME_LEN) :: SCHEME_IDC_3, SCHEME_IDC_4]
type(butcher_tableau)   :: bt
real(R_P)               :: u0(M), e1, e2
integer(I4P)            :: s, j, nacc, nrej, nres

u0 = [(0.25_R_P * j, j=1, M)]
!region query
print '(A)', 'scheme           stages  order  embedded  registers'
do s=1, size(PAIRS)
   bt = butcher(trim(PAIRS(s)))
   print '(A16,I7,I7,I10,I11)', PAIRS(s), bt%stages, bt%order, bt%embedded_order, &
         registers_needed(trim(PAIRS(s)), FORM_BUTCHER)
enddo
do s=1, size(IDC)
   bt = butcher(trim(IDC(s)))
   print '(A16,I7,I7,I10,I11)', IDC(s), bt%stages, bt%order, bt%embedded_order, &
         registers_needed(trim(IDC(s)), FORM_BUTCHER)
enddo
!endregion query
!region pairs
print '(A,ES8.1,A)', 'the pairs under CONTROL_PI, tol =', TOL, ':'
do s=1, size(PAIRS)
   e1 = adaptive(trim(PAIRS(s)), nacc, nrej, nres)
   print '(2X,A16,A,I4,A,I3,A,I5,A,ES9.2)', PAIRS(s), ' accepted', nacc, ', rejected', nrej, &
         ', residuals', nres, ', error', e1
   if (e1 > 100._R_P * TOL) error stop 'extrapolation: the controlled error is far above the tolerance'
enddo
!endregion pairs
!region idc
print '(A)', 'the IDC schemes at dt = 1/8 and 1/16 (no estimate):'
do s=1, size(IDC)
   bt = butcher(trim(IDC(s)))
   e1 = fixed(trim(IDC(s)), 8_I4P) ; e2 = fixed(trim(IDC(s)), 16_I4P)
   print '(2X,A16,A,2ES10.2,A,F6.2)', IDC(s), ' errors', e1, e2, ', observed order', log(e1 / e2) / log(2._R_P)
   if (abs(log(e1 / e2) / log(2._R_P) - bt%order) > 0.3_R_P) error stop 'extrapolation: IDC order off'
enddo
!endregion idc

contains
   function adaptive(name, nacc, nrej, nres) result(err)
   !< The caller's loop to t = 1 under the PI controller of the pair's estimate; the largest error at t = 1.
   character(*), intent(in)  :: name
   integer(I4P), intent(out) :: nacc, nrej, nres
   real(R_P)                 :: err
   type(stepper)             :: st
   type(box)                 :: bx
   type(step_controller)     :: ctl
   real(R_P), allocatable, target :: u(:)
   real(R_P), pointer        :: us(:), r(:)
   real(R_P)                 :: t, dt, dt_try, emax, esum
   integer(I8P)              :: ncells
   integer(I4P)              :: k
   logical                   :: accept

   u = u0
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   bt = butcher(name)
   call ctl%initialize(CONTROL_PI, bt%embedded_order)
   t = 0._R_P ; dt = 1.e-2_R_P ; nres = 0
   do while (t < 1._R_P)
      dt_try = min(dt, 1._R_P - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
         call st%rhs_register_view(r)
         r = (t + st%stage_time(k) * dt_try) * us**2
         nres = nres + 1
         call st%end_stage(k, bx, dt_try, u)
      enddo
      call st%step_error(bx, dt_try, u, TOL, 0._R_P, emax, esum, ncells)
      call ctl%propose(dt_try, emax, dt, accept)
      if (accept) then
         call st%finish_step(bx, dt_try, u)
         t = t + dt_try
      endif
   enddo
   nacc = ctl%accepted ; nrej = ctl%rejected
   err = maxval(abs(u - 1._R_P / (1._R_P / u0 - 0.5_R_P)))
   call st%destroy
   endfunction adaptive

   function fixed(name, n) result(err)
   !< n steps of 1/n to t = 1; the largest error at t = 1.
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: n
   real(R_P)                :: err
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), allocatable, target :: u(:)
   real(R_P), pointer       :: us(:), r(:)
   real(R_P)                :: t, dt
   integer(I4P)             :: step, k

   u = u0 ; dt = 1._R_P / n ; t = 0._R_P
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(name, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   do step=1, n
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, u)
         if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
         call st%rhs_register_view(r)
         r = (t + st%stage_time(k) * dt) * us**2
         call st%end_stage(k, bx, dt, u)
      enddo
      call st%finish_step(bx, dt, u)
      t = t + dt
   enddo
   err = maxval(abs(u - 1._R_P / (1._R_P / u0 - 0.5_R_P)))
   call st%destroy
   endfunction fixed
endprogram extrapolation
