!run step-control cookbook_step_control
program cookbook_step_control
!< Step control: each controller, and FOODIE's rule, on a step limited by stability, through the stepper.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells of y' = -500 (y - cos t) - sin t, y(0) = 1
real(R_P),    parameter :: TOL=1.e-4_R_P
type(butcher_tableau)   :: bt
character(CONTROL_NAME_LEN) :: name
integer(I4P)            :: c, accepted, rejected

bt = butcher(SCHEME_DOPRI_54)
print '(A12,2A10)', 'controller', 'accepted', 'rejected'
!region controllers
do c=1, size(CONTROLLERS)
   name = CONTROLLERS(c)
   call run(name, accepted, rejected)
   print '(A12,2I10)', trim(name), accepted, rejected
enddo
call run('foodie', accepted, rejected)                       ! embedded_step_size: it only shrinks the step
print '(A12,2I10)', 'foodie', accepted, rejected
!endregion controllers

contains
   subroutine run(name, accepted, rejected)
   !< dopri-54 to t = 2 with the controller `name` ('foodie': embedded_step_size).
   character(*), intent(in)  :: name
   integer(I4P), intent(out) :: accepted, rejected
   type(stepper)             :: st
   type(box)                 :: bx
   type(step_controller)     :: ctl
   real(R_P), allocatable, target :: u(:)
   real(R_P), pointer        :: us(:), r(:)
   real(R_P)                 :: t, dt, dt_try, ts, emax, esum
   integer(I8P)              :: ncells
   integer(I4P)              :: k
   logical                   :: accept

   allocate(u(M)) ; u = 1._R_P
   bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
   call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   select case (name)
   case (CONTROL_CUSTOM)
      call ctl%initialize(name, bt%embedded_order, beta=[0.6_R_P, -0.2_R_P, 0._R_P]) ! PI.4.2 written out
   case (CONTROL_ELEMENTARY, CONTROL_PI, CONTROL_H211B, CONTROL_PI42)
      call ctl%initialize(name, bt%embedded_order)
   endselect                                                 ! 'foodie': no controller
   t = 0._R_P ; dt = 1.e-3_R_P ; accepted = 0 ; rejected = 0
   do while (t < 2._R_P)
      dt_try = min(dt, 2._R_P - t)
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt_try, u)
         if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
         call st%rhs_register_view(r)
         ts = t + st%stage_time(k) * dt_try
         r = -500._R_P * (us - cos(ts)) - sin(ts)
         call st%end_stage(k, bx, dt_try, u)
      enddo
      call st%step_error(bx, dt_try, u, TOL, TOL, emax, esum, ncells)
      if (name == 'foodie') then
         accept = emax <= 1._R_P
         dt = embedded_step_size(dt_try, emax, 1._R_P, bt%embedded_order)
      else
         call ctl%propose(dt_try, emax, dt, accept)
      endif
      if (accept) then
         call st%finish_step(bx, dt_try, u)
         t = t + dt_try ; accepted = accepted + 1
      else
         rejected = rejected + 1
      endif
   enddo
   call st%destroy
   endsubroutine run
endprogram cookbook_step_control
