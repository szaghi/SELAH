!run events cookbook_events
program cookbook_events
!< Cookbook, events: a bouncing ball's impacts (terminal) and its crossings of half its height (not), located on the
!< step's dense output.
use selah
implicit none
real(R_P), parameter    :: G=9.81_R_P, E=0.8_R_P, DT=0.05_R_P ! gravity, restitution, the step
type(stepper)           :: st
type(event_locator)     :: ev
type(box)               :: bx
real(R_P), allocatable, target :: u(:)
real(R_P), pointer      :: us(:), r(:)
real(R_P)               :: out(2), t
integer(I4P)            :: k, impacts

u = [1._R_P, 0._R_P]                                         ! height, velocity
out = 0._R_P
bx = box_interior(lb=[1_I4P], ub=[2_I4P], ngc=0_I4P, components=.false.)
call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[2_I4P], components=.false.)
! event 1: the impact, falling only, terminal; event 2: half the drop height, both ways, not terminal
call ev%initialize(2_I4P, direction=[-1_I4P, 0_I4P], terminal=[.true., .false.], tol=1.e-10_R_P)
call ev%start(g_of(u))
print '(A)', 'event   t           height     velocity'
t = 0._R_P ; impacts = 0
!region loop
do while (impacts < 3)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, u)
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = [us(2), -G]                                        ! the caller's residual
      call st%end_stage(k, bx, DT, u)
   enddo
   call st%finish_step(bx, DT, u)
   call ev%step(t, DT, g_of(u))                              ! the events' values at the step's end
   do while (ev%locating())                                  ! a zero in this step: the locator asks for trial points
      call st%dense_output(ev%next_theta(), bx, DT, u, out)
      call ev%update(g_of(out))
      if (ev%event() == 0) cycle
      call st%dense_output(ev%event_theta(), bx, DT, u, out)
      print '(I3,F12.6,2F11.5)', ev%event(), ev%event_time(), out
      if (ev%is_terminal()) exit
      call ev%resume                                         ! not terminal: the rest of the step
   enddo
   if (ev%event() > 0 .and. ev%is_terminal()) then           ! the impact: restart from it, bounced
      impacts = impacts + 1
      u = [0._R_P, -E * out(2)] ; t = ev%event_time()
      call ev%start(g_of(u))
   else
      t = t + DT
   endif
enddo
!endregion loop
call st%destroy

contains
   pure function g_of(q) result(g)
   !< The event functions: the height, and the height minus 1/2.
   real(R_P), intent(in) :: q(2)
   real(R_P)             :: g(2)
   g = [q(1), q(1) - 0.5_R_P]
   endfunction g_of
endprogram cookbook_events
