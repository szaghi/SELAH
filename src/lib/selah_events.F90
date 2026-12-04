!< SELAH, L0: event location, a host object the caller drives between its steps.
module selah_events
!< SELAH, L0: event location, a host object the caller drives between its steps.
!<
!< An event is a zero of a scalar function g_i(t, q) of the caller's (a reduction over its boxes and ranks): an impact,
!< a threshold crossed, a time of output defined by the solution. The caller evaluates every g_i at the end of each
!< step and gives them to `step`; when one changes sign there (in the event's direction), the locator brackets the
!< earliest zero over all the events and hands the caller the next trial point, a fraction theta of the step, at which
!< the caller evaluates the g_i on the step's dense output (`stepper%dense_output` or `hermite_output`) and gives them
!< to `update`, until the bracket is shorter than the tolerance. Then `event()` names the event, `event_time()` its
!< time; a terminal event ends the step there (the caller restarts from it), a non-terminal one lets `step` look for
!< the next zero in the rest of the step.
!<
!< The trial points: the Illinois variant of the false position (Dowell & Jarratt 1971) on the event whose secant
!< crosses zero earliest, the endpoint kept twice in a row has its value halved, as Shampine, Gladwell & Brankin
!< (1991) locate events in RKSUITE's companion codes; when no event of the bracket changes sign at the trial, it is
!< the new left end, otherwise the new right end; a trial point within tol of an end is moved tol inside it, so the
!< zero ends bracketed within tol (a few trial points at 1e-10). The locator holds no field and does no reduction: the stepper's
!< reverse-communication contract (decision D1 of #11).
use penf, only : I4P
use selah_kind_parameters, only : R_P
implicit none
private
public :: event_locator

type :: event_locator
   !< Locates the zeros of the caller's event functions inside a step.
   integer(I4P)              :: n = 0_I4P            !< Events.
   integer(I4P), allocatable :: direction(:)         !< +1: rising only, -1: falling only, 0: both.
   logical,      allocatable :: terminal(:)          !< The event ends the step.
   real(R_P)                 :: tol = 1.e-10_R_P     !< The bracket's width at which a zero is located (in theta).
   real(R_P),    allocatable :: g_left(:), g_right(:) !< The events' values at the bracket's ends.
   real(R_P),    allocatable :: g_last(:)            !< The values at the end of the step (step's right end).
   real(R_P)                 :: theta_left = 0._R_P  !< Bracket, as fractions of the step.
   real(R_P)                 :: theta_right = 1._R_P !< Bracket's right end.
   real(R_P)                 :: theta_trial = 0._R_P !< The trial point handed out.
   real(R_P)                 :: t_start = 0._R_P     !< The step's start.
   real(R_P)                 :: dt = 0._R_P          !< The step.
   integer(I4P)              :: side = 0_I4P         !< The end kept by the last two updates (Illinois): -1, +1, 0.
   integer(I4P)              :: found = 0_I4P        !< The event located (0 while none).
   integer(I4P)              :: evaluations = 0_I4P  !< Trial points handed out for the current event.
   logical                   :: searching = .false.  !< A bracket is open.
   contains
      procedure, pass(self) :: initialize  !< Choose the events.
      procedure, pass(self) :: start       !< The events' values at the start of the run (or after a restart).
      procedure, pass(self) :: step        !< The values at the end of a step: look for a zero.
      procedure, pass(self) :: locating    !< A bracket is open: evaluate the events at next_theta.
      procedure, pass(self) :: next_theta  !< The trial point.
      procedure, pass(self) :: update      !< The events' values at the trial point.
      procedure, pass(self) :: event       !< The event located (0 if none).
      procedure, pass(self) :: event_theta !< Its fraction of the step.
      procedure, pass(self) :: event_time  !< Its time.
      procedure, pass(self) :: is_terminal !< It ends the step.
      procedure, pass(self) :: resume      !< After a non-terminal event: look for the next zero in the rest of the step.
endtype event_locator

contains
   subroutine initialize(self, n, direction, terminal, tol)
   !< n events, each of a direction (+1, -1, 0; default 0) and terminal or not (default not); tol the width, as a
   !< fraction of the step, at which a zero is located (default 1e-10).
   class(event_locator), intent(inout)        :: self         !< Locator.
   integer(I4P),         intent(in)           :: n            !< Events.
   integer(I4P),         intent(in), optional :: direction(:) !< Directions.
   logical,              intent(in), optional :: terminal(:)  !< Terminal events.
   real(R_P),            intent(in), optional :: tol          !< Tolerance (fraction of the step).

   if (n < 1_I4P) error stop 'selah_events: at least one event'
   if (allocated(self%direction)) deallocate(self%direction, self%terminal, self%g_left, self%g_right, self%g_last)
   self%n = n
   allocate(self%direction(n), self%terminal(n))
   self%direction = 0_I4P
   if (present(direction)) then
      if (size(direction) /= n) error stop 'selah_events: one direction per event'
      self%direction = direction
   endif
   self%terminal = .false.
   if (present(terminal)) then
      if (size(terminal) /= n) error stop 'selah_events: one terminal flag per event'
      self%terminal = terminal
   endif
   self%tol = 1.e-10_R_P
   if (present(tol)) self%tol = tol
   allocate(self%g_left(n), self%g_right(n), self%g_last(n))
   self%g_left = 0._R_P ; self%g_right = 0._R_P ; self%g_last = 0._R_P
   self%searching = .false. ; self%found = 0_I4P
   endsubroutine initialize

   subroutine start(self, g0)
   !< The events' values at the start of the run, or at a restart (after a terminal event).
   class(event_locator), intent(inout) :: self  !< Locator.
   real(R_P),            intent(in)    :: g0(:) !< Values.

   self%g_left = g0
   self%searching = .false. ; self%found = 0_I4P
   endsubroutine start

   subroutine step(self, t_start, dt, g_end)
   !< The values at the end of the step [t_start, t_start + dt]: a bracket opens when an event changes sign in its
   !< direction (then `locating()`); otherwise the end's values become the next step's start.
   class(event_locator), intent(inout) :: self     !< Locator.
   real(R_P),            intent(in)    :: t_start  !< The step's start.
   real(R_P),            intent(in)    :: dt       !< The step.
   real(R_P),            intent(in)    :: g_end(:) !< Values at its end.

   self%t_start = t_start ; self%dt = dt
   self%g_last = g_end
   self%g_right = g_end
   self%theta_left = 0._R_P ; self%theta_right = 1._R_P
   self%found = 0_I4P ; self%evaluations = 0_I4P ; self%side = 0_I4P
   self%searching = any(crossing(self, self%g_left, self%g_right))
   if (.not. self%searching) self%g_left = g_end
   endsubroutine step

   pure function crossing(self, gl, gr) result(yes)
   !< The events that change sign from gl to gr in their direction (a zero at the right end counts, at the left not).
   class(event_locator), intent(in) :: self       !< Locator.
   real(R_P),            intent(in) :: gl(:), gr(:) !< Values at the two ends.
   logical                          :: yes(self%n) !< Crossing.

   yes = (gl < 0._R_P .and. gr >= 0._R_P .and. self%direction >= 0_I4P) .or. &
         (gl > 0._R_P .and. gr <= 0._R_P .and. self%direction <= 0_I4P)
   endfunction crossing

   pure function locating(self) result(yes)
   !< A bracket is open: evaluate the events at next_theta() and call update.
   class(event_locator), intent(in) :: self !< Locator.
   logical                          :: yes  !< Open.

   yes = self%searching
   endfunction locating

   function next_theta(self) result(theta)
   !< The trial point: Illinois's false position on the event whose secant crosses zero earliest, kept strictly inside
   !< the bracket (a bisection when the secant falls outside its middle 98 %).
   class(event_locator), intent(inout) :: self  !< Locator.
   real(R_P)                           :: theta !< Fraction of the step.
   logical                             :: c(self%n) !< Events crossing in the bracket.
   real(R_P)                           :: th, w     !< A secant's zero, the bracket's width.
   integer(I4P)                        :: i         !< Counter.

   c = crossing(self, self%g_left, self%g_right)
   w = self%theta_right - self%theta_left
   theta = self%theta_right
   do i=1, self%n
      if (.not. c(i)) cycle
      th = self%theta_left + w * self%g_left(i) / (self%g_left(i) - self%g_right(i))
      theta = min(theta, th)
   enddo
   ! a secant point within tol of an end, or past it (the zero found at that end to rounding): tol inside it, so that
   ! the zero is bracketed by tol at the next update (a bisection from there would converge linearly)
   if (theta /= theta) theta = self%theta_left + 0.5_R_P * w ! 0/0: both ends at zero
   if (w <= 2._R_P * self%tol) then
      theta = self%theta_left + 0.5_R_P * w
   else
      theta = min(max(theta, self%theta_left + 0.5_R_P * self%tol), self%theta_right - 0.5_R_P * self%tol)
      if (theta - self%theta_left < self%tol) theta = self%theta_left + self%tol
      if (self%theta_right - theta < self%tol) theta = self%theta_right - self%tol
   endif
   self%theta_trial = theta
   self%evaluations = self%evaluations + 1_I4P
   endfunction next_theta

   subroutine update(self, g)
   !< The events' values at the trial point: the bracket shrinks to its side holding the earliest change of sign; when
   !< its width is below tol, the earliest event changing sign in it is located (at its right end).
   class(event_locator), intent(inout) :: self !< Locator.
   real(R_P),            intent(in)    :: g(:) !< Values at the trial point.
   logical                             :: c(self%n) !< Crossings in [left, trial].
   integer(I4P)                        :: i         !< Counter.

   c = crossing(self, self%g_left, g)
   if (any(c)) then ! the earliest zero is in [left, trial]
      self%theta_right = self%theta_trial ; self%g_right = g
      if (self%side == 1_I4P) self%g_left = 0.5_R_P * self%g_left ! Illinois: the left end kept twice
      self%side = 1_I4P
   else
      self%theta_left = self%theta_trial ; self%g_left = g
      if (self%side == -1_I4P) self%g_right = 0.5_R_P * self%g_right ! the right end kept twice
      self%side = -1_I4P
   endif
   if (self%theta_right - self%theta_left <= self%tol) then
      c = crossing(self, self%g_left, self%g_right)
      self%found = 0_I4P
      do i=1, self%n
         if (c(i)) then
            self%found = i ; exit
         endif
      enddo
      if (self%found == 0_I4P) self%found = maxloc(merge(1, 0, crossing(self, self%g_left, self%g_last)), dim=1)
      self%searching = .false.
   endif
   endsubroutine update

   pure function event(self) result(i)
   !< The event located, 0 if none.
   class(event_locator), intent(in) :: self !< Locator.
   integer(I4P)                     :: i    !< Event.

   i = self%found
   endfunction event

   pure function event_theta(self) result(theta)
   !< The located event's fraction of the step (the right end of the last bracket, at most tol past the zero).
   class(event_locator), intent(in) :: self  !< Locator.
   real(R_P)                        :: theta !< Fraction.

   theta = self%theta_right
   endfunction event_theta

   pure function event_time(self) result(t)
   !< The located event's time.
   class(event_locator), intent(in) :: self !< Locator.
   real(R_P)                        :: t    !< Time.

   t = self%t_start + self%theta_right * self%dt
   endfunction event_time

   pure function is_terminal(self) result(yes)
   !< The located event ends the step.
   class(event_locator), intent(in) :: self !< Locator.
   logical                          :: yes  !< Terminal.

   yes = .false.
   if (self%found > 0_I4P) yes = self%terminal(self%found)
   endfunction is_terminal

   subroutine resume(self)
   !< After a non-terminal event: the rest of the step, [event, end], is searched for the next zero (locating() tells).
   class(event_locator), intent(inout) :: self !< Locator.

   self%g_left = self%g_right
   self%theta_left = self%theta_right ; self%theta_right = 1._R_P
   self%g_right = self%g_last
   self%found = 0_I4P ; self%evaluations = 0_I4P ; self%side = 0_I4P
   self%searching = any(crossing(self, self%g_left, self%g_right))
   if (.not. self%searching) self%g_left = self%g_last
   endsubroutine resume
endmodule selah_events
