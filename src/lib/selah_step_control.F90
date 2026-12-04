!< SELAH, L0: step-size control for an embedded pair, a scalar object on the host.
module selah_step_control
!< SELAH, L0: step-size control for an embedded pair, a scalar object on the host.
!<
!< The caller's loop owns the step: after `step_error` it reduces the scaled error to one norm `err` (the step is
!< accepted when err <= 1, see stepper%step_error) and asks a `step_controller` for the next step. The controller
!< keeps the earlier errors and step ratios the filters need; it touches no field and calls nothing back.
!<
!< With k = p_hat + 1 (the power of dt in the estimate of a pair whose embedded order is p_hat), the proposed step
!< after an accepted one is the digital filter of Söderlind (2003):
!<
!< \( \Delta t_{n+1} = \Delta t_n \, s\,
!<    e_n^{-\beta_1/k} e_{n-1}^{-\beta_2/k} e_{n-2}^{-\beta_3/k} \rho_{n-1}^{-\alpha_2} \rho_{n-2}^{-\alpha_3} \),
!< \( \rho_{n-1} = \Delta t_n / \Delta t_{n-1} \), the ratios of the accepted steps (those the caller took, which may
!< differ from the proposals: the last step of a run, a step of an output time),
!<
!< s the safety factor, the ratio Delta t_{n+1}/Delta t_n then limited to [fac_min, fac_max] (to [fac_min, 1] for the
!< step after a rejection) and the step to [dt_min, dt_max]. A rejected step is redone with the elementary rule
!< s e_n^{-1/k}, limited to [fac_min, 1), and leaves the filter's history as it was. The controllers:
!<
!<+ **elementary** (`CONTROL_ELEMENTARY`): beta = (1, 0, 0), alpha = 0, the classical rule;
!<+ **PI** (`CONTROL_PI`): beta = (0.7, -0.4, 0), the PI controller of Gustafsson, Lundh & Söderlind (1988)
!<  (Hairer & Wanner, Solving ODEs II, IV.2), which damps the oscillation of the step at the stability boundary;
!<+ **H211b** (`CONTROL_H211B`): beta = (1/4, 1/4, 0), alpha2 = 1/4, Söderlind (2003), b = 4;
!<+ **PI.4.2** (`CONTROL_PI42`): beta = (3/5, -1/5, 0), Söderlind (2003);
!<+ **custom** (`CONTROL_CUSTOM`): the caller's beta and alpha.
!<
!< Before a filter has its earlier errors and ratios, the missing ones count as 1 (an error at the tolerance, an
!< unchanged step). An error of 0 is replaced by tiny(1._R_P)**(1/2): the ratio is then fac_max.
!<
!< **The starting step** (Hairer, Nørsett & Wanner, Solving ODEs I, II.4, after Gladwell, Shampine & Brankin 1987),
!< from three norms the caller reduces (stepper%initial_step_norms and initial_step_difference give their parts), all
!< scaled by atol + rtol |q^0|: d0 = ||q^0||, d1 = ||F(t^0, q^0)||, d2 = ||F(t^0 + h0, q^0 + h0 F^0) - F^0|| / h0.
!< `initial_probe(d0, d1)` gives the probe's step h0 = 0.01 d0/d1 (1e-6 when d0 or d1 is below 1e-5);
!< `initial_step(h0, d1, d2)` the first step min(100 h0, (0.01/max(d1, d2))^(1/k)) (max(1e-6, 1e-3 h0) when both are
!< below 1e-15), within [dt_min, dt_max]. The history keeps
!< an error below 1e-4 as 1e-4 (Hairer's DOPRI5 does the same): a step whose error vanished must not make a PI or
!< PI.4.2 controller, whose e_{n-1} has a positive exponent, shrink the next.
use penf, only : I4P, I8P
use selah_kind_parameters, only : R_P
implicit none
private
public :: step_controller
public :: CONTROL_NAME_LEN
public :: CONTROL_ELEMENTARY
public :: CONTROL_PI
public :: CONTROL_H211B
public :: CONTROL_PI42
public :: CONTROL_CUSTOM
public :: CONTROLLERS
public :: dop853_error

integer(I4P), parameter :: CONTROL_NAME_LEN = 16                 !< Length of a controller's name.
character(*), parameter :: CONTROL_ELEMENTARY = 'elementary'     !< The elementary (I) controller.
character(*), parameter :: CONTROL_PI         = 'pi'             !< Gustafsson, Lundh & Söderlind's PI controller.
character(*), parameter :: CONTROL_H211B      = 'h211b'          !< Söderlind's H211b filter (b = 4).
character(*), parameter :: CONTROL_PI42       = 'pi42'           !< Söderlind's PI.4.2 filter.
character(*), parameter :: CONTROL_CUSTOM     = 'custom'         !< The caller's beta and alpha.
real(R_P),    parameter :: ERR_FLOOR = 1.e-4_R_P                 !< Smallest error the history keeps.
character(CONTROL_NAME_LEN), parameter :: CONTROLLERS(5) = [character(CONTROL_NAME_LEN) :: CONTROL_ELEMENTARY, &
                                                            CONTROL_PI, CONTROL_H211B, CONTROL_PI42, CONTROL_CUSTOM]
                                                                 !< Every controller.

type :: step_controller
   !< Step-size controller of an embedded pair: the filter, its limits and its history.
   character(CONTROL_NAME_LEN) :: name = ''                      !< The controller (CONTROL_*).
   real(R_P)    :: k = 0._R_P                                    !< Power of dt in the error estimate, p_hat + 1.
   real(R_P)    :: beta(3) = 0._R_P                              !< Exponents of e_n, e_{n-1}, e_{n-2} (times 1/k).
   real(R_P)    :: alpha(2:3) = 0._R_P                           !< Exponents of rho_{n-1}, rho_{n-2}.
   real(R_P)    :: safety = 0.9_R_P                              !< Safety factor.
   real(R_P)    :: fac_min = 0.2_R_P                             !< Smallest ratio of two steps.
   real(R_P)    :: fac_max = 5._R_P                              !< Largest ratio of two steps.
   real(R_P)    :: dt_min = 0._R_P                               !< Smallest step.
   real(R_P)    :: dt_max = huge(1._R_P)                         !< Largest step.
   real(R_P)    :: e(2) = 1._R_P                                 !< e_{n-1}, e_{n-2}: earlier accepted errors.
   real(R_P)    :: dt_old(2) = 0._R_P                            !< Delta t_{n-1}, Delta t_{n-2}: earlier accepted steps.
   logical      :: after_reject = .false.                        !< The last step was rejected.
   logical      :: stalled = .false.                             !< A rejection asked for a step below dt_min.
   integer(I4P) :: accepted = 0_I4P                              !< Accepted steps.
   integer(I4P) :: rejected = 0_I4P                              !< Rejected steps.
   contains
      procedure, pass(self) :: initialize !< Choose the controller, the order and the limits.
      procedure, pass(self) :: propose    !< Accept or reject a step, and propose the next one.
      procedure, pass(self) :: reset      !< Forget the history (a restart, a discontinuity).
      procedure, pass(self) :: initial_probe !< The probe's step of the starting-step rule.
      procedure, pass(self) :: initial_step  !< The first step of the starting-step rule.
endtype step_controller

contains
   subroutine initialize(self, name, embedded_order, safety, fac_min, fac_max, dt_min, dt_max, beta, alpha)
   !< Choose the controller, the order and the limits; the history is reset. Unknown names stop with an error.
   class(step_controller), intent(inout)        :: self           !< The controller.
   character(*),           intent(in)           :: name           !< CONTROL_*.
   integer(I4P),           intent(in)           :: embedded_order !< p_hat: min(bt%order, bt%embedded_order).
   real(R_P),              intent(in), optional :: safety         !< Safety factor (default 0.9).
   real(R_P),              intent(in), optional :: fac_min        !< Smallest ratio of two steps (default 0.2).
   real(R_P),              intent(in), optional :: fac_max        !< Largest ratio of two steps (default 5).
   real(R_P),              intent(in), optional :: dt_min         !< Smallest step (default 0).
   real(R_P),              intent(in), optional :: dt_max         !< Largest step (default huge).
   real(R_P),              intent(in), optional :: beta(3)        !< CONTROL_CUSTOM: beta_1, beta_2, beta_3.
   real(R_P),              intent(in), optional :: alpha(2)       !< CONTROL_CUSTOM: alpha_2, alpha_3.

   if (embedded_order < 1_I4P) error stop 'selah_step_control: the embedded order must be at least 1'
   self%name = name
   self%k = real(embedded_order + 1_I4P, R_P)
   self%alpha = 0._R_P
   select case (name)
   case (CONTROL_ELEMENTARY)
      self%beta = [1._R_P, 0._R_P, 0._R_P]
   case (CONTROL_PI)
      self%beta = [0.7_R_P, -0.4_R_P, 0._R_P]
   case (CONTROL_H211B)
      self%beta = [0.25_R_P, 0.25_R_P, 0._R_P]
      self%alpha = [0.25_R_P, 0._R_P]
   case (CONTROL_PI42)
      self%beta = [0.6_R_P, -0.2_R_P, 0._R_P]
   case (CONTROL_CUSTOM)
      if (.not.present(beta)) error stop 'selah_step_control: the custom controller needs beta'
      self%beta = beta
      if (present(alpha)) self%alpha = alpha
   case default
      error stop 'selah_step_control: unknown controller'
   endselect
   self%safety = 0.9_R_P ; if (present(safety)) self%safety = safety
   self%fac_min = 0.2_R_P ; if (present(fac_min)) self%fac_min = fac_min
   self%fac_max = 5._R_P ; if (present(fac_max)) self%fac_max = fac_max
   self%dt_min = 0._R_P ; if (present(dt_min)) self%dt_min = dt_min
   self%dt_max = huge(1._R_P) ; if (present(dt_max)) self%dt_max = dt_max
   if (self%fac_min <= 0._R_P .or. self%fac_min >= 1._R_P .or. self%fac_max <= 1._R_P) &
      error stop 'selah_step_control: need 0 < fac_min < 1 < fac_max'
   if (self%dt_min < 0._R_P .or. self%dt_max <= self%dt_min) error stop 'selah_step_control: need 0 <= dt_min < dt_max'
   call self%reset
   self%accepted = 0_I4P
   self%rejected = 0_I4P
   endsubroutine initialize

   subroutine propose(self, dt, err, dt_next, accept)
   !< The step dt just tried had the scaled error err (accepted when err <= 1): say whether it is accepted, and give
   !< the step to try next (the step to redo it with, after a rejection). An accepted step updates the history.
   class(step_controller), intent(inout) :: self    !< The controller.
   real(R_P),              intent(in)    :: dt      !< The step just tried.
   real(R_P),              intent(in)    :: err     !< Its scaled error norm.
   real(R_P),              intent(out)   :: dt_next !< The step to try next.
   logical,                intent(out)   :: accept  !< The step is accepted.
   real(R_P)                             :: en      !< err, kept away from 0.
   real(R_P)                             :: fac     !< Ratio dt_next / dt.

   if (self%k <= 0._R_P) error stop 'selah_step_control: propose before initialize'
   en = max(err, sqrt(tiny(1._R_P)))
   accept = err <= 1._R_P
   if (accept) then
      fac = self%safety * en**(-self%beta(1) / self%k)
      if (self%beta(2) /= 0._R_P) fac = fac * self%e(1)**(-self%beta(2) / self%k)
      if (self%beta(3) /= 0._R_P) fac = fac * self%e(2)**(-self%beta(3) / self%k)
      if (self%alpha(2) /= 0._R_P .and. self%dt_old(1) > 0._R_P) fac = fac * (dt / self%dt_old(1))**(-self%alpha(2))
      if (self%alpha(3) /= 0._R_P .and. self%dt_old(2) > 0._R_P) &
         fac = fac * (self%dt_old(1) / self%dt_old(2))**(-self%alpha(3))
      if (self%after_reject) then
         fac = min(max(fac, self%fac_min), 1._R_P)
      else
         fac = min(max(fac, self%fac_min), self%fac_max)
      endif
      dt_next = min(max(dt * fac, self%dt_min), self%dt_max)
      self%e(2) = self%e(1)
      self%e(1) = max(err, ERR_FLOOR)
      self%dt_old(2) = self%dt_old(1)
      self%dt_old(1) = dt
      self%after_reject = .false.
      self%stalled = .false.
      self%accepted = self%accepted + 1_I4P
   else
      fac = min(max(self%safety * en**(-1._R_P / self%k), self%fac_min), 1._R_P)
      dt_next = min(dt * fac, self%dt_max)
      self%stalled = dt_next < self%dt_min
      dt_next = max(dt_next, self%dt_min)
      self%after_reject = .true.
      self%rejected = self%rejected + 1_I4P
   endif
   endsubroutine propose

   pure function initial_probe(self, d0, d1) result(h0)
   !< The probe's step of the starting-step rule: 0.01 d0/d1, or 1e-6 when d0 or d1 is below 1e-5 (d0 = ||q^0||,
   !< d1 = ||F^0||, scaled by atol + rtol |q^0|).
   class(step_controller), intent(in) :: self !< The controller.
   real(R_P),              intent(in) :: d0   !< ||q^0||.
   real(R_P),              intent(in) :: d1   !< ||F(t^0, q^0)||.
   real(R_P)                          :: h0   !< The probe's step.

   if (self%k <= 0._R_P) error stop 'selah_step_control: initial_probe before initialize'
   if (d0 < 1.e-5_R_P .or. d1 < 1.e-5_R_P) then
      h0 = 1.e-6_R_P
   else
      h0 = 0.01_R_P * d0 / d1
   endif
   h0 = min(h0, self%dt_max)
   endfunction initial_probe

   pure function initial_step(self, h0, d1, d2) result(dt)
   !< The first step of the starting-step rule: min(100 h0, (0.01/max(d1, d2))^(1/k)), or max(1e-6, 1e-3 h0) when d1
   !< and d2 are below 1e-15 (d2 = ||F(t^0 + h0, q^0 + h0 F^0) - F^0|| / h0), within [dt_min, dt_max].
   class(step_controller), intent(in) :: self !< The controller.
   real(R_P),              intent(in) :: h0   !< The probe's step.
   real(R_P),              intent(in) :: d1   !< ||F(t^0, q^0)||.
   real(R_P),              intent(in) :: d2   !< ||F(t^0 + h0, q^0 + h0 F^0) - F^0|| / h0.
   real(R_P)                          :: dt   !< The first step.
   real(R_P)                          :: h1   !< The step the estimate of the second derivative allows.

   if (self%k <= 0._R_P) error stop 'selah_step_control: initial_step before initialize'
   if (max(d1, d2) <= 1.e-15_R_P) then
      h1 = max(1.e-6_R_P, 1.e-3_R_P * h0)
   else
      h1 = (0.01_R_P / max(d1, d2))**(1._R_P / self%k)
   endif
   dt = min(max(min(100._R_P * h0, h1), self%dt_min), self%dt_max)
   endfunction initial_step

   elemental subroutine reset(self)
   !< Forget the history: the next accepted step uses the controller as at the start (a restart, a discontinuity,
   !< a change of dt the controller did not propose). The counters are kept.
   class(step_controller), intent(inout) :: self !< The controller.

   self%e = 1._R_P
   self%dt_old = 0._R_P
   self%after_reject = .false.
   self%stalled = .false.
   endsubroutine reset

   elemental function dop853_error(esum, esum2, ncells) result(err)
   !< The error norm of the Dormand–Prince 8(5,3) pair (dopri-853) from the sums of squares of its two estimates, the
   !< fifth-order one (esum, step_error) and the third-order one (esum2, step_error(second=.true.)), each already
   !< reduced over the boxes and ranks: err = esum / sqrt(ncells (esum + 0.01 esum2)), the combination of Hairer's DOP853
   !< code (Hairer, Nørsett & Wanner, Solving ODEs I), 1 at the tolerance. The 1e-2 weight lets the third-order estimate guard the
   !< fifth-order one where that is accidentally small; when both sums are 0 the error is 0.
   real(R_P),    intent(in) :: esum   !< Sum of the squared scaled errors of the fifth-order estimate.
   real(R_P),    intent(in) :: esum2  !< The same of the third-order estimate.
   integer(I8P), intent(in) :: ncells !< Cells the sums run over.
   real(R_P)                :: err    !< The error norm.
   real(R_P)                :: deno   !< The combined sum.

   deno = esum + 0.01_R_P * esum2
   if (deno <= 0._R_P) deno = 1._R_P
   err = esum / sqrt(real(ncells, R_P) * deno)
   endfunction dop853_error
endmodule selah_step_control
