!run particles-route cookbook_particles route
!run particles-pushers cookbook_particles pushers
program cookbook_particles
!< Cookbook, particles: which schemes carry PIC particles in the field's stage loop; the two-level pushers on one
!< gyration and on the E x B drift.
use selah
implicit none
integer(I4P), parameter :: PUSHERS(4)=[PUSHER_BORIS, PUSHER_BORIS_RELATIVISTIC, PUSHER_VAY, PUSHER_HIGUERA_CARY]
character(14), parameter :: NAMES(4)=[character(14) :: 'boris', 'boris-rel', 'vay', 'higuera-cary']
character(16)           :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('route')   ; call route
case('pushers') ; call choose_pusher
case default    ; error stop 'usage: cookbook_particles route|pushers'
endselect

contains
   subroutine route
   !< Per scheme: whether the stepper can give charge-conserving stage currents, and the largest omega dt it keeps
   !< stable for the gyration (and every oscillatory mode) of the coupled system.
   !region route
   type(stepper) :: st
   integer(I4P)  :: s

   print '(A)', 'scheme          stage currents   largest omega dt'
   do s=1, size(RK_SCHEMES)
      call st%initialize(trim(RK_SCHEMES(s)), FORM_BUTCHER, lb=[1, 1], ub=[8, 1], components=.true.)
      print '(A14,L12,F18.4)', RK_SCHEMES(s), st%stage_current_admissible(), st%imag_axis_bound()
      call st%destroy
   enddo
   !endregion route
   endsubroutine route

   subroutine choose_pusher
   !< One particle (q/m = 1) in B = z, c = 1. Gyration: |u| = 1 (gamma = sqrt(2) for the relativistic pushers), 32
   !< steps of one exact period; the angle of u and |u| after them. Drift: E = 0.5 y, u at the drift velocity
   !< v_E = E x B / B^2 = 0.5 x (an equilibrium: E + v x B = 0), q B dt / m = 1, 100 steps.
   !region pushers
   real(R_P), parameter :: PI=acos(-1._R_P), VE=0.5_R_P
   real(R_P)            :: p(8,1), e(3,1), b(3,1), dt, g, u0, ue
   integer(I4P)         :: k, n

   b(:,1) = [0._R_P, 0._R_P, 1._R_P]
   print '(A)', 'pusher         gyration: angle error   |u| error   drift: |u - u_E| / u_E   x / t - v_E'
   do k=1, size(PUSHERS)
      ! one gyration: u = (1, 0, 0) at t^{-1/2}, at the origin; the exact period is 2 pi gamma (2 pi for Boris's v)
      g = merge(1._R_P, sqrt(2._R_P), PUSHERS(k) == PUSHER_BORIS)
      dt = 2 * PI * g / 32
      p(:,1) = [0._R_P, 0._R_P, 0._R_P, 1._R_P, 0._R_P, 0._R_P, 1._R_P, 1._R_P] ! x 1:3, u 4:6, q 7, m 8
      e = 0._R_P
      do n=1, 32
         call selah_push(PUSHERS(k), LAYOUT_V_FIRST, 1_I4P, dt, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p, e, b, c=1._R_P)
      enddo
      u0 = norm2(p(4:6,1))
      write(*, '(A14,ES22.3,A12)', advance='no') NAMES(k), atan2(p(5,1), p(4,1)), small(u0 - 1._R_P)
      ! the drift: E + v x B = 0 at v = v_E
      ue = VE ; if (PUSHERS(k) /= PUSHER_BORIS) ue = VE / sqrt(1._R_P - VE**2)      ! u_E = gamma_E v_E
      p(:,1) = [0._R_P, 0._R_P, 0._R_P, ue, 0._R_P, 0._R_P, 1._R_P, 1._R_P]
      e(:,1) = [0._R_P, VE, 0._R_P]
      do n=1, 100
         call selah_push(PUSHERS(k), LAYOUT_V_FIRST, 1_I4P, 1._R_P, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p, e, b, c=1._R_P)
      enddo
      print '(A21,A16)', small(norm2(p(4:6,1) - [ue, 0._R_P, 0._R_P]) / ue), small(p(1,1) / 100 - VE)
   enddo
   !endregion pushers
   endsubroutine choose_pusher

   function small(x) result(s)
   !< x, or "round-off" when |x| < 1e-12 (its digits depend on the compiler and the machine).
   real(R_P), intent(in) :: x
   character(9)          :: s

   s = 'round-off'
   if (abs(x) >= 1.e-12_R_P) write(s, '(ES9.2)') x
   endfunction small
endprogram cookbook_particles
