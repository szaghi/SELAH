!< SELAH, L0: the fixed-step explicit Runge–Kutta tableaux of issue #11 (generated: do not edit).
module selah_schemes_fixed
!< SELAH, L0: the fixed-step explicit Runge–Kutta tableaux of issue #11 (generated: do not edit).
!<
!< Written by `python3 -I notes/methods-check.py --module fixed > src/lib/selah_schemes_fixed.F90` from the published
!< coefficients in `notes/methods/<name>.json`, after it has checked each tableau against every order condition up to its
!< order in 100-digit arithmetic. Rationals whose numerator and denominator are exact in single precision are typed
!< p/q; every other coefficient as 40 significant digits, rounded once by the compiler. The scheme names, their
!< constants and RK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_fixed` for these names.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_fixed

contains
   pure function butcher_fixed(scheme) result(bt)
   !< Butcher tableau of one of these schemes (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau.

   select case(trim(adjustl(scheme)))
   case('runge-2')
      ! C. Runge (1895), Math. Ann. 46, 167-178
      bt = zero_tableau(2_I4P, 2_I4P)
      bt%a(2,1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P
      bt%c(2) = 1._R_P/2._R_P
   case('heun-2')
      ! K. Heun (1900), Z. Math. Phys. 45, 23-38
      bt = zero_tableau(2_I4P, 2_I4P)
      bt%a(2,1) = 1._R_P
      bt%b(1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%c(2) = 1._R_P
   case('kutta-3')
      ! W. Kutta (1901), Z. Math. Phys. 46, 435-453
      bt = zero_tableau(3_I4P, 3_I4P)
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(3,1) = -1._R_P
      bt%a(3,2) = 2._R_P
      bt%b(1) = 1._R_P/6._R_P
      bt%b(2) = 2._R_P/3._R_P
      bt%b(3) = 1._R_P/6._R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%c(3) = 1._R_P
   case('ralston-4')
      ! A. Ralston (1962), Runge-Kutta methods with minimum error bounds, Math. Comp. 16, 431-437; Sec. 5, eqs. (5.1),
      ! (5.7), (5.11)-(5.12)
      bt = zero_tableau(4_I4P, 4_I4P)
      bt%a(2,1) = 2._R_P/5._R_P
      bt%a(3,1) = 0.2969776092477536000706054677229125627043_R_P
      bt%a(3,2) = 0.1587596449710358318526744693899731431506_R_P
      bt%a(4,1) = 0.2181003882259204675961605401197504034789_R_P
      bt%a(4,2) = -3.05096514869293080535358267827408597694_R_P
      bt%a(4,3) = 3.832864760467010337757422138154335573462_R_P
      bt%b(1) = 0.1747602822626903712548676424114517823679_R_P
      bt%b(2) = -0.5514806628787329405457611464815246174087_R_P
      bt%b(3) = 1.205535599396523535027777200614179379283_R_P
      bt%b(4) = 0.171184781219519034263116303455893455758_R_P
      bt%c(2) = 2._R_P/5._R_P
      bt%c(3) = 0.4557372542187894319232799371128857058549_R_P
      bt%c(4) = 1._R_P
   case('shanks-4')
      ! E. B. Shanks (1966), Solutions of differential equations by evaluations of functions, Math. Comp. 20, 21-38;
      ! Sec. 9, Formula (4-4), eq. (14), p. 33
      bt = zero_tableau(4_I4P, 4_I4P)
      bt%a(2,1) = 1._R_P/100._R_P
      bt%a(3,1) = -4278._R_P/245._R_P
      bt%a(3,2) = 885._R_P/49._R_P
      bt%a(4,1) = 8894._R_P/149._R_P
      bt%a(4,2) = -532125._R_P/8791._R_P
      bt%a(4,3) = 16170._R_P/8791._R_P
      bt%b(1) = -23._R_P/9._R_P
      bt%b(2) = 50000._R_P/17523._R_P
      bt%b(3) = 1225._R_P/2124._R_P
      bt%b(4) = 149._R_P/1188._R_P
      bt%c(2) = 1._R_P/100._R_P
      bt%c(3) = 3._R_P/5._R_P
      bt%c(4) = 1._R_P
   case('butcher-6')
      ! J. C. Butcher (1964), J. Austral. Math. Soc. 4, 179-194; p. 192, the array for lambda = 4, mu = 1/3
      bt = zero_tableau(7_I4P, 6_I4P)
      bt%a(2,1) = 1._R_P/3._R_P
      bt%a(3,2) = 2._R_P/3._R_P
      bt%a(4,1) = 1._R_P/12._R_P
      bt%a(4,2) = 1._R_P/3._R_P
      bt%a(4,3) = -1._R_P/12._R_P
      bt%a(5,1) = -1._R_P/16._R_P
      bt%a(5,2) = 9._R_P/8._R_P
      bt%a(5,3) = -3._R_P/16._R_P
      bt%a(5,4) = -3._R_P/8._R_P
      bt%a(6,2) = 9._R_P/8._R_P
      bt%a(6,3) = -3._R_P/8._R_P
      bt%a(6,4) = -3._R_P/4._R_P
      bt%a(6,5) = 1._R_P/2._R_P
      bt%a(7,1) = 9._R_P/44._R_P
      bt%a(7,2) = -9._R_P/11._R_P
      bt%a(7,3) = 63._R_P/44._R_P
      bt%a(7,4) = 18._R_P/11._R_P
      bt%a(7,6) = -16._R_P/11._R_P
      bt%b(1) = 11._R_P/120._R_P
      bt%b(3) = 27._R_P/40._R_P
      bt%b(4) = 27._R_P/40._R_P
      bt%b(5) = -4._R_P/15._R_P
      bt%b(6) = -4._R_P/15._R_P
      bt%b(7) = 11._R_P/120._R_P
      bt%c(2) = 1._R_P/3._R_P
      bt%c(3) = 2._R_P/3._R_P
      bt%c(4) = 1._R_P/3._R_P
      bt%c(5) = 1._R_P/2._R_P
      bt%c(6) = 1._R_P/2._R_P
      bt%c(7) = 1._R_P
   endselect
   endfunction butcher_fixed

   pure function zero_tableau(s, p) result(bt)
   !< A zero Butcher tableau of s stages and declared order p (as selah_schemes's).
   integer(I4P), intent(in) :: s  !< Stages.
   integer(I4P), intent(in) :: p  !< Order.
   type(butcher_tableau)    :: bt !< Tableau.

   bt%stages = s
   bt%order = p
   allocate(bt%a(s,s), bt%b(s), bt%c(s))
   bt%a = 0._R_P
   bt%b = 0._R_P
   bt%c = 0._R_P
   endfunction zero_tableau
endmodule selah_schemes_fixed
