!< SELAH, L0: the fully implicit Runge–Kutta tableaux of issue #17 (generated: do not edit).
module selah_schemes_firk
!< SELAH, L0: the fully implicit Runge–Kutta tableaux of issue #17 (generated: do not edit).
!<
!< Written by `python3 -I notes/dirk-imex-check.py --module-firk > src/lib/selah_schemes_firk.F90` from the published
!< coefficients in `notes/methods/firk/<name>.json`, after it has checked each tableau against every order condition up
!< to its order in 100-digit arithmetic (and its stage order, stiff accuracy, stiff limits and algebraic stability
!< against what its source states). Rationals whose numerator and denominator are exact in single precision are typed
!< p/q; every other coefficient as 40 significant digits, rounded once by the compiler. A is full: every stage couples
!< every other. The scheme names and FIRK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_firk`.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_firk

contains
   pure function butcher_firk(scheme) result(bt)
   !< Butcher tableau of one of these schemes (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau.

   select case(trim(adjustl(scheme)))
   case('gauss-2')
      ! Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5
      bt = zero_tableau(2_I4P, 4_I4P)
      bt%a(1,1) = 1._R_P/4._R_P
      bt%a(1,2) = -0.0386751345948128822545743902509787278238_R_P
      bt%a(2,1) = 0.5386751345948128822545743902509787278238_R_P
      bt%a(2,2) = 1._R_P/4._R_P
      bt%b(1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%c(1) = 0.2113248654051871177454256097490212721762_R_P
      bt%c(2) = 0.7886751345948128822545743902509787278238_R_P
   case('gauss-3')
      ! Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5
      bt = zero_tableau(3_I4P, 6_I4P)
      bt%a(1,1) = 5._R_P/36._R_P
      bt%a(1,2) = -0.03597666752493890345639547109660441849997_R_P
      bt%a(1,3) = 0.009789444015308326049580042229475568527791_R_P
      bt%a(2,1) = 0.3002631949808645924380249472131555393403_R_P
      bt%a(2,2) = 2._R_P/9._R_P
      bt%a(2,3) = -0.02248541720308681466024716943537776156248_R_P
      bt%a(3,1) = 0.26798833376246945172819773554830220925_R_P
      bt%a(3,2) = 0.4804211119693833479008399155410488629444_R_P
      bt%a(3,3) = 5._R_P/36._R_P
      bt%b(1) = 5._R_P/18._R_P
      bt%b(2) = 4._R_P/9._R_P
      bt%b(3) = 5._R_P/18._R_P
      bt%c(1) = 0.1127016653792583114820734600217600389167_R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%c(3) = 0.8872983346207416885179265399782399610833_R_P
   case('lobatto-iiic-2')
      ! Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5
      bt = zero_tableau(2_I4P, 2_I4P)
      bt%a(1,1) = 1._R_P/2._R_P
      bt%a(1,2) = -1._R_P/2._R_P
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(2,2) = 1._R_P/2._R_P
      bt%b(1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%c(2) = 1._R_P
   case('lobatto-iiic-3')
      ! Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5
      bt = zero_tableau(3_I4P, 4_I4P)
      bt%a(1,1) = 1._R_P/6._R_P
      bt%a(1,2) = -1._R_P/3._R_P
      bt%a(1,3) = 1._R_P/6._R_P
      bt%a(2,1) = 1._R_P/6._R_P
      bt%a(2,2) = 5._R_P/12._R_P
      bt%a(2,3) = -1._R_P/12._R_P
      bt%a(3,1) = 1._R_P/6._R_P
      bt%a(3,2) = 2._R_P/3._R_P
      bt%a(3,3) = 1._R_P/6._R_P
      bt%b(1) = 1._R_P/6._R_P
      bt%b(2) = 2._R_P/3._R_P
      bt%b(3) = 1._R_P/6._R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%c(3) = 1._R_P
   case('radau-iia-2')
      ! Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5
      bt = zero_tableau(2_I4P, 3_I4P)
      bt%a(1,1) = 5._R_P/12._R_P
      bt%a(1,2) = -1._R_P/12._R_P
      bt%a(2,1) = 3._R_P/4._R_P
      bt%a(2,2) = 1._R_P/4._R_P
      bt%b(1) = 3._R_P/4._R_P
      bt%b(2) = 1._R_P/4._R_P
      bt%c(1) = 1._R_P/3._R_P
      bt%c(2) = 1._R_P
   case('radau-iia-3')
      ! Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5
      bt = zero_tableau(3_I4P, 5_I4P)
      bt%a(1,1) = 0.1968154772236604258683861429918298896007_R_P
      bt%a(1,2) = -0.06553542585019838810852278256960869180125_R_P
      bt%a(1,3) = 0.02377097434822015242040823210718966300399_R_P
      bt%a(2,1) = 0.3944243147390872769974116714584975806901_R_P
      bt%a(2,2) = 0.2920734116652284630205027458970589992882_R_P
      bt%a(2,3) = -0.04154875212599793019818600988496744078177_R_P
      bt%a(3,1) = 0.3764030627004672750500754423692807946676_R_P
      bt%a(3,2) = 0.5124858261884216138388134465196080942213_R_P
      bt%a(3,3) = 1._R_P/9._R_P
      bt%b(1) = 0.3764030627004672750500754423692807946676_R_P
      bt%b(2) = 0.5124858261884216138388134465196080942213_R_P
      bt%b(3) = 1._R_P/9._R_P
      bt%c(1) = 0.1550510257216821901802715925294108608034_R_P
      bt%c(2) = 0.6449489742783178098197284074705891391966_R_P
      bt%c(3) = 1._R_P
   endselect
   endfunction butcher_firk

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
endmodule selah_schemes_firk
