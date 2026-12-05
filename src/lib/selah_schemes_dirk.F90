!< SELAH, L0: the diagonally implicit Runge–Kutta tableaux of issue #13 (generated: do not edit).
module selah_schemes_dirk
!< SELAH, L0: the diagonally implicit Runge–Kutta tableaux of issue #13 (generated: do not edit).
!<
!< Written by `python3 -I notes/dirk-imex-check.py --module > src/lib/selah_schemes_dirk.F90` from the published
!< coefficients in `notes/methods/dirk/<name>.json`, after it has checked each tableau against every order condition up
!< to its order in 100-digit arithmetic (and its stage order, stiff accuracy and stiff limits against what its source
!< states). Rationals whose numerator and denominator are exact in single precision are typed p/q; every other
!< coefficient as 40 significant digits, rounded once by the compiler. A is lower triangular, its diagonal included.
!< The scheme names, their constants and RK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_dirk`.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_dirk

contains
   pure function butcher_dirk(scheme) result(bt)
   !< Butcher tableau of one of these schemes (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau.

   select case(trim(adjustl(scheme)))
   case('alexander-2')
      ! R. Alexander (1977), SIAM J. Numer. Anal. 14(6), 1006-1021 (the two-stage L-stable SDIRK); C. A. Kennedy and
      ! M. H. Carpenter (2016), NASA/TM-2016-219173, Sect. 4.1.2, Butcher array (221) (printed p. 72), as read
      bt = zero_tableau(2_I4P, 2_I4P)
      bt%a(1,1) = 0.2928932188134524755991556378951509607152_R_P
      bt%a(2,1) = 0.7071067811865475244008443621048490392848_R_P
      bt%a(2,2) = 0.2928932188134524755991556378951509607152_R_P
      bt%b(1) = 0.7071067811865475244008443621048490392848_R_P
      bt%b(2) = 0.2928932188134524755991556378951509607152_R_P
      bt%c(1) = 0.2928932188134524755991556378951509607152_R_P
      bt%c(2) = 1._R_P
   case('alexander-3')
      ! R. Alexander (1977), SIAM J. Numer. Anal. 14(6), 1006-1021, "Diagonally implicit Runge-Kutta methods for stiff
      ! O.D.E.'s"; Hairer & Wanner, Solving ODEs II, p. 106
      bt = zero_tableau(3_I4P, 3_I4P)
      bt%a(1,1) = 0.4358665215084589994160194511935568425293_R_P
      bt%a(2,1) = 0.2820667392457705002919902744032215787354_R_P
      bt%a(2,2) = 0.4358665215084589994160194511935568425293_R_P
      bt%a(3,1) = 1.208496649176010070336477684063323111495_R_P
      bt%a(3,2) = -0.6443631706844690697524971352568799540247_R_P
      bt%a(3,3) = 0.4358665215084589994160194511935568425293_R_P
      bt%b(1) = 1.208496649176010070336477684063323111495_R_P
      bt%b(2) = -0.6443631706844690697524971352568799540247_R_P
      bt%b(3) = 0.4358665215084589994160194511935568425293_R_P
      bt%c(1) = 0.4358665215084589994160194511935568425293_R_P
      bt%c(2) = 0.7179332607542294997080097255967784212646_R_P
      bt%c(3) = 1._R_P
   case('backward-euler')
      ! L. Euler (1768); as a one-stage DIRK: Hairer & Wanner, Solving ODEs II, Section IV.3
      bt = zero_tableau(1_I4P, 1_I4P)
      bt%a(1,1) = 1._R_P
      bt%b(1) = 1._R_P
      bt%c(1) = 1._R_P
   case('crouzeix-3')
      ! Hairer, Norsett & Wanner, Solving ODEs I (2nd ed.), Section II.7, p. 207 (as quoted by Ascher, Ruuth & Spiteri
      ! 1997, Sec. 2.4)
      bt = zero_tableau(2_I4P, 3_I4P)
      bt%a(1,1) = 0.7886751345948128822545743902509787278238_R_P
      bt%a(2,1) = -0.5773502691896257645091487805019574556476_R_P
      bt%a(2,2) = 0.7886751345948128822545743902509787278238_R_P
      bt%b(1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%c(1) = 0.7886751345948128822545743902509787278238_R_P
      bt%c(2) = 0.2113248654051871177454256097490212721762_R_P
   case('gauss-1')
      ! Hairer & Wanner, Solving ODEs II, Section IV.3 (the one-stage Gauss method)
      bt = zero_tableau(1_I4P, 2_I4P)
      bt%a(1,1) = 1._R_P/2._R_P
      bt%b(1) = 1._R_P
      bt%c(1) = 1._R_P/2._R_P
   case('trapezoid')
      ! Kennedy & Carpenter (2016), NASA/TM-2016-219173 (the trapezoidal ESDIRK); Gottlieb et al. (2022), Sec. 2.4
      bt = zero_tableau(2_I4P, 2_I4P)
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(2,2) = 1._R_P/2._R_P
      bt%b(1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%c(2) = 1._R_P
   endselect
   endfunction butcher_dirk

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
endmodule selah_schemes_dirk
