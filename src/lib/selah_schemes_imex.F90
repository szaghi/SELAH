!< SELAH, L0: the IMEX (additive) Runge–Kutta pairs of issue #13 (generated: do not edit).
module selah_schemes_imex
!< SELAH, L0: the IMEX (additive) Runge–Kutta pairs of issue #13 (generated: do not edit).
!<
!< Written by `python3 -I notes/dirk-imex-check.py --module-imex > src/lib/selah_schemes_imex.F90` from the published
!< coefficients in `notes/methods/imex/<name>.json`, after it has checked each pair against every order condition up to
!< its order (two-coloured trees: the coupling conditions included) in 100-digit arithmetic, and its stiff limits
!< against what its source states. The explicit tableau is a, b, c (b_hat), the implicit one a_im, b_im, c_im
!< (b_hat_im), lower triangular with its diagonal. Rationals whose numerator and denominator are exact in single
!< precision are typed p/q; every other coefficient as 40 significant digits, rounded once by the compiler. The scheme
!< names and IMEX_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_imex`.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_imex

contains
   pure function butcher_imex(scheme) result(bt)
   !< The two tableaux of one of these pairs (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableaux.

   select case(trim(adjustl(scheme)))
   case('ars-111')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.1 (preprint p. 6)
      bt = zero_pair(2_I4P, 1_I4P)
      bt%a(2,1) = 1._R_P
      bt%b(1) = 1._R_P
      bt%c(2) = 1._R_P
      bt%a_im(2,2) = 1._R_P
      bt%b_im(2) = 1._R_P
      bt%c_im(2) = 1._R_P
   case('ars-121')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.2 (preprint p. 6)
      bt = zero_pair(2_I4P, 1_I4P)
      bt%a(2,1) = 1._R_P
      bt%b(2) = 1._R_P
      bt%c(2) = 1._R_P
      bt%a_im(2,2) = 1._R_P
      bt%b_im(2) = 1._R_P
      bt%c_im(2) = 1._R_P
   case('ars-122')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.3 (preprint p. 7)
      bt = zero_pair(2_I4P, 2_I4P)
      bt%a(2,1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%a_im(2,2) = 1._R_P/2._R_P
      bt%b_im(2) = 1._R_P
      bt%c_im(2) = 1._R_P/2._R_P
   case('ars-222')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.6 (preprint p. 9)
      bt = zero_pair(3_I4P, 2_I4P)
      bt%a(2,1) = 0.2928932188134524755991556378951509607152_R_P
      bt%a(3,1) = -0.7071067811865475244008443621048490392848_R_P
      bt%a(3,2) = 1.707106781186547524400844362104849039285_R_P
      bt%b(1) = -0.7071067811865475244008443621048490392848_R_P
      bt%b(2) = 1.707106781186547524400844362104849039285_R_P
      bt%c(2) = 0.2928932188134524755991556378951509607152_R_P
      bt%c(3) = 1._R_P
      bt%a_im(2,2) = 0.2928932188134524755991556378951509607152_R_P
      bt%a_im(3,2) = 0.7071067811865475244008443621048490392848_R_P
      bt%a_im(3,3) = 0.2928932188134524755991556378951509607152_R_P
      bt%b_im(2) = 0.7071067811865475244008443621048490392848_R_P
      bt%b_im(3) = 0.2928932188134524755991556378951509607152_R_P
      bt%c_im(2) = 0.2928932188134524755991556378951509607152_R_P
      bt%c_im(3) = 1._R_P
   case('ars-232')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.5 (preprint p. 8)
      bt = zero_pair(3_I4P, 2_I4P)
      bt%a(2,1) = 0.2928932188134524755991556378951509607152_R_P
      bt%a(3,1) = -0.9428090415820633658677924828064653857131_R_P
      bt%a(3,2) = 1.942809041582063365867792482806465385713_R_P
      bt%b(2) = 0.7071067811865475244008443621048490392848_R_P
      bt%b(3) = 0.2928932188134524755991556378951509607152_R_P
      bt%c(2) = 0.2928932188134524755991556378951509607152_R_P
      bt%c(3) = 1._R_P
      bt%a_im(2,2) = 0.2928932188134524755991556378951509607152_R_P
      bt%a_im(3,2) = 0.7071067811865475244008443621048490392848_R_P
      bt%a_im(3,3) = 0.2928932188134524755991556378951509607152_R_P
      bt%b_im(2) = 0.7071067811865475244008443621048490392848_R_P
      bt%b_im(3) = 0.2928932188134524755991556378951509607152_R_P
      bt%c_im(2) = 0.2928932188134524755991556378951509607152_R_P
      bt%c_im(3) = 1._R_P
   case('ars-233')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.4 (preprint p. 8)
      bt = zero_pair(3_I4P, 3_I4P)
      bt%a(2,1) = 0.7886751345948128822545743902509787278238_R_P
      bt%a(3,1) = -0.2113248654051871177454256097490212721762_R_P
      bt%a(3,2) = 0.4226497308103742354908512194980425443524_R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%b(3) = 1._R_P/2._R_P
      bt%c(2) = 0.7886751345948128822545743902509787278238_R_P
      bt%c(3) = 0.2113248654051871177454256097490212721762_R_P
      bt%a_im(2,2) = 0.7886751345948128822545743902509787278238_R_P
      bt%a_im(3,2) = -0.5773502691896257645091487805019574556476_R_P
      bt%a_im(3,3) = 0.7886751345948128822545743902509787278238_R_P
      bt%b_im(2) = 1._R_P/2._R_P
      bt%b_im(3) = 1._R_P/2._R_P
      bt%c_im(2) = 0.7886751345948128822545743902509787278238_R_P
      bt%c_im(3) = 0.2113248654051871177454256097490212721762_R_P
   case('ars-343')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.7 (preprint pp. 9-10)
      bt = zero_pair(4_I4P, 3_I4P)
      bt%a(2,1) = 0.4358665215084589994160194511935568425293_R_P
      bt%a(3,1) = 0.3212788862720422546408794181475018522202_R_P
      bt%a(3,2) = 0.3966543744821872450671303074492765690445_R_P
      bt%a(4,1) = -0.1058582958_R_P
      bt%a(4,2) = 0.5529291479_R_P
      bt%a(4,3) = 0.5529291479_R_P
      bt%b(2) = 1.208496649176010070336477684063323111495_R_P
      bt%b(3) = -0.6443631706844690697524971352568799540247_R_P
      bt%b(4) = 0.4358665215084589994160194511935568425293_R_P
      bt%c(2) = 0.4358665215084589994160194511935568425293_R_P
      bt%c(3) = 0.7179332607542294997080097255967784212646_R_P
      bt%c(4) = 1._R_P
      bt%a_im(2,2) = 0.4358665215084589994160194511935568425293_R_P
      bt%a_im(3,2) = 0.2820667392457705002919902744032215787354_R_P
      bt%a_im(3,3) = 0.4358665215084589994160194511935568425293_R_P
      bt%a_im(4,2) = 1.208496649176010070336477684063323111495_R_P
      bt%a_im(4,3) = -0.6443631706844690697524971352568799540247_R_P
      bt%a_im(4,4) = 0.4358665215084589994160194511935568425293_R_P
      bt%b_im(2) = 1.208496649176010070336477684063323111495_R_P
      bt%b_im(3) = -0.6443631706844690697524971352568799540247_R_P
      bt%b_im(4) = 0.4358665215084589994160194511935568425293_R_P
      bt%c_im(2) = 0.4358665215084589994160194511935568425293_R_P
      bt%c_im(3) = 0.7179332607542294997080097255967784212646_R_P
      bt%c_im(4) = 1._R_P
   case('ars-443')
      ! U. M. Ascher, S. J. Ruuth, R. J. Spiteri (1997), Implicit-explicit Runge-Kutta methods for time-dependent
      ! partial differential equations, Applied Numerical Mathematics 25, 151-167, Sec. 2.8 (preprint p. 10)
      bt = zero_pair(5_I4P, 3_I4P)
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(3,1) = 11._R_P/18._R_P
      bt%a(3,2) = 1._R_P/18._R_P
      bt%a(4,1) = 5._R_P/6._R_P
      bt%a(4,2) = -5._R_P/6._R_P
      bt%a(4,3) = 1._R_P/2._R_P
      bt%a(5,1) = 1._R_P/4._R_P
      bt%a(5,2) = 7._R_P/4._R_P
      bt%a(5,3) = 3._R_P/4._R_P
      bt%a(5,4) = -7._R_P/4._R_P
      bt%b(1) = 1._R_P/4._R_P
      bt%b(2) = 7._R_P/4._R_P
      bt%b(3) = 3._R_P/4._R_P
      bt%b(4) = -7._R_P/4._R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%c(3) = 2._R_P/3._R_P
      bt%c(4) = 1._R_P/2._R_P
      bt%c(5) = 1._R_P
      bt%a_im(2,2) = 1._R_P/2._R_P
      bt%a_im(3,2) = 1._R_P/6._R_P
      bt%a_im(3,3) = 1._R_P/2._R_P
      bt%a_im(4,2) = -1._R_P/2._R_P
      bt%a_im(4,3) = 1._R_P/2._R_P
      bt%a_im(4,4) = 1._R_P/2._R_P
      bt%a_im(5,2) = 3._R_P/2._R_P
      bt%a_im(5,3) = -3._R_P/2._R_P
      bt%a_im(5,4) = 1._R_P/2._R_P
      bt%a_im(5,5) = 1._R_P/2._R_P
      bt%b_im(2) = 3._R_P/2._R_P
      bt%b_im(3) = -3._R_P/2._R_P
      bt%b_im(4) = 1._R_P/2._R_P
      bt%b_im(5) = 1._R_P/2._R_P
      bt%c_im(2) = 1._R_P/2._R_P
      bt%c_im(3) = 2._R_P/3._R_P
      bt%c_im(4) = 1._R_P/2._R_P
      bt%c_im(5) = 1._R_P
   endselect
   endfunction butcher_imex

   pure function zero_pair(s, p) result(bt)
   !< A zero pair of s stages and declared order p.
   integer(I4P), intent(in) :: s  !< Stages.
   integer(I4P), intent(in) :: p  !< Order.
   type(butcher_tableau)    :: bt !< Tableaux.

   bt%stages = s
   bt%order = p
   allocate(bt%a(s,s), bt%b(s), bt%c(s), bt%a_im(s,s), bt%b_im(s), bt%c_im(s))
   bt%a = 0._R_P
   bt%b = 0._R_P
   bt%c = 0._R_P
   bt%a_im = 0._R_P
   bt%b_im = 0._R_P
   bt%c_im = 0._R_P
   endfunction zero_pair
endmodule selah_schemes_imex
