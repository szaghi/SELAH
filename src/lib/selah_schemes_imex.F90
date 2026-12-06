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
   case('kc-ark-3')
      ! C. A. Kennedy and M. H. Carpenter (2001), Additive Runge-Kutta schemes for convection-diffusion-reaction
      ! equations, NASA/TM-2001-211038 (= Appl. Numer. Math. 44 (2003) 139-181), Appendix D, Appendix D, printed p. 47
      ! (PDF p. 51), tables 'ARK3(2)4L[2]SA - ERK' and '- ESDIRK'
      bt = zero_pair(4_I4P, 3_I4P)
      allocate(bt%b_hat(4), bt%b_hat_im(4)) ; bt%b_hat = 0._R_P ; bt%b_hat_im = 0._R_P
      bt%embedded_order = 2_I4P
      bt%a(2,1) = 0.8717330430169179988320388950590125027645_R_P
      bt%a(3,1) = 0.5275890119763004115618079766722914408876_R_P
      bt%a(3,2) = 0.07241098802369958843819203208518599088698_R_P
      bt%a(4,1) = 0.3990960076760701320627260685975778145385_R_P
      bt%a(4,2) = -0.4375576546135194437228463747348862825847_R_P
      bt%a(4,3) = 1.038461646937449311660120300601880176655_R_P
      bt%b(1) = 0.18764102434672382516129213331380067349_R_P
      bt%b(2) = -0.5952974735769549480478230473706443582188_R_P
      bt%b(3) = 0.9717899277217721234705114616271378792182_R_P
      bt%b(4) = 0.4358665215084589994160194475295062513823_R_P
      bt%b_hat(1) = 0.2147402862233891404862383521089097657791_R_P
      bt%b_hat(2) = -0.4851622638849390928209050538171743017757_R_P
      bt%b_hat(3) = 0.8687250025203875511662123688667549217532_R_P
      bt%b_hat(4) = 0.4016969751411624011684543450940068201771_R_P
      bt%c(2) = 0.8717330430169179988320388950590125027645_R_P
      bt%c(3) = 3._R_P/5._R_P
      bt%c(4) = 1._R_P
      bt%a_im(2,1) = 0.4358665215084589994160194475295062513823_R_P
      bt%a_im(2,2) = 0.4358665215084589994160194475295062513823_R_P
      bt%a_im(3,1) = 0.2576482460664272457999960091424190360339_R_P
      bt%a_im(3,2) = -0.0935147675748862452160154640891242513859_R_P
      bt%a_im(3,3) = 0.4358665215084589994160194475295062513823_R_P
      bt%a_im(4,1) = 0.18764102434672382516129213331380067349_R_P
      bt%a_im(4,2) = -0.5952974735769549480478230473706443582188_R_P
      bt%a_im(4,3) = 0.9717899277217721234705114616271378792182_R_P
      bt%a_im(4,4) = 0.4358665215084589994160194475295062513823_R_P
      bt%b_im(1) = 0.18764102434672382516129213331380067349_R_P
      bt%b_im(2) = -0.5952974735769549480478230473706443582188_R_P
      bt%b_im(3) = 0.9717899277217721234705114616271378792182_R_P
      bt%b_im(4) = 0.4358665215084589994160194475295062513823_R_P
      bt%b_hat_im(1) = 0.2147402862233891404862383521089097657791_R_P
      bt%b_hat_im(2) = -0.4851622638849390928209050538171743017757_R_P
      bt%b_hat_im(3) = 0.8687250025203875511662123688667549217532_R_P
      bt%b_hat_im(4) = 0.4016969751411624011684543450940068201771_R_P
      bt%c_im(2) = 0.8717330430169179988320388950590125027645_R_P
      bt%c_im(3) = 3._R_P/5._R_P
      bt%c_im(4) = 1._R_P
   case('kc-ark-4')
      ! C. A. Kennedy and M. H. Carpenter (2001), Additive Runge-Kutta schemes for convection-diffusion-reaction
      ! equations, NASA/TM-2001-211038 (= Appl. Numer. Math. 44 (2003) 139-181), Appendix D, Appendix D, printed p. 47
      ! (ERK, PDF p. 51) and p. 48 (ESDIRK, PDF p. 52)
      bt = zero_pair(6_I4P, 4_I4P)
      allocate(bt%b_hat(6), bt%b_hat_im(6)) ; bt%b_hat = 0._R_P ; bt%b_hat_im = 0._R_P
      bt%embedded_order = 3_I4P
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(3,1) = 13861._R_P/62500._R_P
      bt%a(3,2) = 6889._R_P/62500._R_P
      bt%a(4,1) = -0.04884659515311857752656878543570074280412_R_P
      bt%a(4,2) = -0.1777206523264009984453621305375355484604_R_P
      bt%a(4,3) = 0.8465672474795195759719309050966164951844_R_P
      bt%a(5,1) = -0.1554168584249154917624065071346779555674_R_P
      bt%a(5,2) = -0.3567050098221991313954541179425799955063_R_P
      bt%a(5,3) = 1.058725879868442710625508787724715669494_R_P
      bt%a(5,4) = 0.3033959883786719125323518446036967451086_R_P
      bt%a(6,1) = 0.2014243506726763270763697129056103590402_R_P
      bt%a(6,2) = 0.008742057842904184136297286318481204814778_R_P
      bt%a(6,3) = 0.1599399570716811457232289886843245178661_R_P
      bt%a(6,4) = 0.4038290605220774958815176742538049252322_R_P
      bt%a(6,5) = 4040._R_P/17871._R_P
      bt%b(1) = 82889._R_P/524892._R_P
      bt%b(3) = 15625._R_P/83664._R_P
      bt%b(4) = 69875._R_P/102672._R_P
      bt%b(5) = -2260._R_P/8211._R_P
      bt%b(6) = 1._R_P/4._R_P
      bt%b_hat(1) = 0.1547118007632121769919635322687398539765_R_P
      bt%b_hat(3) = 0.1892051916606802225765330308147469142725_R_P
      bt%b_hat(4) = 0.7020453712289218484364080715133005856875_R_P
      bt%b_hat(5) = -3700637._R_P/11593932._R_P
      bt%b_hat(6) = 61727._R_P/225920._R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%c(3) = 83._R_P/250._R_P
      bt%c(4) = 31._R_P/50._R_P
      bt%c(5) = 17._R_P/20._R_P
      bt%c(6) = 1._R_P
      bt%a_im(2,1) = 1._R_P/4._R_P
      bt%a_im(2,2) = 1._R_P/4._R_P
      bt%a_im(3,1) = 8611._R_P/62500._R_P
      bt%a_im(3,2) = -1743._R_P/31250._R_P
      bt%a_im(3,3) = 1._R_P/4._R_P
      bt%a_im(4,1) = 0.1446368660269821802178774980160161604502_R_P
      bt%a_im(4,2) = -654441._R_P/2922500._R_P
      bt%a_im(4,3) = 174375._R_P/388108._R_P
      bt%a_im(4,4) = 1._R_P/4._R_P
      bt%a_im(5,1) = 0.09825878328356477116927181444628567517844_R_P
      bt%a_im(5,2) = -0.5915442428196703937258226909013830745588_R_P
      bt%a_im(5,3) = 0.8101210538282996150074659651092668414459_R_P
      bt%a_im(5,4) = 2285395._R_P/8070912._R_P
      bt%a_im(5,5) = 1._R_P/4._R_P
      bt%a_im(6,1) = 82889._R_P/524892._R_P
      bt%a_im(6,3) = 15625._R_P/83664._R_P
      bt%a_im(6,4) = 69875._R_P/102672._R_P
      bt%a_im(6,5) = -2260._R_P/8211._R_P
      bt%a_im(6,6) = 1._R_P/4._R_P
      bt%b_im(1) = 82889._R_P/524892._R_P
      bt%b_im(3) = 15625._R_P/83664._R_P
      bt%b_im(4) = 69875._R_P/102672._R_P
      bt%b_im(5) = -2260._R_P/8211._R_P
      bt%b_im(6) = 1._R_P/4._R_P
      bt%b_hat_im(1) = 0.1547118007632121769919635322687398539765_R_P
      bt%b_hat_im(3) = 0.1892051916606802225765330308147469142725_R_P
      bt%b_hat_im(4) = 0.7020453712289218484364080715133005856875_R_P
      bt%b_hat_im(5) = -3700637._R_P/11593932._R_P
      bt%b_hat_im(6) = 61727._R_P/225920._R_P
      bt%c_im(2) = 1._R_P/2._R_P
      bt%c_im(3) = 83._R_P/250._R_P
      bt%c_im(4) = 31._R_P/50._R_P
      bt%c_im(5) = 17._R_P/20._R_P
      bt%c_im(6) = 1._R_P
   case('kc-ark-5')
      ! C. A. Kennedy and M. H. Carpenter (2001), Additive Runge-Kutta schemes for convection-diffusion-reaction
      ! equations, NASA/TM-2001-211038 (= Appl. Numer. Math. 44 (2003) 139-181), Appendix D, Appendix D, printed p. 49
      ! (PDF p. 53, landscape), tables 'ARK5(4)8L[2]SA - ERK' and '- ESDIRK'
      bt = zero_pair(8_I4P, 5_I4P)
      allocate(bt%b_hat(8), bt%b_hat_im(8)) ; bt%b_hat = 0._R_P ; bt%b_hat_im = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 41._R_P/100._R_P
      bt%a(3,1) = 0.1775352077758099225865632535007227650405_R_P
      bt%a(3,2) = 0.08239437667257023224031024741909656310274_R_P
      bt%a(4,1) = 0.1226230790297689456384689999195529823538_R_P
      bt%a(4,3) = 0.07552740766273467677144590549150729557183_R_P
      bt%a(5,1) = 2.29017764949381256551157438889230477302_R_P
      bt%a(5,3) = 11.24492576514373631627589165660391570293_R_P
      bt%a(5,4) = -12.61510341463754888178746606278724382204_R_P
      bt%a(6,1) = 0.4029445178347679347474998695115736282956_R_P
      bt%a(6,3) = 1.354012380018145325552676966642568510128_R_P
      bt%a(6,4) = -1.485700898840606196250009058396354307976_R_P
      bt%a(6,5) = -0.03125599901230706405016778444326792075545_R_P
      bt%a(7,1) = 1.464138443084407828034265911725083947895_R_P
      bt%a(7,3) = 7.230468679858014971695545986363389010526_R_P
      bt%a(7,4) = -7.84460712294242279972981191244949385894_R_P
      bt%a(7,5) = -1._R_P/8._R_P
      bt%a(7,6) = -1._R_P/8._R_P
      bt%a(8,1) = -1.674808004997764259748396238721858539197_R_P
      bt%a(8,3) = -6.389438645559299027337506767991611122129_R_P
      bt%a(8,4) = 14.69220067651802295593910056622957750018_R_P
      bt%a(8,5) = 0.09466623432568270426404667712887468974533_R_P
      bt%a(8,6) = -7.211157327652860117963697166147132846546_R_P
      bt%a(8,7) = 1.488537067366217744846452928418662128683_R_P
      bt%b(1) = -0.09554858675139874122725407962850651805073_R_P
      bt%b(4) = 2.3386928037652461711145379275962166581_R_P
      bt%b(5) = -0.1404317560824752761450596483166446123056_R_P
      bt%b(6) = -2.070587707956558747976031312383484615303_R_P
      bt%b(7) = 0.7628752470251865942338071238100367918596_R_P
      bt%b(8) = 41._R_P/200._R_P
      bt%b_hat(1) = -0.09957696480500872786882917536761630944933_R_P
      bt%b_hat(4) = 2.407162879999774633247395496832239353114_R_P
      bt%b_hat(5) = -0.1601481830855135921539736318722138211008_R_P
      bt%b_hat(6) = -2.144236596444526440632166188753341753889_R_P
      bt%b_hat(7) = 0.7795656224249982861829208203444548075255_R_P
      bt%b_hat(8) = 0.2172332419102758412246527097979986223191_R_P
      bt%c(2) = 41._R_P/100._R_P
      bt%c(3) = 0.2599295844483801548268734991946154808852_R_P
      bt%c(4) = 0.1981504866925036224099149117138438094569_R_P
      bt%c(5) = 23._R_P/25._R_P
      bt%c(6) = 6._R_P/25._R_P
      bt%c(7) = 3._R_P/5._R_P
      bt%c(8) = 1._R_P
      bt%a_im(2,1) = 41._R_P/200._R_P
      bt%a_im(2,2) = 41._R_P/200._R_P
      bt%a_im(3,1) = 41._R_P/400._R_P
      bt%a_im(3,2) = -0.04757041555161984517312650791141314227141_R_P
      bt%a_im(3,3) = 41._R_P/200._R_P
      bt%a_im(4,1) = 0.07389944079200691894780881458226128362099_R_P
      bt%a_im(4,3) = -0.08074895409950329653789390648810848503857_R_P
      bt%a_im(4,4) = 41._R_P/200._R_P
      bt%a_im(5,1) = 0.2992181183080149996622753182222337049223_R_P
      bt%a_im(5,3) = 2.463820666114041600101997731039337396145_R_P
      bt%a_im(5,4) = -2.048038784422056599764273056573497659699_R_P
      bt%a_im(5,5) = 41._R_P/200._R_P
      bt%a_im(6,1) = 0.1468923844288130141933886044412074782041_R_P
      bt%a_im(6,3) = 0.117403328798815483949784892918394656547_R_P
      bt%a_im(6,4) = -0.2217019680024540170972486085298175304021_R_P
      bt%a_im(6,5) = -0.00759374522517448104592490611485687763691_R_P
      bt%a_im(6,6) = 41._R_P/200._R_P
      bt%a_im(7,1) = 0.1784572956031955249765802645515320402915_R_P
      bt%a_im(7,3) = 1.019746745219920646267506341629191104945_R_P
      bt%a_im(7,4) = -0.2215453503939636667830124512856744637972_R_P
      bt%a_im(7,5) = -0.03612491620526531590777197391004620824426_R_P
      bt%a_im(7,6) = -0.5455337742238871885533021986472171357498_R_P
      bt%a_im(7,7) = 41._R_P/200._R_P
      bt%a_im(8,1) = -0.09554858675139874122725407962850651805073_R_P
      bt%a_im(8,4) = 2.3386928037652461711145379275962166581_R_P
      bt%a_im(8,5) = -0.1404317560824752761450596483166446123056_R_P
      bt%a_im(8,6) = -2.070587707956558747976031312383484615303_R_P
      bt%a_im(8,7) = 0.7628752470251865942338071238100367918596_R_P
      bt%a_im(8,8) = 41._R_P/200._R_P
      bt%b_im(1) = -0.09554858675139874122725407962850651805073_R_P
      bt%b_im(4) = 2.3386928037652461711145379275962166581_R_P
      bt%b_im(5) = -0.1404317560824752761450596483166446123056_R_P
      bt%b_im(6) = -2.070587707956558747976031312383484615303_R_P
      bt%b_im(7) = 0.7628752470251865942338071238100367918596_R_P
      bt%b_im(8) = 41._R_P/200._R_P
      bt%b_hat_im(1) = -0.09957696480500872786882917536761630944933_R_P
      bt%b_hat_im(4) = 2.407162879999774633247395496832239353114_R_P
      bt%b_hat_im(5) = -0.1601481830855135921539736318722138211008_R_P
      bt%b_hat_im(6) = -2.144236596444526440632166188753341753889_R_P
      bt%b_hat_im(7) = 0.7795656224249982861829208203444548075255_R_P
      bt%b_hat_im(8) = 0.2172332419102758412246527097979986223191_R_P
      bt%c_im(2) = 41._R_P/100._R_P
      bt%c_im(3) = 0.2599295844483801548268734991946154808852_R_P
      bt%c_im(4) = 0.1981504866925036224099149117138438094569_R_P
      bt%c_im(5) = 23._R_P/25._R_P
      bt%c_im(6) = 6._R_P/25._R_P
      bt%c_im(7) = 3._R_P/5._R_P
      bt%c_im(8) = 1._R_P
   case('pr-ssp2-222')
      ! L. Pareschi, G. Russo (2005), Implicit-explicit Runge-Kutta schemes and applications to hyperbolic systems
      ! with relaxation, Journal of Scientific Computing 25, 129-155, Table 2 (arXiv p. 7)
      bt = zero_pair(2_I4P, 2_I4P)
      bt%a(2,1) = 1._R_P
      bt%b(1) = 1._R_P/2._R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%c(2) = 1._R_P
      bt%a_im(1,1) = 0.2928932188134524755991556378951509607152_R_P
      bt%a_im(2,1) = 0.4142135623730950488016887242096980785697_R_P
      bt%a_im(2,2) = 0.2928932188134524755991556378951509607152_R_P
      bt%b_im(1) = 1._R_P/2._R_P
      bt%b_im(2) = 1._R_P/2._R_P
      bt%c_im(1) = 0.2928932188134524755991556378951509607152_R_P
      bt%c_im(2) = 0.7071067811865475244008443621048490392848_R_P
   case('pr-ssp2-322')
      ! L. Pareschi, G. Russo (2005), Implicit-explicit Runge-Kutta schemes and applications to hyperbolic systems
      ! with relaxation, Journal of Scientific Computing 25, 129-155, Table 3 (arXiv p. 7)
      bt = zero_pair(3_I4P, 2_I4P)
      bt%a(3,2) = 1._R_P
      bt%b(2) = 1._R_P/2._R_P
      bt%b(3) = 1._R_P/2._R_P
      bt%c(3) = 1._R_P
      bt%a_im(1,1) = 1._R_P/2._R_P
      bt%a_im(2,1) = -1._R_P/2._R_P
      bt%a_im(2,2) = 1._R_P/2._R_P
      bt%a_im(3,2) = 1._R_P/2._R_P
      bt%a_im(3,3) = 1._R_P/2._R_P
      bt%b_im(2) = 1._R_P/2._R_P
      bt%b_im(3) = 1._R_P/2._R_P
      bt%c_im(1) = 1._R_P/2._R_P
      bt%c_im(3) = 1._R_P
   case('pr-ssp2-332')
      ! L. Pareschi, G. Russo (2005), Implicit-explicit Runge-Kutta schemes and applications to hyperbolic systems
      ! with relaxation, Journal of Scientific Computing 25, 129-155, Table 4 (arXiv p. 7)
      bt = zero_pair(3_I4P, 2_I4P)
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(3,1) = 1._R_P/2._R_P
      bt%a(3,2) = 1._R_P/2._R_P
      bt%b(1) = 1._R_P/3._R_P
      bt%b(2) = 1._R_P/3._R_P
      bt%b(3) = 1._R_P/3._R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%c(3) = 1._R_P
      bt%a_im(1,1) = 1._R_P/4._R_P
      bt%a_im(2,2) = 1._R_P/4._R_P
      bt%a_im(3,1) = 1._R_P/3._R_P
      bt%a_im(3,2) = 1._R_P/3._R_P
      bt%a_im(3,3) = 1._R_P/3._R_P
      bt%b_im(1) = 1._R_P/3._R_P
      bt%b_im(2) = 1._R_P/3._R_P
      bt%b_im(3) = 1._R_P/3._R_P
      bt%c_im(1) = 1._R_P/4._R_P
      bt%c_im(2) = 1._R_P/4._R_P
      bt%c_im(3) = 1._R_P
   case('pr-ssp3-332')
      ! L. Pareschi, G. Russo (2005), Implicit-explicit Runge-Kutta schemes and applications to hyperbolic systems
      ! with relaxation, Journal of Scientific Computing 25, 129-155, Table 5 (arXiv p. 8)
      bt = zero_pair(3_I4P, 2_I4P)
      bt%a(2,1) = 1._R_P
      bt%a(3,1) = 1._R_P/4._R_P
      bt%a(3,2) = 1._R_P/4._R_P
      bt%b(1) = 1._R_P/6._R_P
      bt%b(2) = 1._R_P/6._R_P
      bt%b(3) = 2._R_P/3._R_P
      bt%c(2) = 1._R_P
      bt%c(3) = 1._R_P/2._R_P
      bt%a_im(1,1) = 0.2928932188134524755991556378951509607152_R_P
      bt%a_im(2,1) = 0.4142135623730950488016887242096980785697_R_P
      bt%a_im(2,2) = 0.2928932188134524755991556378951509607152_R_P
      bt%a_im(3,1) = 0.2071067811865475244008443621048490392848_R_P
      bt%a_im(3,3) = 0.2928932188134524755991556378951509607152_R_P
      bt%b_im(1) = 1._R_P/6._R_P
      bt%b_im(2) = 1._R_P/6._R_P
      bt%b_im(3) = 2._R_P/3._R_P
      bt%c_im(1) = 0.2928932188134524755991556378951509607152_R_P
      bt%c_im(2) = 0.7071067811865475244008443621048490392848_R_P
      bt%c_im(3) = 1._R_P/2._R_P
   case('pr-ssp3-433')
      ! L. Pareschi, G. Russo (2005), Implicit-explicit Runge-Kutta schemes and applications to hyperbolic systems
      ! with relaxation, Journal of Scientific Computing 25, 129-155, Table 6 (arXiv p. 8)
      bt = zero_pair(4_I4P, 3_I4P)
      bt%a(3,2) = 1._R_P
      bt%a(4,2) = 1._R_P/4._R_P
      bt%a(4,3) = 1._R_P/4._R_P
      bt%b(2) = 1._R_P/6._R_P
      bt%b(3) = 1._R_P/6._R_P
      bt%b(4) = 2._R_P/3._R_P
      bt%c(3) = 1._R_P
      bt%c(4) = 1._R_P/2._R_P
      bt%a_im(1,1) = 0.2416942607882083837938858655089804902963_R_P
      bt%a_im(2,1) = -0.2416942607882083837938858655089804902963_R_P
      bt%a_im(2,2) = 0.2416942607882083837938858655089804902963_R_P
      bt%a_im(3,2) = 0.7583057392117916162061141344910195097037_R_P
      bt%a_im(3,3) = 0.2416942607882083837938858655089804902963_R_P
      bt%a_im(4,1) = 0.06042356519705209594847146637724512257407_R_P
      bt%a_im(4,2) = 0.1291528696058958081030570672455097548519_R_P
      bt%a_im(4,3) = 0.06872930440884371215458560086826463227779_R_P
      bt%a_im(4,4) = 0.2416942607882083837938858655089804902963_R_P
      bt%b_im(2) = 1._R_P/6._R_P
      bt%b_im(3) = 1._R_P/6._R_P
      bt%b_im(4) = 2._R_P/3._R_P
      bt%c_im(1) = 0.2416942607882083837938858655089804902963_R_P
      bt%c_im(3) = 1._R_P
      bt%c_im(4) = 1._R_P/2._R_P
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
