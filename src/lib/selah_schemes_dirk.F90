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
   case('hw-sdirk-43')
      ! E. Hairer and G. Wanner, Solving Ordinary Differential Equations II (2nd ed., Springer 1996), Section IV.6,
      ! Table 6.5 / Eq. (6.16)
      bt = zero_tableau(5_I4P, 4_I4P)
      allocate(bt%b_hat(5)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 3_I4P
      bt%a(1,1) = 1._R_P/4._R_P
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(2,2) = 1._R_P/4._R_P
      bt%a(3,1) = 17._R_P/50._R_P
      bt%a(3,2) = -1._R_P/25._R_P
      bt%a(3,3) = 1._R_P/4._R_P
      bt%a(4,1) = 371._R_P/1360._R_P
      bt%a(4,2) = -137._R_P/2720._R_P
      bt%a(4,3) = 15._R_P/544._R_P
      bt%a(4,4) = 1._R_P/4._R_P
      bt%a(5,1) = 25._R_P/24._R_P
      bt%a(5,2) = -49._R_P/48._R_P
      bt%a(5,3) = 125._R_P/16._R_P
      bt%a(5,4) = -85._R_P/12._R_P
      bt%a(5,5) = 1._R_P/4._R_P
      bt%b(1) = 25._R_P/24._R_P
      bt%b(2) = -49._R_P/48._R_P
      bt%b(3) = 125._R_P/16._R_P
      bt%b(4) = -85._R_P/12._R_P
      bt%b(5) = 1._R_P/4._R_P
      bt%b_hat(1) = 59._R_P/48._R_P
      bt%b_hat(2) = -17._R_P/96._R_P
      bt%b_hat(3) = 225._R_P/32._R_P
      bt%b_hat(4) = -85._R_P/12._R_P
      bt%c(1) = 1._R_P/4._R_P
      bt%c(2) = 3._R_P/4._R_P
      bt%c(3) = 11._R_P/20._R_P
      bt%c(4) = 1._R_P/2._R_P
      bt%c(5) = 1._R_P
   case('kc-esdirk-3')
      ! C. A. Kennedy and M. H. Carpenter (2001), Additive Runge-Kutta schemes for convection-diffusion-reaction
      ! equations, NASA/TM-2001-211038 (= Appl. Numer. Math. 44 (2003) 139-181), Appendix D, Appendix D, printed p. 47
      ! (PDF p. 51), tables 'ARK3(2)4L[2]SA - ERK' and '- ESDIRK'
      bt = zero_tableau(4_I4P, 3_I4P)
      allocate(bt%b_hat(4)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 2_I4P
      bt%a(2,1) = 0.4358665215084589994160194475295062513823_R_P
      bt%a(2,2) = 0.4358665215084589994160194475295062513823_R_P
      bt%a(3,1) = 0.2576482460664272457999960091424190360339_R_P
      bt%a(3,2) = -0.0935147675748862452160154640891242513859_R_P
      bt%a(3,3) = 0.4358665215084589994160194475295062513823_R_P
      bt%a(4,1) = 0.18764102434672382516129213331380067349_R_P
      bt%a(4,2) = -0.5952974735769549480478230473706443582188_R_P
      bt%a(4,3) = 0.9717899277217721234705114616271378792182_R_P
      bt%a(4,4) = 0.4358665215084589994160194475295062513823_R_P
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
   case('kc-esdirk-4')
      ! C. A. Kennedy and M. H. Carpenter (2001), Additive Runge-Kutta schemes for convection-diffusion-reaction
      ! equations, NASA/TM-2001-211038 (= Appl. Numer. Math. 44 (2003) 139-181), Appendix D, Appendix D, printed p. 47
      ! (ERK, PDF p. 51) and p. 48 (ESDIRK, PDF p. 52)
      bt = zero_tableau(6_I4P, 4_I4P)
      allocate(bt%b_hat(6)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 3_I4P
      bt%a(2,1) = 1._R_P/4._R_P
      bt%a(2,2) = 1._R_P/4._R_P
      bt%a(3,1) = 8611._R_P/62500._R_P
      bt%a(3,2) = -1743._R_P/31250._R_P
      bt%a(3,3) = 1._R_P/4._R_P
      bt%a(4,1) = 0.1446368660269821802178774980160161604502_R_P
      bt%a(4,2) = -654441._R_P/2922500._R_P
      bt%a(4,3) = 174375._R_P/388108._R_P
      bt%a(4,4) = 1._R_P/4._R_P
      bt%a(5,1) = 0.09825878328356477116927181444628567517844_R_P
      bt%a(5,2) = -0.5915442428196703937258226909013830745588_R_P
      bt%a(5,3) = 0.8101210538282996150074659651092668414459_R_P
      bt%a(5,4) = 2285395._R_P/8070912._R_P
      bt%a(5,5) = 1._R_P/4._R_P
      bt%a(6,1) = 82889._R_P/524892._R_P
      bt%a(6,3) = 15625._R_P/83664._R_P
      bt%a(6,4) = 69875._R_P/102672._R_P
      bt%a(6,5) = -2260._R_P/8211._R_P
      bt%a(6,6) = 1._R_P/4._R_P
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
   case('kc-esdirk-5')
      ! C. A. Kennedy and M. H. Carpenter (2001), Additive Runge-Kutta schemes for convection-diffusion-reaction
      ! equations, NASA/TM-2001-211038 (= Appl. Numer. Math. 44 (2003) 139-181), Appendix D, Appendix D, printed p. 49
      ! (PDF p. 53, landscape), tables 'ARK5(4)8L[2]SA - ERK' and '- ESDIRK'
      bt = zero_tableau(8_I4P, 5_I4P)
      allocate(bt%b_hat(8)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 41._R_P/200._R_P
      bt%a(2,2) = 41._R_P/200._R_P
      bt%a(3,1) = 41._R_P/400._R_P
      bt%a(3,2) = -0.04757041555161984517312650791141314227141_R_P
      bt%a(3,3) = 41._R_P/200._R_P
      bt%a(4,1) = 0.07389944079200691894780881458226128362099_R_P
      bt%a(4,3) = -0.08074895409950329653789390648810848503857_R_P
      bt%a(4,4) = 41._R_P/200._R_P
      bt%a(5,1) = 0.2992181183080149996622753182222337049223_R_P
      bt%a(5,3) = 2.463820666114041600101997731039337396145_R_P
      bt%a(5,4) = -2.048038784422056599764273056573497659699_R_P
      bt%a(5,5) = 41._R_P/200._R_P
      bt%a(6,1) = 0.1468923844288130141933886044412074782041_R_P
      bt%a(6,3) = 0.117403328798815483949784892918394656547_R_P
      bt%a(6,4) = -0.2217019680024540170972486085298175304021_R_P
      bt%a(6,5) = -0.00759374522517448104592490611485687763691_R_P
      bt%a(6,6) = 41._R_P/200._R_P
      bt%a(7,1) = 0.1784572956031955249765802645515320402915_R_P
      bt%a(7,3) = 1.019746745219920646267506341629191104945_R_P
      bt%a(7,4) = -0.2215453503939636667830124512856744637972_R_P
      bt%a(7,5) = -0.03612491620526531590777197391004620824426_R_P
      bt%a(7,6) = -0.5455337742238871885533021986472171357498_R_P
      bt%a(7,7) = 41._R_P/200._R_P
      bt%a(8,1) = -0.09554858675139874122725407962850651805073_R_P
      bt%a(8,4) = 2.3386928037652461711145379275962166581_R_P
      bt%a(8,5) = -0.1404317560824752761450596483166446123056_R_P
      bt%a(8,6) = -2.070587707956558747976031312383484615303_R_P
      bt%a(8,7) = 0.7628752470251865942338071238100367918596_R_P
      bt%a(8,8) = 41._R_P/200._R_P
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
   case('kc-sdirk-3')
      ! C. A. Kennedy and M. H. Carpenter (2016), NASA/TM-2016-219173, Diagonally implicit Runge-Kutta methods for
      ! ordinary differential equations. A review, Sect. 6.1.3, array (237) and text (printed p. 83); no table number
      bt = zero_tableau(4_I4P, 3_I4P)
      bt%a(1,1) = 9._R_P/40._R_P
      bt%a(2,1) = 163._R_P/520._R_P
      bt%a(2,2) = 9._R_P/40._R_P
      bt%a(3,1) = -6481433._R_P/8838675._R_P
      bt%a(3,2) = 1.241637024214602301815600188942347127822_R_P
      bt%a(3,3) = 9._R_P/40._R_P
      bt%a(4,1) = 4032._R_P/9943._R_P
      bt%a(4,2) = 6929._R_P/15485._R_P
      bt%a(4,3) = -723._R_P/9272._R_P
      bt%a(4,4) = 9._R_P/40._R_P
      bt%b(1) = 4032._R_P/9943._R_P
      bt%b(2) = 6929._R_P/15485._R_P
      bt%b(3) = -723._R_P/9272._R_P
      bt%b(4) = 9._R_P/40._R_P
      bt%c(1) = 9._R_P/40._R_P
      bt%c(2) = 7._R_P/13._R_P
      bt%c(3) = 11._R_P/15._R_P
      bt%c(4) = 1._R_P
   case('kc-sdirk-43')
      ! C. A. Kennedy and M. H. Carpenter (2016), NASA/TM-2016-219173, Diagonally implicit Runge-Kutta methods for
      ! ordinary differential equations. A review, Sect. 7.1.3, array (253) and text (printed p. 94); no table number
      bt = zero_tableau(5_I4P, 4_I4P)
      allocate(bt%b_hat(5)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 3_I4P
      bt%a(1,1) = 1._R_P/4._R_P
      bt%a(2,1) = 13._R_P/20._R_P
      bt%a(2,2) = 1._R_P/4._R_P
      bt%a(3,1) = 580._R_P/1287._R_P
      bt%a(3,2) = -175._R_P/5148._R_P
      bt%a(3,3) = 1._R_P/4._R_P
      bt%a(4,1) = 12698._R_P/37375._R_P
      bt%a(4,2) = -201._R_P/2990._R_P
      bt%a(4,3) = 891._R_P/11500._R_P
      bt%a(4,4) = 1._R_P/4._R_P
      bt%a(5,1) = 944._R_P/1365._R_P
      bt%a(5,2) = -400._R_P/819._R_P
      bt%a(5,3) = 99._R_P/35._R_P
      bt%a(5,4) = -575._R_P/252._R_P
      bt%a(5,5) = 1._R_P/4._R_P
      bt%b(1) = 944._R_P/1365._R_P
      bt%b(2) = -400._R_P/819._R_P
      bt%b(3) = 99._R_P/35._R_P
      bt%b(4) = -575._R_P/252._R_P
      bt%b(5) = 1._R_P/4._R_P
      bt%b_hat(1) = 41911._R_P/60060._R_P
      bt%b_hat(2) = -83975._R_P/144144._R_P
      bt%b_hat(3) = 3393._R_P/1120._R_P
      bt%b_hat(4) = -27025._R_P/11088._R_P
      bt%b_hat(5) = 103._R_P/352._R_P
      bt%c(1) = 1._R_P/4._R_P
      bt%c(2) = 9._R_P/10._R_P
      bt%c(3) = 2._R_P/3._R_P
      bt%c(4) = 3._R_P/5._R_P
      bt%c(5) = 1._R_P
   case('kc-sdirk-5')
      ! C. A. Kennedy and M. H. Carpenter (2016), NASA/TM-2016-219173, Diagonally implicit Runge-Kutta methods for
      ! ordinary differential equations. A review, Table 24 (printed p. 98), Sect. 7.2.2
      bt = zero_tableau(5_I4P, 5_I4P)
      bt%a(1,1) = 0.2780538411364523249315861774762149845519_R_P
      bt%a(2,1) = 0.7448906921031462246201785392487677299078_R_P
      bt%a(2,2) = 0.2780538411364523249315861774762149845519_R_P
      bt%a(3,1) = 0.2300971136501112010713842586227636749874_R_P
      bt%a(3,2) = -0.0992582484354552328212948988430160358924_R_P
      bt%a(3,3) = 0.2780538411364523249315861774762149845519_R_P
      bt%a(4,1) = -0.04651313885964366091802257127401592046056_R_P
      bt%a(4,2) = 0.05068505794995823717202415907600836648625_R_P
      bt%a(4,3) = -0.1322257602267669011855877994874203059357_R_P
      bt%a(4,4) = 0.2780538411364523249315861774762149845519_R_P
      bt%a(5,1) = -0.5364095527479478296767026020825924638331_R_P
      bt%a(5,2) = -0.02984571738854395829631673077121438239449_R_P
      bt%a(5,3) = 0.4069663102499718419584022377318991460339_R_P
      bt%a(5,4) = 0.6031812776136152961514447451439750191397_R_P
      bt%a(5,5) = 0.2780538411364523249315861774762149845519_R_P
      bt%b(1) = -0.2074193570379447035310354023305203105059_R_P
      bt%b(2) = 0.07889125359362557709655513379338385223442_R_P
      bt%b(3) = 0.3314984524468864848662466936214121355454_R_P
      bt%b(4) = 0.4091074280639588555038804677341264382408_R_P
      bt%b(5) = 0.3879222229334737860643531196378635759802_R_P
      bt%c(1) = 0.2780538411364523249315861774762149845519_R_P
      bt%c(2) = 1.022944533239598549551764728438357667708_R_P
      bt%c(3) = 0.4088927063511082931816755526729250955945_R_P
      bt%c(4) = 3._R_P/20._R_P
      bt%c(5) = 0.7219461588635476750684138225237850154481_R_P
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
