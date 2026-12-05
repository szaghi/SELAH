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
   case('wso-1254')
      ! A. Biswas, D. I. Ketcheson, B. Seibold, D. Shirokoff (2023), Design of DIRK schemes with high weak stage
      ! order, Communications in Applied Mathematics and Computational Science; arXiv:2204.11264, App. A 'List of New
      ! DIRK Schemes', Table 3 (table:DIRK_schemes), middle tableau
      bt = zero_tableau(12_I4P, 5_I4P)
      bt%a(1,1) = 0.2345371908646273_R_P
      bt%a(2,1) = 0.6874344413888787_R_P
      bt%a(2,2) = 0.05515270980695153_R_P
      bt%a(3,1) = -0.1183552669539587_R_P
      bt%a(3,2) = 0.005463563002913454_R_P
      bt%a(3,3) = 0.145858445991828_R_P
      bt%a(4,1) = -0.1832235204042292_R_P
      bt%a(4,2) = 0.05269029412008775_R_P
      bt%a(4,3) = 0.8203685085133529_R_P
      bt%a(4,4) = 0.04812118949092085_R_P
      bt%a(5,1) = 0.099415720606594_R_P
      bt%a(5,2) = 0.004977904930055774_R_P
      bt%a(5,3) = 0.05414758174284321_R_P
      bt%a(5,4) = -0.001666571741820749_R_P
      bt%a(5,5) = 0.08078975617332473_R_P
      bt%a(6,1) = -0.9896614721582678_R_P
      bt%a(6,2) = 2.860682690577833_R_P
      bt%a(6,3) = -1.236119341063179_R_P
      bt%a(6,4) = 2.13021952335153_R_P
      bt%a(6,5) = -1.260655031676537_R_P
      bt%a(6,6) = 0.2457717913099987_R_P
      bt%a(7,1) = -0.05656238413439102_R_P
      bt%a(7,2) = 0.1661985685769353_R_P
      bt%a(7,3) = 0.6464600922362508_R_P
      bt%a(7,4) = 0.6608854962269927_R_P
      bt%a(7,5) = 0.3736054198873429_R_P
      bt%a(7,6) = 0.6294456964407685_R_P
      bt%a(7,7) = 0.5702752607818027_R_P
      bt%a(8,1) = 0.8048962104724392_R_P
      bt%a(8,2) = -0.062320349902491_R_P
      bt%a(8,3) = 0.5737234603323347_R_P
      bt%a(8,4) = -0.0961372351148997_R_P
      bt%a(8,5) = 0.5524106361737929_R_P
      bt%a(8,6) = 0.5961002486833255_R_P
      bt%a(8,7) = 0.1978411600659203_R_P
      bt%a(8,8) = 0.3156238724024008_R_P
      bt%a(9,1) = -0.16063817592163_R_P
      bt%a(9,2) = 0.6833397073337708_R_P
      bt%a(9,3) = 0.4734578665308685_R_P
      bt%a(9,4) = 0.8037708984872738_R_P
      bt%a(9,5) = -0.01094498069459834_R_P
      bt%a(9,6) = 0.6151263362711297_R_P
      bt%a(9,7) = 0.3908946848682723_R_P
      bt%a(9,8) = 0.08966103265353116_R_P
      bt%a(9,9) = 0.02973255537857041_R_P
      bt%a(10,1) = 0.7074283235644631_R_P
      bt%a(10,2) = 0.4392037300952482_R_P
      bt%a(10,3) = -0.03623592480237268_R_P
      bt%a(10,4) = 0.0007189990308645932_R_P
      bt%a(10,5) = 0.5820968279166545_R_P
      bt%a(10,6) = 0.3302003177175218_R_P
      bt%a(10,7) = -0.2394564021215881_R_P
      bt%a(10,8) = -0.007540283547997615_R_P
      bt%a(10,9) = 0.1702137469523672_R_P
      bt%a(10,10) = 0.6268780138721711_R_P
      bt%a(11,1) = 0.1361197981133694_R_P
      bt%a(11,2) = -0.7486549901902831_R_P
      bt%a(11,3) = 1.893908350024949_R_P
      bt%a(11,4) = 0.3940485196730028_R_P
      bt%a(11,5) = 0.06240233526545023_R_P
      bt%a(11,6) = 0.7511983862200027_R_P
      bt%a(11,7) = -0.5283465265730526_R_P
      bt%a(11,8) = -1.661625677872943_R_P
      bt%a(11,9) = 0.9998723833190827_R_P
      bt%a(11,10) = 1.377776742457387_R_P
      bt%a(11,11) = 0.890567640927748_R_P
      bt%a(12,1) = -0.7433675378768276_R_P
      bt%a(12,2) = 0.1490594423766965_R_P
      bt%a(12,3) = -0.02042884056742363_R_P
      bt%a(12,4) = 0.0008565329438087443_R_P
      bt%a(12,5) = 1.357261590983184_R_P
      bt%a(12,6) = 0.002067512027776675_R_P
      bt%a(12,7) = 0.09836884265759428_R_P
      bt%a(12,8) = -0.01357936974507222_R_P
      bt%a(12,9) = -0.054289921749963_R_P
      bt%a(12,10) = -0.03803299038293005_R_P
      bt%a(12,11) = -0.009150525836295019_R_P
      bt%a(12,12) = 0.2712352651694511_R_P
      bt%b(1) = -0.7433675378768276_R_P
      bt%b(2) = 0.1490594423766965_R_P
      bt%b(3) = -0.02042884056742363_R_P
      bt%b(4) = 0.0008565329438087443_R_P
      bt%b(5) = 1.357261590983184_R_P
      bt%b(6) = 0.002067512027776675_R_P
      bt%b(7) = 0.09836884265759428_R_P
      bt%b(8) = -0.01357936974507222_R_P
      bt%b(9) = -0.054289921749963_R_P
      bt%b(10) = -0.03803299038293005_R_P
      bt%b(11) = -0.009150525836295019_R_P
      bt%b(12) = 0.2712352651694511_R_P
      bt%c(1) = 0.2345371908646273_R_P
      bt%c(2) = 0.7425871511958302_R_P
      bt%c(3) = 0.03296674204078279_R_P
      bt%c(4) = 0.7379564717201322_R_P
      bt%c(5) = 0.237664391710997_R_P
      bt%c(6) = 1.750238160341377_R_P
      bt%c(7) = 2.990308150015702_R_P
      bt%c(8) = 2.882138003112822_R_P
      bt%c(9) = 2.914399924907188_R_P
      bt%c(10) = 2.573507348677332_R_P
      bt%c(11) = 3.567266961364713_R_P
      bt%c(12) = 1.0_R_P
   case('wso-1255')
      ! A. Biswas, D. I. Ketcheson, B. Seibold, D. Shirokoff (2023), Design of DIRK schemes with high weak stage
      ! order, Communications in Applied Mathematics and Computational Science; arXiv:2204.11264, App. A 'List of New
      ! DIRK Schemes', Table 3 (table:DIRK_schemes), right tableau
      bt = zero_tableau(12_I4P, 5_I4P)
      bt%a(1,1) = 0.04113473525867655_R_P
      bt%a(2,1) = 0.1603459327727949_R_P
      bt%a(2,2) = 0.06663913326722831_R_P
      bt%a(3,1) = -0.3424389044264752_R_P
      bt%a(3,2) = 0.8658006324816373_R_P
      bt%a(3,3) = 0.09893519116923277_R_P
      bt%a(4,1) = 9.437182028870806_R_P
      bt%a(4,2) = -10.8878335964235_R_P
      bt%a(4,3) = 2.644025436733866_R_P
      bt%a(4,4) = 0.1846155800500574_R_P
      bt%a(5,1) = -0.3425409029430815_R_P
      bt%a(5,2) = 0.5172239272544332_R_P
      bt%a(5,3) = 0.9163589909678043_R_P
      bt%a(5,4) = 0.05225142808845742_R_P
      bt%a(5,5) = 0.1165485436026433_R_P
      bt%a(6,1) = -2.09444117746036_R_P
      bt%a(6,2) = 2.577655753533404_R_P
      bt%a(6,3) = 0.5704405293326313_R_P
      bt%a(6,4) = 0.1213637180023516_R_P
      bt%a(6,5) = -0.4752289775376601_R_P
      bt%a(6,6) = 0.5285605969257756_R_P
      bt%a(7,1) = 0.339163178832048_R_P
      bt%a(7,2) = -0.2797427027028997_R_P
      bt%a(7,3) = 1.039483063369094_R_P
      bt%a(7,4) = 0.05978770926212172_R_P
      bt%a(7,5) = -0.213290032707038_R_P
      bt%a(7,6) = 0.08344318363436753_R_P
      bt%a(7,7) = 0.2410106515779412_R_P
      bt%a(8,1) = 5.904282488642163_R_P
      bt%a(8,2) = 3.171195765985073_R_P
      bt%a(8,3) = -12.36822836316587_R_P
      bt%a(8,4) = -0.4989519066913001_R_P
      bt%a(8,5) = 2.160529620826442_R_P
      bt%a(8,6) = 1.91610432202148_R_P
      bt%a(8,7) = 1.98805948629118_R_P
      bt%a(8,8) = 0.223209238692244_R_P
      bt%a(9,1) = 0.4616443509508975_R_P
      bt%a(9,2) = -0.1933433560549238_R_P
      bt%a(9,3) = -0.1212541486279519_R_P
      bt%a(9,4) = 0.06662362039716674_R_P
      bt%a(9,5) = 0.4254912950625259_R_P
      bt%a(9,6) = 0.7856131647013712_R_P
      bt%a(9,7) = 0.8369551389357689_R_P
      bt%a(9,8) = 0.1604780447895926_R_P
      bt%a(9,9) = 0.3616125951766939_R_P
      bt%a(10,1) = -0.7087669749878204_R_P
      bt%a(10,2) = 0.6466527094491541_R_P
      bt%a(10,3) = 0.4758821526542215_R_P
      bt%a(10,4) = -0.2570518451375722_R_P
      bt%a(10,5) = 1.123185062554392_R_P
      bt%a(10,6) = 0.554692161287529_R_P
      bt%a(10,7) = 0.319242433323705_R_P
      bt%a(10,8) = 0.3612077612576969_R_P
      bt%a(10,9) = 0.5866779836068974_R_P
      bt%a(10,10) = 0.2353799736246102_R_P
      bt%a(11,1) = 0.426416248485593_R_P
      bt%a(11,2) = 1.32281666347784_R_P
      bt%a(11,3) = 0.4245673729758231_R_P
      bt%a(11,4) = -2.5304027645277_R_P
      bt%a(11,5) = -0.07822016897497742_R_P
      bt%a(11,6) = 1.054463080605071_R_P
      bt%a(11,7) = 0.4645590541391895_R_P
      bt%a(11,8) = 1.145097379521439_R_P
      bt%a(11,9) = 0.4301337846893282_R_P
      bt%a(11,10) = 1.499513057076809_R_P
      bt%a(11,11) = 0.01447942640822165_R_P
      bt%a(12,1) = 0.01207394392845339_R_P
      bt%a(12,2) = 0.5187080074649261_R_P
      bt%a(12,3) = 0.1121304244847239_R_P
      bt%a(12,4) = -0.004959806334780896_R_P
      bt%a(12,5) = -1.345031364651444_R_P
      bt%a(12,6) = 0.3398828703760807_R_P
      bt%a(12,7) = 0.8159251531671077_R_P
      bt%a(12,8) = -0.002640104266439604_R_P
      bt%a(12,9) = 0.0143906090176352_R_P
      bt%a(12,10) = -0.006556567796749947_R_P
      bt%a(12,11) = 0.0006548135446843367_R_P
      bt%a(12,12) = 0.5454220210658036_R_P
      bt%b(1) = 0.01207394392845339_R_P
      bt%b(2) = 0.5187080074649261_R_P
      bt%b(3) = 0.1121304244847239_R_P
      bt%b(4) = -0.004959806334780896_R_P
      bt%b(5) = -1.345031364651444_R_P
      bt%b(6) = 0.3398828703760807_R_P
      bt%b(7) = 0.8159251531671077_R_P
      bt%b(8) = -0.002640104266439604_R_P
      bt%b(9) = 0.0143906090176352_R_P
      bt%b(10) = -0.006556567796749947_R_P
      bt%b(11) = 0.0006548135446843367_R_P
      bt%b(12) = 0.5454220210658036_R_P
      bt%c(1) = 0.04113473525867655_R_P
      bt%c(2) = 0.2269850660400232_R_P
      bt%c(3) = 0.6222969192243949_R_P
      bt%c(4) = 1.377989449231234_R_P
      bt%c(5) = 1.259841986970257_R_P
      bt%c(6) = 1.228350442796143_R_P
      bt%c(7) = 1.269855051265635_R_P
      bt%c(8) = 2.496200652601413_R_P
      bt%c(9) = 2.783820705331141_R_P
      bt%c(10) = 3.337101417632813_R_P
      bt%c(11) = 4.173423133876636_R_P
      bt%c(12) = 1.0_R_P
   case('wso-432')
      ! D. I. Ketcheson, B. Seibold, D. Shirokoff, D. Zhou (2020), DIRK schemes with high weak stage order, in:
      ! Spectral and High Order Methods for Partial Differential Equations ICOSAHOM 2018, Lecture Notes in
      ! Computational Science and Engineering, Springer; arXiv:1811.01285, Sec. 3 'DIRK Schemes With High Weak Stage
      ! Order', an order 3 scheme with WSO 2 (first display of Sec. 3)
      bt = zero_tableau(4_I4P, 3_I4P)
      bt%a(1,1) = 0.01900072889939498444967400181676853341491_R_P
      bt%a(2,1) = 0.4043460560138778104899588401016973823579_R_P
      bt%a(2,2) = 0.3843571751263719717546168705769480302778_R_P
      bt%a(3,1) = 0.06487908411787923551579095412774381868882_R_P
      bt%a(3,2) = -0.163896402945722378929935229422202239032_R_P
      bt%a(3,3) = 0.5154523122215534921617383928582569284317_R_P
      bt%a(4,1) = 0.02343549374079836729856687407116279082595_R_P
      bt%a(4,2) = -0.4120787788815019849918992102293478387377_R_P
      bt%a(4,3) = 0.966611612810930333907585281910658082654_R_P
      bt%a(4,4) = 0.4220316723297732837857470542475269652578_R_P
      bt%b(1) = 0.02343549374079836729856687407116279082595_R_P
      bt%b(2) = -0.4120787788815019849918992102293478387377_R_P
      bt%b(3) = 0.966611612810930333907585281910658082654_R_P
      bt%b(4) = 0.4220316723297732837857470542475269652578_R_P
      bt%c(1) = 0.01900072889939498444967400181676853341491_R_P
      bt%c(2) = 0.7887032311402497822445757106786454126357_R_P
      bt%c(3) = 0.4164349933937103487475941175637985080885_R_P
      bt%c(4) = 1.0_R_P
   case('wso-433')
      ! D. I. Ketcheson, B. Seibold, D. Shirokoff, D. Zhou (2020), DIRK schemes with high weak stage order, in:
      ! Spectral and High Order Methods for Partial Differential Equations ICOSAHOM 2018, Lecture Notes in
      ! Computational Science and Engineering, Springer; arXiv:1811.01285, Sec. 3 'DIRK Schemes With High Weak Stage
      ! Order', an order 3 scheme with WSO 3 (second display of Sec. 3)
      bt = zero_tableau(4_I4P, 3_I4P)
      bt%a(1,1) = 0.1375654355084855584703881925488091379998_R_P
      bt%a(2,1) = 0.5669512279317635555574227945578564838488_R_P
      bt%a(2,2) = 0.2348388878134163713426036623688885406162_R_P
      bt%a(3,1) = -1.083540728050555479009548741340255160397_R_P
      bt%a(3,2) = 2.966182238531291158498145210283283619326_R_P
      bt%a(3,3) = 0.4491552195123947445382120755469419545598_R_P
      bt%a(4,1) = 0.5976129150052533243147576268565882841575_R_P
      bt%a(4,2) = -0.4342099758391325339137260707148346676432_R_P
      bt%a(4,3) = -0.05305815322633137894224869960660275012346_R_P
      bt%a(4,4) = 0.8896552140602105885412171434648491336091_R_P
      bt%b(1) = 0.5976129150052533243147576268565882841575_R_P
      bt%b(2) = -0.4342099758391325339137260707148346676432_R_P
      bt%b(3) = -0.05305815322633137894224869960660275012346_R_P
      bt%b(4) = 0.8896552140602105885412171434648491336091_R_P
      bt%c(1) = 0.1375654355084855584703881925488091379998_R_P
      bt%c(2) = 0.8017901157451799269000264569267450244649_R_P
      bt%c(3) = 2.33179672999313042402680854448997041349_R_P
      bt%c(4) = 1.0_R_P
   case('wso-643')
      ! D. I. Ketcheson, B. Seibold, D. Shirokoff, D. Zhou (2020), DIRK schemes with high weak stage order, in:
      ! Spectral and High Order Methods for Partial Differential Equations ICOSAHOM 2018, Lecture Notes in
      ! Computational Science and Engineering, Springer; arXiv:1811.01285, Sec. 3 'DIRK Schemes With High Weak Stage
      ! Order', an order 4 scheme with WSO 3 (third display of Sec. 3, footnotesize)
      bt = zero_tableau(6_I4P, 4_I4P)
      bt%a(1,1) = 0.079672377876931_R_P
      bt%a(2,1) = 0.328355391763968_R_P
      bt%a(2,2) = 0.136009256546967_R_P
      bt%a(3,1) = -0.650772774016417_R_P
      bt%a(3,2) = 1.742859063495349_R_P
      bt%a(3,3) = 0.256472952467792_R_P
      bt%a(4,1) = -0.714580550967259_R_P
      bt%a(4,2) = 1.793745752775934_R_P
      bt%a(4,3) = -0.078254785672497_R_P
      bt%a(4,4) = 0.311753794172585_R_P
      bt%a(5,1) = -1.120092779092918_R_P
      bt%a(5,2) = 1.983452339867353_R_P
      bt%a(5,3) = 3.117393885836001_R_P
      bt%a(5,4) = -3.761930177913743_R_P
      bt%a(5,5) = 0.770646024799205_R_P
      bt%a(6,1) = 0.214823667785537_R_P
      bt%a(6,2) = 0.536367363903245_R_P
      bt%a(6,3) = 0.154488125726409_R_P
      bt%a(6,4) = -0.217748592703941_R_P
      bt%a(6,5) = 0.072226422925896_R_P
      bt%a(6,6) = 0.239843012362853_R_P
      bt%b(1) = 0.214823667785537_R_P
      bt%b(2) = 0.536367363903245_R_P
      bt%b(3) = 0.154488125726409_R_P
      bt%b(4) = -0.217748592703941_R_P
      bt%b(5) = 0.072226422925896_R_P
      bt%b(6) = 0.239843012362853_R_P
      bt%c(1) = 0.079672377876931_R_P
      bt%c(2) = 0.464364648310935_R_P
      bt%c(3) = 1.348559241946724_R_P
      bt%c(4) = 1.312664210308764_R_P
      bt%c(5) = 0.989469293495897_R_P
      bt%c(6) = 1._R_P
   case('wso-744')
      ! A. Biswas, D. I. Ketcheson, B. Seibold, D. Shirokoff (2023), Design of DIRK schemes with high weak stage
      ! order, Communications in Applied Mathematics and Computational Science; arXiv:2204.11264, App. A 'List of New
      ! DIRK Schemes', Table 3 (table:DIRK_schemes), left tableau
      bt = zero_tableau(7_I4P, 4_I4P)
      bt%a(1,1) = 0.1290066345260422_R_P
      bt%a(2,1) = 0.3315354455306989_R_P
      bt%a(2,2) = 0.1177478680001996_R_P
      bt%a(3,1) = -0.08009819642882672_R_P
      bt%a(3,2) = -0.002408450965101765_R_P
      bt%a(3,3) = 0.09242630648045402_R_P
      bt%a(4,1) = -1.730636616639455_R_P
      bt%a(4,2) = 1.513225984674677_R_P
      bt%a(4,3) = 1.221258626309848_R_P
      bt%a(4,4) = 0.2266279031096887_R_P
      bt%a(5,1) = 0.1475353790517696_R_P
      bt%a(5,2) = 0.3618481772236499_R_P
      bt%a(5,3) = -0.5603544220240282_R_P
      bt%a(5,4) = 2.455453653222619_R_P
      bt%a(5,5) = 0.5742190161395324_R_P
      bt%a(6,1) = 0.2099717815888321_R_P
      bt%a(6,2) = 0.7120237463672882_R_P
      bt%a(6,3) = -0.02012023940726332_R_P
      bt%a(6,4) = -0.01913828539529156_R_P
      bt%a(6,5) = -0.0055560445418103_R_P
      bt%a(6,6) = 0.3707277349712966_R_P
      bt%a(7,1) = 0.2387938238483883_R_P
      bt%a(7,2) = 0.4762495400483653_R_P
      bt%a(7,3) = 0.012339351512133_R_P
      bt%a(7,4) = 0.06011995982693821_R_P
      bt%a(7,5) = 6.553618225489034e-5_R_P
      bt%a(7,6) = -0.1270730910442124_R_P
      bt%a(7,7) = 0.3395048796261326_R_P
      bt%b(1) = 0.2387938238483883_R_P
      bt%b(2) = 0.4762495400483653_R_P
      bt%b(3) = 0.012339351512133_R_P
      bt%b(4) = 0.06011995982693821_R_P
      bt%b(5) = 6.553618225489034e-5_R_P
      bt%b(6) = -0.1270730910442124_R_P
      bt%b(7) = 0.3395048796261326_R_P
      bt%c(1) = 0.1290066345260422_R_P
      bt%c(2) = 0.4492833135308985_R_P
      bt%c(3) = 0.009919659086525534_R_P
      bt%c(4) = 1.230475897454758_R_P
      bt%c(5) = 2.978701803613543_R_P
      bt%c(6) = 1.247908693583052_R_P
      bt%c(7) = 1.0_R_P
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
