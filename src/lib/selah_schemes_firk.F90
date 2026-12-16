!< SELAH, L0: the fully implicit Runge–Kutta tableaux of issue #17 (generated: do not edit).
module selah_schemes_firk
!< SELAH, L0: the fully implicit Runge–Kutta tableaux of issue #17 (generated: do not edit).
!<
!< Written by `python3 -I notes/dirk-imex-check.py --module-firk > src/lib/selah_schemes_firk.F90` from the published
!< coefficients in `notes/methods/firk/<name>.json` (the four-stage tableaux of #19, which no source prints: A and b
!< built from the nodes by the family's defining conditions), after it has checked each tableau against every order
!< condition up to its order in 100-digit arithmetic (and its stage order, stiff accuracy, stiff limits and algebraic
!< stability against what its source states). Rationals whose numerator and denominator are exact in single precision
!< are typed p/q; every other coefficient as 40 significant digits, rounded once by the compiler. A is full: every stage
!< couples every other. The scheme names and FIRK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_firk`.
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
   case('gauss-4')
      ! Butcher, Implicit Runge-Kutta processes, Math. Comp. 18 (1964) 50-64
      bt = zero_tableau(4_I4P, 8_I4P)
      bt%a(1,1) = 0.08696371128436346434326598730549985180884_R_P
      bt%a(1,2) = -0.02660418008499879331338513047695310932617_R_P
      bt%a(1,3) = 0.01262746268940472451505688057461809356577_R_P
      bt%a(1,4) = -0.0035551496857956831569109818495695885963_R_P
      bt%a(2,1) = 0.1881181174998680716506855450871711600564_R_P
      bt%a(2,2) = 0.1630362887156365356567340126945001481912_R_P
      bt%a(2,3) = -0.02788042860247089522415110641899741073777_R_P
      bt%a(2,4) = 0.006735500594538155515398669085703758889893_R_P
      bt%a(3,1) = 0.1671919219741887731711333055252959447278_R_P
      bt%a(3,2) = 0.3539530060337439665376191318079977071201_R_P
      bt%a(3,3) = 0.1630362887156365356567340126945001481912_R_P
      bt%a(3,4) = -0.01419069493114114296415357047617145643876_R_P
      bt%a(4,1) = 0.177482572254522611843442956460569292214_R_P
      bt%a(4,2) = 0.3134451147418683467984111448143822028166_R_P
      bt%a(4,3) = 0.3526767575162718646268531558659534057085_R_P
      bt%a(4,4) = 0.08696371128436346434326598730549985180884_R_P
      bt%b(1) = 0.1739274225687269286865319746109997036177_R_P
      bt%b(2) = 0.3260725774312730713134680253890002963823_R_P
      bt%b(3) = 0.3260725774312730713134680253890002963823_R_P
      bt%b(4) = 0.1739274225687269286865319746109997036177_R_P
      bt%c(1) = 0.06943184420297371238802675555359524745214_R_P
      bt%c(2) = 0.3300094782075718675986671204483776563997_R_P
      bt%c(3) = 0.6699905217924281324013328795516223436003_R_P
      bt%c(4) = 0.9305681557970262876119732444464047525479_R_P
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
   case('lobatto-iiic-4')
      ! Chipman, A-stable Runge-Kutta processes, BIT 11 (1971) 384-388
      bt = zero_tableau(4_I4P, 6_I4P)
      bt%a(1,1) = 0.08333333333333333333333333333333333333333_R_P
      bt%a(1,2) = -0.1863389981249824747007644723942730196201_R_P
      bt%a(1,3) = 0.1863389981249824747007644723942730196201_R_P
      bt%a(1,4) = -0.08333333333333333333333333333333333333333_R_P
      bt%a(2,1) = 0.08333333333333333333333333333333333333333_R_P
      bt%a(2,2) = 0.25_R_P
      bt%a(2,3) = -0.09420793070830879791440359468531556080141_R_P
      bt%a(2,4) = 0.03726779962499649494015289447885460392401_R_P
      bt%a(3,1) = 0.08333333333333333333333333333333333333333_R_P
      bt%a(3,2) = 0.4275412640416421312477369280186488941347_R_P
      bt%a(3,3) = 0.25_R_P
      bt%a(3,4) = -0.03726779962499649494015289447885460392401_R_P
      bt%a(4,1) = 0.08333333333333333333333333333333333333333_R_P
      bt%a(4,2) = 0.4166666666666666666666666666666666666667_R_P
      bt%a(4,3) = 0.4166666666666666666666666666666666666667_R_P
      bt%a(4,4) = 0.08333333333333333333333333333333333333333_R_P
      bt%b(1) = 0.08333333333333333333333333333333333333333_R_P
      bt%b(2) = 0.4166666666666666666666666666666666666667_R_P
      bt%b(3) = 0.4166666666666666666666666666666666666667_R_P
      bt%b(4) = 0.08333333333333333333333333333333333333333_R_P
      bt%c(2) = 0.2763932022500210303590826331268723764559_R_P
      bt%c(3) = 0.7236067977499789696409173668731276235441_R_P
      bt%c(4) = 1._R_P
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
   case('radau-iia-4')
      ! Ehle, Research Report CSRR 2010, University of Waterloo (1969)
      bt = zero_tableau(4_I4P, 7_I4P)
      bt%a(1,1) = 0.1129994793231561859938500530113885006791_R_P
      bt%a(1,2) = -0.0403092207235222057355498883931598949343_R_P
      bt%a(1,3) = 0.02580237742033639103594009159581420862867_R_P
      bt%a(1,4) = -0.009904676507266423898694112444586617487772_R_P
      bt%a(2,1) = 0.2343839957474002565736616739674733665127_R_P
      bt%a(2,2) = 0.2068925739353589001046450988221595237882_R_P
      bt%a(2,3) = -0.04785712804854071885000849114278849491118_R_P
      bt%a(2,4) = 0.01604742280651627303662797042198549866226_R_P
      bt%a(3,1) = 0.216681784623250341844052497071844297893_R_P
      bt%a(3,2) = 0.4061232638673733112251985775422159337208_R_P
      bt%a(3,3) = 0.1890365181700563424729334195950234041041_R_P
      bt%a(3,4) = -0.02418210489983293951694260433308401236982_R_P
      bt%a(4,1) = 0.2204622111767683752754784720371859890529_R_P
      bt%a(4,2) = 0.3881934688431718807802323068900171791981_R_P
      bt%a(4,3) = 0.328844319980059743944289221072796831749_R_P
      bt%a(4,4) = 0.0625_R_P
      bt%b(1) = 0.2204622111767683752754784720371859890529_R_P
      bt%b(2) = 0.3881934688431718807802323068900171791981_R_P
      bt%b(3) = 0.328844319980059743944289221072796831749_R_P
      bt%b(4) = 0.0625_R_P
      bt%c(1) = 0.08858795951270394739554614376945619688573_R_P
      bt%c(2) = 0.4094668644407347108649262520688298940519_R_P
      bt%c(3) = 0.7876594617608470560252418898759996233481_R_P
      bt%c(4) = 1._R_P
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
