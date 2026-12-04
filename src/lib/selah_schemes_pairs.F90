!< SELAH, L0: the embedded explicit Runge–Kutta pairs of issue #11 (generated: do not edit).
module selah_schemes_pairs
!< SELAH, L0: the embedded explicit Runge–Kutta pairs of issue #11 (generated: do not edit).
!<
!< Written by `python3 -I notes/methods-check.py --module pairs > src/lib/selah_schemes_pairs.F90` from the published
!< coefficients in `notes/methods/<name>.json`, after it has checked each tableau against every order condition up to its
!< order in 100-digit arithmetic. Rationals whose numerator and denominator are exact in single precision are typed
!< p/q; every other coefficient as 40 significant digits, rounded once by the compiler. The scheme names, their
!< constants and RK_SCHEMES live in selah_schemes, whose `butcher` reaches `butcher_pairs` for these names.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: butcher_pairs

contains
   pure function butcher_pairs(scheme) result(bt)
   !< Butcher tableau of one of these schemes (0 stages if the name is not one of them).
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau.

   select case(trim(adjustl(scheme)))
   case('bs-32')
      ! P. Bogacki and L. F. Shampine (1989), Appl. Math. Lett. 2(4), 321-325, "A 3(2) pair of Runge-Kutta formulas"
      bt = zero_tableau(4_I4P, 3_I4P)
      allocate(bt%b_hat(4)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 2_I4P
      bt%a(2,1) = 1._R_P/2._R_P
      bt%a(3,2) = 3._R_P/4._R_P
      bt%a(4,1) = 2._R_P/9._R_P
      bt%a(4,2) = 1._R_P/3._R_P
      bt%a(4,3) = 4._R_P/9._R_P
      bt%b(1) = 2._R_P/9._R_P
      bt%b(2) = 1._R_P/3._R_P
      bt%b(3) = 4._R_P/9._R_P
      bt%b_hat(1) = 7._R_P/24._R_P
      bt%b_hat(2) = 1._R_P/4._R_P
      bt%b_hat(3) = 1._R_P/3._R_P
      bt%b_hat(4) = 1._R_P/8._R_P
      bt%c(2) = 1._R_P/2._R_P
      bt%c(3) = 3._R_P/4._R_P
      bt%c(4) = 1._R_P
   case('fehlberg-45')
      ! E. Fehlberg (1969), NASA TR R-315, "Low-order classical Runge-Kutta formulas with stepsize control and their
      ! application to some heat transfer problems"; Table III, RK4(5) formula 2 (also Computing 6 (1970) 61-71)
      bt = zero_tableau(6_I4P, 4_I4P)
      allocate(bt%b_hat(6)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 5_I4P
      bt%a(2,1) = 1._R_P/4._R_P
      bt%a(3,1) = 3._R_P/32._R_P
      bt%a(3,2) = 9._R_P/32._R_P
      bt%a(4,1) = 1932._R_P/2197._R_P
      bt%a(4,2) = -7200._R_P/2197._R_P
      bt%a(4,3) = 7296._R_P/2197._R_P
      bt%a(5,1) = 439._R_P/216._R_P
      bt%a(5,2) = -8._R_P
      bt%a(5,3) = 3680._R_P/513._R_P
      bt%a(5,4) = -845._R_P/4104._R_P
      bt%a(6,1) = -8._R_P/27._R_P
      bt%a(6,2) = 2._R_P
      bt%a(6,3) = -3544._R_P/2565._R_P
      bt%a(6,4) = 1859._R_P/4104._R_P
      bt%a(6,5) = -11._R_P/40._R_P
      bt%b(1) = 25._R_P/216._R_P
      bt%b(3) = 1408._R_P/2565._R_P
      bt%b(4) = 2197._R_P/4104._R_P
      bt%b(5) = -1._R_P/5._R_P
      bt%b_hat(1) = 16._R_P/135._R_P
      bt%b_hat(3) = 6656._R_P/12825._R_P
      bt%b_hat(4) = 28561._R_P/56430._R_P
      bt%b_hat(5) = -9._R_P/50._R_P
      bt%b_hat(6) = 2._R_P/55._R_P
      bt%c(2) = 1._R_P/4._R_P
      bt%c(3) = 3._R_P/8._R_P
      bt%c(4) = 12._R_P/13._R_P
      bt%c(5) = 1._R_P
      bt%c(6) = 1._R_P/2._R_P
   case('tsitouras-54')
      ! Ch. Tsitouras (2011), Comput. Math. Appl. 62, 770-775, "Runge-Kutta pairs of order 5(4) satisfying only the
      ! first column simplifying assumption"; Table 1
      bt = zero_tableau(7_I4P, 5_I4P)
      allocate(bt%b_hat(7)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 0.161_R_P
      bt%a(3,1) = -0.008480655492357_R_P
      bt%a(3,2) = 0.335480655492357_R_P
      bt%a(4,1) = 2.897153057105494_R_P
      bt%a(4,2) = -6.359448489975075_R_P
      bt%a(4,3) = 4.362295432869581_R_P
      bt%a(5,1) = 5.32586482843925895_R_P
      bt%a(5,2) = -11.74888356406283_R_P
      bt%a(5,3) = 7.495539342889836_R_P
      bt%a(5,4) = -0.09249506636175525_R_P
      bt%a(6,1) = 5.86145544294642038_R_P
      bt%a(6,2) = -12.92096931784711_R_P
      bt%a(6,3) = 8.159367898576159_R_P
      bt%a(6,4) = -0.071584973281401_R_P
      bt%a(6,5) = -0.02826905039406838_R_P
      bt%a(7,1) = 0.09646076681806523_R_P
      bt%a(7,2) = 0.01_R_P
      bt%a(7,3) = 0.4798896504144996_R_P
      bt%a(7,4) = 1.379008574103742_R_P
      bt%a(7,5) = -3.290069515436081_R_P
      bt%a(7,6) = 2.324710524099774_R_P
      bt%b(1) = 0.09646076681806523_R_P
      bt%b(2) = 0.01_R_P
      bt%b(3) = 0.4798896504144996_R_P
      bt%b(4) = 1.379008574103742_R_P
      bt%b(5) = -3.290069515436081_R_P
      bt%b(6) = 2.324710524099774_R_P
      bt%b_hat(1) = 0.09468075576583923_R_P
      bt%b_hat(2) = 0.009183565540343_R_P
      bt%b_hat(3) = 0.4877705284247616_R_P
      bt%b_hat(4) = 1.234297566930479_R_P
      bt%b_hat(5) = -2.707712349983526_R_P
      bt%b_hat(6) = 1.866628418170587_R_P
      bt%b_hat(7) = 1._R_P/66._R_P
      bt%c(2) = 0.161_R_P
      bt%c(3) = 0.327_R_P
      bt%c(4) = 0.9_R_P
      bt%c(5) = 0.9800255409045097_R_P
      bt%c(6) = 1._R_P
      bt%c(7) = 1._R_P
   case('stepanov-54')
      ! M. Stepanov (2022), Calcolo 59, article 41, "Embedded (4, 5) pairs of explicit 7-stage Runge-Kutta methods
      ! with FSAL property", doi 10.1007/s10092-022-00486-1; the type A-prime pair (table "method_similar_to_Tsit5",
      ! the close analogue of Tsitouras 2011)
      bt = zero_tableau(7_I4P, 5_I4P)
      allocate(bt%b_hat(7)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 1._R_P/5._R_P
      bt%a(3,1) = 21._R_P/338._R_P
      bt%a(3,2) = 441._R_P/1690._R_P
      bt%a(4,1) = 639._R_P/392._R_P
      bt%a(4,2) = -729._R_P/140._R_P
      bt%a(4,3) = 1755._R_P/392._R_P
      bt%a(5,1) = 4878991._R_P/1693440._R_P
      bt%a(5,2) = -16601._R_P/1792._R_P
      bt%a(5,3) = 210067._R_P/28224._R_P
      bt%a(5,4) = -1469._R_P/17280._R_P
      bt%a(6,1) = 13759919._R_P/4230954._R_P
      bt%a(6,2) = -2995._R_P/287._R_P
      bt%a(6,3) = 8.276621003582861064899854946415336165883_R_P
      bt%a(6,4) = -22._R_P/405._R_P
      bt%a(6,5) = -7040._R_P/180687._R_P
      bt%a(7,1) = 1441._R_P/14742._R_P
      bt%a(7,3) = 114244._R_P/234927._R_P
      bt%a(7,4) = 118._R_P/81._R_P
      bt%a(7,5) = -12800._R_P/4407._R_P
      bt%a(7,6) = 41._R_P/22._R_P
      bt%b(1) = 1441._R_P/14742._R_P
      bt%b(3) = 114244._R_P/234927._R_P
      bt%b(4) = 118._R_P/81._R_P
      bt%b(5) = -12800._R_P/4407._R_P
      bt%b(6) = 41._R_P/22._R_P
      bt%b_hat(1) = 1387._R_P/14742._R_P
      bt%b_hat(3) = 213109._R_P/427140._R_P
      bt%b_hat(4) = 482._R_P/405._R_P
      bt%b_hat(5) = -8960._R_P/4407._R_P
      bt%b_hat(6) = 5863._R_P/4792._R_P
      bt%b_hat(7) = 127._R_P/4792._R_P
      bt%c(2) = 1._R_P/5._R_P
      bt%c(3) = 21._R_P/65._R_P
      bt%c(4) = 9._R_P/10._R_P
      bt%c(5) = 39._R_P/40._R_P
      bt%c(6) = 1._R_P
      bt%c(7) = 1._R_P
   case('pp-54a')
      ! S. N. Papakostas and G. Papageorgiou (1996), Math. Comp. 65(215), 1165-1181, "A family of fifth-order
      ! Runge-Kutta pairs"; Table 2 (NEW5(4)F, exact rationals)
      bt = zero_tableau(7_I4P, 5_I4P)
      allocate(bt%b_hat(7)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 9._R_P/40._R_P
      bt%a(3,1) = 91._R_P/1024._R_P
      bt%a(3,2) = 245._R_P/1024._R_P
      bt%a(4,1) = 2512481._R_P/1928934._R_P
      bt%a(4,2) = -752845._R_P/137781._R_P
      bt%a(4,3) = 1641520._R_P/321489._R_P
      bt%a(5,1) = 1.756561128249600828140248916853751581546_R_P
      bt%a(5,2) = -7.388369255545498289782015640557660382007_R_P
      bt%a(5,3) = 6.654895311756380874350895384509910001917_R_P
      bt%a(5,4) = -0.03407619544949440172011767179501219046742_R_P
      bt%a(6,1) = 1.867391371289070719720172483734048710917_R_P
      bt%a(6,2) = -6511090._R_P/829521._R_P
      bt%a(6,3) = 7.021055571465151388368081542008375099861_R_P
      bt%a(6,4) = -0.02443803310825709008861957684286457383072_R_P
      bt%a(6,5) = -0.0147923135622010144361321385300809476691_R_P
      bt%a(7,1) = 47641._R_P/481950._R_P
      bt%a(7,3) = 0.4961917973887392312058746745097188382979_R_P
      bt%a(7,4) = 8673642._R_P/2202775._R_P
      bt%a(7,5) = -13.7396168475105185227366046436646521351_R_P
      bt%a(7,6) = 4389._R_P/430._R_P
      bt%b(1) = 47641._R_P/481950._R_P
      bt%b(3) = 0.4961917973887392312058746745097188382979_R_P
      bt%b(4) = 8673642._R_P/2202775._R_P
      bt%b(5) = -13.7396168475105185227366046436646521351_R_P
      bt%b(6) = 4389._R_P/430._R_P
      bt%b_hat(1) = 0.0903626160954977298268541467391688108247_R_P
      bt%b_hat(3) = 0.5251623133513461592104777228621016879425_R_P
      bt%b_hat(4) = 2.132512611620718060233519107651040593074_R_P
      bt%b_hat(5) = -5.612786110408850150902410699643641908839_R_P
      bt%b_hat(6) = 3133053._R_P/821300._R_P
      bt%b_hat(7) = 1._R_P/20._R_P
      bt%c(2) = 9._R_P/40._R_P
      bt%c(3) = 21._R_P/64._R_P
      bt%c(4) = 17._R_P/18._R_P
      bt%c(5) = 90._R_P/91._R_P
      bt%c(6) = 1._R_P
      bt%c(7) = 1._R_P
   case('pp-54b')
      ! S. N. Papakostas and G. Papageorgiou (1996), Math. Comp. 65(215), 1165-1181, "A family of fifth-order
      ! Runge-Kutta pairs"; pair NEW5(4): free parameters (c2, c3, c5, c6) = (33/133, 23/81, 77/94, 15/17) (Section 3
      ! and Table 1), b_hat_6 = 1/20 (Table 1 legend), coefficients by the Appendix algorithm, case (b)
      bt = zero_tableau(6_I4P, 5_I4P)
      allocate(bt%b_hat(6)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 33._R_P/133._R_P
      bt%a(3,1) = 52601._R_P/433026._R_P
      bt%a(3,2) = 70357._R_P/433026._R_P
      bt%a(4,1) = 0.08755404537218885025628934244851428300272_R_P
      bt%a(4,2) = -0.4209144233782919881461300018911336840808_R_P
      bt%a(4,3) = 0.8644322138099799907974803401723799483985_R_P
      bt%a(5,1) = 0.2166788125371324202549318481247943530806_R_P
      bt%a(5,2) = -0.1407050451127304560485280511671213040921_R_P
      bt%a(5,3) = 0.09819121728984186685387154155415767096765_R_P
      bt%a(5,4) = 0.6449839514559689348971714699988075779162_R_P
      bt%a(6,1) = 0.03061755351482328555091835661510727183513_R_P
      bt%a(6,2) = 0.2496526545601387864406731245320715086617_R_P
      bt%a(6,3) = 0.2813685450372411955851492663056777383449_R_P
      bt%a(6,4) = 0.05303439019382000041608762267017942968886_R_P
      bt%a(6,5) = 0.2676797978704473202424657475240228749987_R_P
      bt%b(1) = 0.09612351531976260674713380727523414633966_R_P
      bt%b(3) = 0.3530611876297698496888354859806281547554_R_P
      bt%b(4) = 0.2254248333461672319915503783238582070164_R_P
      bt%b(5) = 0.1119858611329152234013534083226749142441_R_P
      bt%b(6) = 0.2134046025713850881711269200976045776444_R_P
      bt%b_hat(1) = 0.07854840794399106936864848706486568016102_R_P
      bt%b_hat(3) = 0.4383002016940952696919935023917485072699_R_P
      bt%b_hat(4) = 0.08118923882325090020805739121277463689566_R_P
      bt%b_hat(5) = 0.3519621515386627607313006193306111756734_R_P
      bt%b_hat(6) = 1._R_P/20._R_P
      bt%c(2) = 33._R_P/133._R_P
      bt%c(3) = 23._R_P/81._R_P
      bt%c(4) = 1863._R_P/3508._R_P
      bt%c(5) = 77._R_P/94._R_P
      bt%c(6) = 15._R_P/17._R_P
   case('dopri-65')
      ! P. J. Prince and J. R. Dormand (1981), J. Comput. Appl. Math. 7(1), 67-75, "High order embedded Runge-Kutta
      ! formulae"; RK6(5)8M (Table 1)
      bt = zero_tableau(8_I4P, 6_I4P)
      allocate(bt%b_hat(8)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 5_I4P
      bt%a(2,1) = 1._R_P/10._R_P
      bt%a(3,1) = -2._R_P/81._R_P
      bt%a(3,2) = 20._R_P/81._R_P
      bt%a(4,1) = 615._R_P/1372._R_P
      bt%a(4,2) = -270._R_P/343._R_P
      bt%a(4,3) = 1053._R_P/1372._R_P
      bt%a(5,1) = 3243._R_P/5500._R_P
      bt%a(5,2) = -54._R_P/55._R_P
      bt%a(5,3) = 50949._R_P/71500._R_P
      bt%a(5,4) = 4998._R_P/17875._R_P
      bt%a(6,1) = -26492._R_P/37125._R_P
      bt%a(6,2) = 72._R_P/55._R_P
      bt%a(6,3) = 2808._R_P/23375._R_P
      bt%a(6,4) = -24206._R_P/37125._R_P
      bt%a(6,5) = 338._R_P/459._R_P
      bt%a(7,1) = 5561._R_P/2376._R_P
      bt%a(7,2) = -35._R_P/11._R_P
      bt%a(7,3) = -24117._R_P/31603._R_P
      bt%a(7,4) = 899983._R_P/200772._R_P
      bt%a(7,5) = -5225._R_P/1836._R_P
      bt%a(7,6) = 3925._R_P/4056._R_P
      bt%a(8,1) = 465467._R_P/266112._R_P
      bt%a(8,2) = -2945._R_P/1232._R_P
      bt%a(8,3) = -5610201._R_P/14158144._R_P
      bt%a(8,4) = 10513573._R_P/3212352._R_P
      bt%a(8,5) = -424325._R_P/205632._R_P
      bt%a(8,6) = 376225._R_P/454272._R_P
      bt%b(1) = 61._R_P/864._R_P
      bt%b(3) = 98415._R_P/321776._R_P
      bt%b(4) = 16807._R_P/146016._R_P
      bt%b(5) = 1375._R_P/7344._R_P
      bt%b(6) = 1375._R_P/5408._R_P
      bt%b(7) = -37._R_P/1120._R_P
      bt%b(8) = 1._R_P/10._R_P
      bt%b_hat(1) = 821._R_P/10800._R_P
      bt%b_hat(3) = 19683._R_P/71825._R_P
      bt%b_hat(4) = 175273._R_P/912600._R_P
      bt%b_hat(5) = 395._R_P/3672._R_P
      bt%b_hat(6) = 785._R_P/2704._R_P
      bt%b_hat(7) = 3._R_P/50._R_P
      bt%c(2) = 1._R_P/10._R_P
      bt%c(3) = 2._R_P/9._R_P
      bt%c(4) = 3._R_P/7._R_P
      bt%c(5) = 3._R_P/5._R_P
      bt%c(6) = 4._R_P/5._R_P
      bt%c(7) = 1._R_P
      bt%c(8) = 1._R_P
   case('tsit-pap-64')
      ! Ch. Tsitouras and S. N. Papakostas (1999), SIAM J. Sci. Comput. 20, 2067-2088, "Cheap error estimation for
      ! Runge-Kutta methods"; Table 2.3 (NEW6(4), exact rationals)
      bt = zero_tableau(7_I4P, 6_I4P)
      allocate(bt%b_hat(7)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 4_I4P
      bt%a(2,1) = 4._R_P/27._R_P
      bt%a(3,1) = 1._R_P/18._R_P
      bt%a(3,2) = 1._R_P/6._R_P
      bt%a(4,1) = 66._R_P/343._R_P
      bt%a(4,2) = -729._R_P/1372._R_P
      bt%a(4,3) = 1053._R_P/1372._R_P
      bt%a(5,1) = 13339._R_P/49152._R_P
      bt%a(5,2) = -4617._R_P/16384._R_P
      bt%a(5,3) = 5427._R_P/53248._R_P
      bt%a(5,4) = 95207._R_P/159744._R_P
      bt%a(6,1) = -6935._R_P/57122._R_P
      bt%a(6,2) = 23085._R_P/48334._R_P
      bt%a(6,3) = 0.1219229696847908092027120845773982527106_R_P
      bt%a(6,4) = 0.008207866862482693812853459055357230949943_R_P
      bt%a(6,5) = 0.2828926442959615505062426436283220823783_R_P
      bt%a(7,1) = 611._R_P/1891._R_P
      bt%a(7,2) = -4617._R_P/7564._R_P
      bt%a(7,3) = 6041007._R_P/13176488._R_P
      bt%a(7,4) = 0.5750574080671156627813327866092292633564_R_P
      bt%a(7,5) = -0.5737923452226768178174562584598949169123_R_P
      bt%a(7,6) = 6597591._R_P/7972456._R_P
      bt%b(1) = 131._R_P/1800._R_P
      bt%b(3) = 1121931._R_P/3902080._R_P
      bt%b(4) = 319333._R_P/1682928._R_P
      bt%b(5) = 262144._R_P/2477325._R_P
      bt%b(6) = 4084223._R_P/15177600._R_P
      bt%b(7) = 1891._R_P/25200._R_P
      bt%b_hat(1) = 0.1032266604751811852403568379899740846486_R_P
      bt%b_hat(3) = 0.1561154205613407102547653774224606906894_R_P
      bt%b_hat(4) = 0.3863491885106390780272091778377779664801_R_P
      bt%b_hat(5) = -0.1207309520868435132048710757898952815007_R_P
      bt%b_hat(6) = 2._R_P/5._R_P
      bt%b_hat(7) = 1891._R_P/25200._R_P
      bt%c(2) = 4._R_P/27._R_P
      bt%c(3) = 2._R_P/9._R_P
      bt%c(4) = 3._R_P/7._R_P
      bt%c(5) = 11._R_P/16._R_P
      bt%c(6) = 10._R_P/13._R_P
      bt%c(7) = 1._R_P
   case('verner-65a')
      ! J. H. Verner (1978), SIAM J. Numer. Anal. 15(4), 772-790, "Explicit Runge-Kutta methods with estimates of the
      ! local truncation error"; the 8-stage 6(5) pair implemented in DVERK (T. E. Hull, W. H. Enright, K. R. Jackson,
      ! Univ. Toronto TR 100, 1976)
      bt = zero_tableau(8_I4P, 6_I4P)
      allocate(bt%b_hat(8)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 5_I4P
      bt%a(2,1) = 1._R_P/6._R_P
      bt%a(3,1) = 4._R_P/75._R_P
      bt%a(3,2) = 16._R_P/75._R_P
      bt%a(4,1) = 5._R_P/6._R_P
      bt%a(4,2) = -8._R_P/3._R_P
      bt%a(4,3) = 5._R_P/2._R_P
      bt%a(5,1) = -165._R_P/64._R_P
      bt%a(5,2) = 55._R_P/6._R_P
      bt%a(5,3) = -425._R_P/64._R_P
      bt%a(5,4) = 85._R_P/96._R_P
      bt%a(6,1) = 12._R_P/5._R_P
      bt%a(6,2) = -8._R_P
      bt%a(6,3) = 4015._R_P/612._R_P
      bt%a(6,4) = -11._R_P/36._R_P
      bt%a(6,5) = 88._R_P/255._R_P
      bt%a(7,1) = -8263._R_P/15000._R_P
      bt%a(7,2) = 124._R_P/75._R_P
      bt%a(7,3) = -643._R_P/680._R_P
      bt%a(7,4) = -81._R_P/250._R_P
      bt%a(7,5) = 2484._R_P/10625._R_P
      bt%a(8,1) = 3501._R_P/1720._R_P
      bt%a(8,2) = -300._R_P/43._R_P
      bt%a(8,3) = 297275._R_P/52632._R_P
      bt%a(8,4) = -319._R_P/2322._R_P
      bt%a(8,5) = 24068._R_P/84065._R_P
      bt%a(8,7) = 3850._R_P/26703._R_P
      bt%b(1) = 3._R_P/40._R_P
      bt%b(3) = 875._R_P/2244._R_P
      bt%b(4) = 23._R_P/72._R_P
      bt%b(5) = 264._R_P/1955._R_P
      bt%b(7) = 125._R_P/11592._R_P
      bt%b(8) = 43._R_P/616._R_P
      bt%b_hat(1) = 13._R_P/160._R_P
      bt%b_hat(3) = 2375._R_P/5984._R_P
      bt%b_hat(4) = 5._R_P/16._R_P
      bt%b_hat(5) = 12._R_P/85._R_P
      bt%b_hat(6) = 3._R_P/44._R_P
      bt%c(2) = 1._R_P/6._R_P
      bt%c(3) = 4._R_P/15._R_P
      bt%c(4) = 2._R_P/3._R_P
      bt%c(5) = 5._R_P/6._R_P
      bt%c(6) = 1._R_P
      bt%c(7) = 1._R_P/15._R_P
      bt%c(8) = 1._R_P
   case('verner-65r')
      ! J. H. Verner (2010), Numer. Algorithms 53, 383-396, Numerically optimal Runge-Kutta pairs with interpolants;
      ! the robust 9-stage 6(5) pair (IIIXb)
      bt = zero_tableau(9_I4P, 6_I4P)
      allocate(bt%b_hat(9)) ; bt%b_hat = 0._R_P
      bt%embedded_order = 5_I4P
      bt%a(2,1) = 9._R_P/50._R_P
      bt%a(3,1) = 29._R_P/324._R_P
      bt%a(3,2) = 25._R_P/324._R_P
      bt%a(4,1) = 1._R_P/16._R_P
      bt%a(4,3) = 3._R_P/16._R_P
      bt%a(5,1) = 79129._R_P/250000._R_P
      bt%a(5,3) = -261237._R_P/250000._R_P
      bt%a(5,4) = 19663._R_P/15625._R_P
      bt%a(6,1) = 1336883._R_P/4909125._R_P
      bt%a(6,3) = -25476._R_P/30875._R_P
      bt%a(6,4) = 194159._R_P/185250._R_P
      bt%a(6,5) = 8225._R_P/78546._R_P
      bt%a(7,1) = -2459386._R_P/14727375._R_P
      bt%a(7,3) = 19504._R_P/30875._R_P
      bt%a(7,4) = 2377474._R_P/13615875._R_P
      bt%a(7,5) = -6157250._R_P/5773131._R_P
      bt%a(7,6) = 902._R_P/735._R_P
      bt%a(8,1) = 2699._R_P/7410._R_P
      bt%a(8,3) = -252._R_P/1235._R_P
      bt%a(8,4) = -1393253._R_P/3993990._R_P
      bt%a(8,5) = 236875._R_P/72618._R_P
      bt%a(8,6) = -135._R_P/49._R_P
      bt%a(8,7) = 15._R_P/22._R_P
      bt%a(9,1) = 11._R_P/144._R_P
      bt%a(9,4) = 256._R_P/693._R_P
      bt%a(9,6) = 125._R_P/504._R_P
      bt%a(9,7) = 125._R_P/528._R_P
      bt%a(9,8) = 5._R_P/72._R_P
      bt%b(1) = 11._R_P/144._R_P
      bt%b(4) = 256._R_P/693._R_P
      bt%b(6) = 125._R_P/504._R_P
      bt%b(7) = 125._R_P/528._R_P
      bt%b(8) = 5._R_P/72._R_P
      bt%b_hat(1) = 28._R_P/477._R_P
      bt%b_hat(4) = 212._R_P/441._R_P
      bt%b_hat(5) = -312500._R_P/366177._R_P
      bt%b_hat(6) = 2125._R_P/1764._R_P
      bt%b_hat(8) = -2105._R_P/35532._R_P
      bt%b_hat(9) = 2995._R_P/17766._R_P
      bt%c(2) = 9._R_P/50._R_P
      bt%c(3) = 1._R_P/6._R_P
      bt%c(4) = 1._R_P/4._R_P
      bt%c(5) = 53._R_P/100._R_P
      bt%c(6) = 3._R_P/5._R_P
      bt%c(7) = 4._R_P/5._R_P
      bt%c(8) = 1._R_P
      bt%c(9) = 1._R_P
   endselect
   endfunction butcher_pairs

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
endmodule selah_schemes_pairs
