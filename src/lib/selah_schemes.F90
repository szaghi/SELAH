!< SELAH, L0: the Runge–Kutta scheme catalogue.
module selah_schemes
!< SELAH, L0: the Runge–Kutta scheme catalogue.
!<
!< Each scheme is stored in the form its source publishes, and its other forms are derived from that one:
!<
!<| Scheme | Stages | Order | SSP coefficient | Primary form | Other forms | Source |
!<|--------|--------|-------|-----------------|--------------|-------------|--------|
!<| `euler`   | 1  | 1 | 1     | Butcher | Shu–Osher, two-register | — |
!<| `ssp-22`  | 2  | 2 | 1     | Butcher | Shu–Osher, two-register | Shu & Osher (1988) |
!<| `ssp-33`  | 3  | 3 | 1     | Butcher | Shu–Osher, two-register | Shu & Osher (1988) |
!<| `ssp-54`  | 5  | 4 | 1.508 | Shu–Osher | Butcher | Spiteri & Ruuth (2002), digits of Isherwood, Grant & Gottlieb (2018) |
!<| `ssp-104` | 10 | 4 | 6     | Shu–Osher | Butcher | Ketcheson (2008) |
!<| `rk4`     | 4  | 4 | 0     | Butcher | — | Kutta (1901) |
!<| `lsrk-33` | 3  | 3 | 0     | Williamson 2N | Butcher | Williamson (1980) |
!<| `lsrk-54` | 5  | 4 | 0     | Williamson 2N | Butcher | Carpenter & Kennedy (1994) |
!<| `lsrk-64` | 6  | 4 | 0     | Williamson 2N | Butcher | Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 6 |
!<| `lsrk-74` | 7  | 4 | 0     | Williamson 2N | Butcher | Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 7 |
!<| `lsrk-124`| 12 | 4 | 0     | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
!<| `lsrk-134`| 13 | 4 | 0     | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
!<| `lsrk-144`| 14 | 4 | 0     | Williamson 2N | Butcher | Niegemann, Diehl & Busch (2012) |
!<
!< The SSP coefficient is computed from the Shu–Osher form (`ssp_coefficient`), never typed in. The Butcher literals
!< of `euler`, `ssp-22` and `ssp-33` and the Shu–Osher digits of `ssp-54` are written as in ADAM's `ssp_tableau`, so
!< the two give the same tableaux bitwise. An unknown name returns a form of 0 stages.
!<
!< The five 2N schemes of 6 to 14 stages are FOODIE's (issue #10): their stability regions are optimised, and their
!< coefficients come from notes/foodie-port-check.py, which refines the Niegemann–Diehl–Busch doubles to meet the order
!< conditions to 60 digits (each moved by less than 1e-16) and checks every set against the next order.
use penf, only : I4P
use selah_kind_parameters, only : R_P, SCHEME_NAME_LEN
use selah_tableaux
implicit none
private
public :: SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33, SCHEME_SSP_54, SCHEME_SSP_104
public :: SCHEME_RK4, SCHEME_LSRK_33, SCHEME_LSRK_54
public :: SCHEME_LSRK_64, SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144
public :: RK_SCHEMES
public :: butcher
public :: shu_osher
public :: shu_osher_2r
public :: williamson_2n

character(*), parameter :: SCHEME_EULER   = 'euler'   !< Forward Euler.
character(*), parameter :: SCHEME_SSP_22  = 'ssp-22'  !< SSP, 2 stages, order 2 (Heun).
character(*), parameter :: SCHEME_SSP_33  = 'ssp-33'  !< SSP, 3 stages, order 3.
character(*), parameter :: SCHEME_SSP_54  = 'ssp-54'  !< SSP, 5 stages, order 4.
character(*), parameter :: SCHEME_SSP_104 = 'ssp-104' !< SSP, 10 stages, order 4, low storage.
character(*), parameter :: SCHEME_RK4     = 'rk4'     !< Classic 4-stage, order 4.
character(*), parameter :: SCHEME_LSRK_33 = 'lsrk-33' !< Williamson 2N, 3 stages, order 3.
character(*), parameter :: SCHEME_LSRK_54 = 'lsrk-54' !< Carpenter–Kennedy 2N, 5 stages, order 4.
character(*), parameter :: SCHEME_LSRK_64  = 'lsrk-64'  !< HALE-RK 2N, 6 stages, order 4.
character(*), parameter :: SCHEME_LSRK_74  = 'lsrk-74'  !< HALE-RK 2N, 7 stages, order 4.
character(*), parameter :: SCHEME_LSRK_124 = 'lsrk-124' !< Niegemann–Diehl–Busch 2N, 12 stages, order 4.
character(*), parameter :: SCHEME_LSRK_134 = 'lsrk-134' !< Niegemann–Diehl–Busch 2N, 13 stages, order 4.
character(*), parameter :: SCHEME_LSRK_144 = 'lsrk-144' !< Niegemann–Diehl–Busch 2N, 14 stages, order 4.
character(SCHEME_NAME_LEN), parameter :: RK_SCHEMES(13) = [character(SCHEME_NAME_LEN) :: SCHEME_EULER, SCHEME_SSP_22, &
                                                           SCHEME_SSP_33, SCHEME_SSP_54, SCHEME_SSP_104, SCHEME_RK4, &
                                                           SCHEME_LSRK_33, SCHEME_LSRK_54, SCHEME_LSRK_64, &
                                                           SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, &
                                                           SCHEME_LSRK_144] !< Every RK scheme.
integer, parameter :: NAME_LEN_CHECK = 1/merge(1, 0, maxval([len(SCHEME_EULER), len(SCHEME_SSP_22), &
                                                             len(SCHEME_SSP_33), len(SCHEME_SSP_54), &
                                                             len(SCHEME_SSP_104), len(SCHEME_RK4), &
                                                             len(SCHEME_LSRK_33), len(SCHEME_LSRK_54), &
                                                             len(SCHEME_LSRK_64), len(SCHEME_LSRK_74), &
                                                             len(SCHEME_LSRK_124), len(SCHEME_LSRK_134), &
                                                             len(SCHEME_LSRK_144)]) < SCHEME_NAME_LEN)
                                                             !< Stops the build if a name does not fit the lists.

contains
   pure function butcher(scheme) result(bt)
   !< Butcher tableau of a scheme.
   character(*), intent(in) :: scheme !< Scheme name.
   type(butcher_tableau)    :: bt     !< Tableau (0 stages if the name is unknown).

   select case(trim(adjustl(scheme)))
   case(SCHEME_EULER)
      bt = zero_tableau(1_I4P, 1_I4P)
      bt%b(1) = 1._R_P
      bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
   case(SCHEME_SSP_22)
      bt = zero_tableau(2_I4P, 2_I4P)
      bt%b(1) = 0.5_R_P
      bt%b(2) = 0.5_R_P
      bt%a(2,1) = 1._R_P
      bt%c(2) = 1._R_P
      bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
   case(SCHEME_SSP_33)
      bt = zero_tableau(3_I4P, 3_I4P)
      bt%b(1) = 1._R_P/6._R_P
      bt%b(2) = 1._R_P/6._R_P
      bt%b(3) = 2._R_P/3._R_P
      bt%a(2,1) = 1._R_P
      bt%a(3,1) = 0.25_R_P ; bt%a(3,2) = 0.25_R_P
      bt%c(2) = 1._R_P
      bt%c(3) = 0.5_R_P
      bt%ssp_coefficient = ssp_coefficient(shu_osher(scheme))
   case(SCHEME_SSP_54, SCHEME_SSP_104)
      bt = butcher_from_shu_osher(shu_osher(scheme), order=4_I4P)
   case(SCHEME_RK4)
      bt = zero_tableau(4_I4P, 4_I4P)
      bt%a(2,1) = 0.5_R_P
      bt%a(3,2) = 0.5_R_P
      bt%a(4,3) = 1._R_P
      bt%b = [1._R_P/6._R_P, 1._R_P/3._R_P, 1._R_P/3._R_P, 1._R_P/6._R_P]
      bt%c = [0._R_P, 0.5_R_P, 0.5_R_P, 1._R_P]
   case(SCHEME_LSRK_33)
      bt = butcher_from_williamson_2n(williamson_2n(scheme), order=3_I4P)
   case(SCHEME_LSRK_54, SCHEME_LSRK_64, SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144)
      bt = butcher_from_williamson_2n(williamson_2n(scheme), order=4_I4P)
   endselect
   endfunction butcher

   pure function shu_osher(scheme) result(so)
   !< Shu–Osher form of an SSP scheme (euler, ssp-22, ssp-33, ssp-54, ssp-104).
   character(*), intent(in) :: scheme !< Scheme name.
   type(shu_osher_form)     :: so     !< Shu–Osher form (0 stages if the scheme has none).
   integer(I4P)             :: i      !< Counter.

   select case(trim(adjustl(scheme)))
   case(SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33)
      so = shu_osher_from_2r(shu_osher_2r(scheme))
   case(SCHEME_SSP_54)
      ! Spiteri & Ruuth (2002, SIAM J. Numer. Anal. 40, 469), SSP coefficient 1.508; the 15 digits printed by
      ! Isherwood, Grant & Gottlieb (2018, arXiv:1810.04800, section 4), as in ADAM's ssp_tableau. Every coefficient is
      ! non-negative and each row of alpha sums to 1.
      so = zero_shu_osher(5_I4P)
      so%alpha(2,1) = 1._R_P
      so%beta(2,1) = 0.391752226571890_R_P
      so%alpha(3,1) = 0.444370493651235_R_P ; so%alpha(3,2) = 0.555629506348765_R_P
      so%beta(3,2) = 0.368410593050371_R_P
      so%alpha(4,1) = 0.620101851488403_R_P ; so%alpha(4,3) = 0.379898148511597_R_P
      so%beta(4,3) = 0.251891774271694_R_P
      so%alpha(5,1) = 0.178079954393132_R_P ; so%alpha(5,4) = 0.821920045606868_R_P
      so%beta(5,4) = 0.544974750228521_R_P
      so%alpha(6,3) = 0.517231671970585_R_P ; so%alpha(6,4) = 0.096059710526147_R_P
      so%alpha(6,5) = 0.386708617503268_R_P
      so%beta(6,4) = 0.063692468666290_R_P ; so%beta(6,5) = 0.226007483236906_R_P
   case(SCHEME_SSP_104)
      ! Ketcheson (2008, SIAM J. Sci. Comput. 30, 2113), SSPRK(10,4), SSP coefficient 6. Its low-storage recipe, with
      ! u^n = Y1: five forward-Euler steps of dt/6; q2 = (u^n + 9 q1)/25 and q1 = 15 q2 - 5 q1; four more Euler steps;
      ! u^{n+1} = q2 + 3/5 q1 + dt/10 F(q1). Written as Shu–Osher stages, the stage after the fifth Euler step is
      ! Y6 = 3/5 Y1 + 2/5 Y5 + dt/15 F(Y5) and u^{n+1} = Y11 = 1/25 Y1 + 9/25 Y5 + 3/5 Y10 + dt (3/50 F(Y5) + 1/10 F(Y10)).
      so = zero_shu_osher(10_I4P)
      do i=2, 5
         so%alpha(i,i-1) = 1._R_P
         so%beta(i,i-1) = 1._R_P/6._R_P
      enddo
      so%alpha(6,1) = 3._R_P/5._R_P ; so%alpha(6,5) = 2._R_P/5._R_P
      so%beta(6,5) = 1._R_P/15._R_P
      do i=7, 10
         so%alpha(i,i-1) = 1._R_P
         so%beta(i,i-1) = 1._R_P/6._R_P
      enddo
      so%alpha(11,1) = 1._R_P/25._R_P ; so%alpha(11,5) = 9._R_P/25._R_P ; so%alpha(11,10) = 3._R_P/5._R_P
      so%beta(11,5) = 3._R_P/50._R_P ; so%beta(11,10) = 1._R_P/10._R_P
   endselect
   endfunction shu_osher

   pure function shu_osher_2r(scheme) result(r)
   !< Two-register Shu–Osher form (euler, ssp-22, ssp-33): ADAM's `runge-kutta-1/2/3` ark, brk, crk.
   character(*), intent(in) :: scheme !< Scheme name.
   type(shu_osher_2r_form)  :: r      !< Two-register form (0 stages if the scheme has none).

   select case(trim(adjustl(scheme)))
   case(SCHEME_EULER)
      r = shu_osher_2r_form(stages=1_I4P, a=[1._R_P], b=[0._R_P], c=[1._R_P])
   case(SCHEME_SSP_22)
      r = shu_osher_2r_form(stages=2_I4P, a=[1._R_P, 0.5_R_P], b=[0._R_P, 0.5_R_P], c=[1._R_P, 0.5_R_P])
   case(SCHEME_SSP_33)
      r = shu_osher_2r_form(stages=3_I4P, a=[1._R_P, 0.75_R_P, 1._R_P/3._R_P], b=[0._R_P, 0.25_R_P, 2._R_P/3._R_P], &
                            c=[1._R_P, 0.25_R_P, 2._R_P/3._R_P])
   endselect
   endfunction shu_osher_2r

   pure function williamson_2n(scheme) result(w)
   !< Williamson 2N form (lsrk-33, lsrk-54, lsrk-64, lsrk-74, lsrk-124, lsrk-134, lsrk-144).
   character(*), intent(in) :: scheme !< Scheme name.
   type(williamson_2n_form) :: w      !< 2N form (0 stages if the scheme has none).

   select case(trim(adjustl(scheme)))
   case(SCHEME_LSRK_33)
      ! Williamson (1980, J. Comput. Phys. 35, 48)
      w = williamson_2n_form(stages=3_I4P, a=[0._R_P, -5._R_P/9._R_P, -153._R_P/128._R_P], &
                             b=[1._R_P/3._R_P, 15._R_P/16._R_P, 8._R_P/15._R_P])
   case(SCHEME_LSRK_54)
      ! Carpenter & Kennedy (1994, NASA TM-109112), the five-stage fourth-order 2N scheme (solution 3)
      w = williamson_2n_form(stages=5_I4P,                                                                     &
                             a=[0._R_P,                                       -567301805773._R_P/1357537059087._R_P, &
                                -2404267990393._R_P/2016746695238._R_P,      -3550918686646._R_P/2091501179385._R_P, &
                                -1275806237668._R_P/842570457699._R_P],                                      &
                             b=[1432997174477._R_P/9575080441755._R_P,       5161836677717._R_P/13612068292357._R_P, &
                                1720146321549._R_P/2090206949498._R_P,       3134564353537._R_P/4481467310338._R_P,  &
                                2277821191437._R_P/14882151754819._R_P])
   case(SCHEME_LSRK_64)
      ! Allampalli, Hixon, Nallasamy & Sawyer (2009, J. Comput. Phys. 228, 3837), HALE-RK 6: the published 12 digits
      ! refined by FOODIE to meet the order-4 conditions exactly (notes/foodie-port-check.txt)
      w = williamson_2n_form(stages=6_I4P, &
                             a=[0._R_P, &
                                -0.691750960670129380621710005102948835_R_P, &
                                -1.72712740521097955580482282874732599_R_P, &
                                -0.694890150986328367690385735277670688_R_P, &
                                -1.03994275619665098271443911787421138_R_P, &
                                -1.53197744761113997033324585478248351_R_P], &
                             b=[0.122000000000000000000000000000000000_R_P, &
                                0.477263056357729117232129222677095734_R_P, &
                                0.381941220319650432858898612142976167_R_P, &
                                0.447757195744362611755353063823587292_R_P, &
                                0.498614246821663195298212316422333102_R_P, &
                                0.186648570846205665540822539444519653_R_P])
   case(SCHEME_LSRK_74)
      ! Allampalli, Hixon, Nallasamy & Sawyer (2009), HALE-RK 7: the published digits refined by FOODIE
      w = williamson_2n_form(stages=7_I4P, &
                             a=[0._R_P, &
                                -0.647900745934023517810188388019123048_R_P, &
                                -2.70476086320398741600520611265299329_R_P, &
                                -0.460080550117981102899097189547247350_R_P, &
                                -0.500581787785235808293235053129087308_R_P, &
                                -1.90653225591303735717740976496379421_R_P, &
                                -1.45000000000000000000000000000000000_R_P], &
                             b=[0.117322146869265279599929181687546365_R_P, &
                                0.503270262127331765852060010778248143_R_P, &
                                0.233663281658049858437220194247642509_R_P, &
                                0.283419634624866221138974675697912082_R_P, &
                                0.540367414022780771920442359368406553_R_P, &
                                0.371499414620238482317395112252704138_R_P, &
                                0.136670099385240850505093243661877713_R_P])
   case(SCHEME_LSRK_124)
      ! Niegemann, Diehl & Busch (2012, J. Comput. Phys. 231, 364), RK(12,4): the published doubles refined by
      ! a minimum-norm Newton projection onto the order-4 conditions, each moved by < 1e-16 (notes/foodie-port-check.txt)
      w = williamson_2n_form(stages=12_I4P, &
                             a=[0._R_P, &
                                -0.0923311242368072326627481331251896518_R_P, &
                                -0.944105658115881869081672456844531188_R_P, &
                                -4.32712732475763940169245623645532343_R_P, &
                                -2.15577713290260719766361785831412985_R_P, &
                                -0.977072719018906200307502674280964255_R_P, &
                                -0.758183534257113871225462559032152232_R_P, &
                                -1.79775254708254990784620255726969277_R_P, &
                                -2.69156679727007699891810621423092589_R_P, &
                                -4.64667989602681430015140448502012436_R_P, &
                                -0.15396137838251887286053422649561623_R_P, &
                                -0.594329390183061587779600925905478794_R_P], &
                             b=[0.0650008435125904230721062096489119417_R_P, &
                                0.0161459902249841813886959708064919684_R_P, &
                                0.575862717835815895596829626619628217_R_P, &
                                0.164975884836167091194258644369638466_R_P, &
                                0.393461949424818202591390370586349621_R_P, &
                                0.044350964160271941072535185563853385_R_P, &
                                0.207450426840877788769065965056943521_R_P, &
                                0.691424743301510186715318366465268437_R_P, &
                                0.376664688345044881940067208608062147_R_P, &
                                0.0757190350155483364325920209681764338_R_P, &
                                0.202786203105408828536830734570779038_R_P, &
                                0.216702936563184181632195505060429043_R_P])
   case(SCHEME_LSRK_134)
      ! Niegemann, Diehl & Busch (2012), RK(13,4): refined as lsrk-124
      w = williamson_2n_form(stages=13_I4P, &
                             a=[0._R_P, &
                                -0.616017865017056493590889979607424548_R_P, &
                                -0.444948706077411804090758444435800171_R_P, &
                                -1.09520333452761778989791178645668932_R_P, &
                                -1.22560307859591869933772272522749766_R_P, &
                                -0.274018222233280498199820217377972012_R_P, &
                                -0.0411952089052646904439118415947236349_R_P, &
                                -0.179708489915356043790282576072655505_R_P, &
                                -1.17715306520642876673381753641374297_R_P, &
                                -0.407883146312087793784131031964385365_R_P, &
                                -0.829563642619177743489403983090275909_R_P, &
                                -4.78959705842522879621396235953858633_R_P, &
                                -0.660667143296450399320587769111076738_R_P], &
                             b=[0.0271990297818803373812148490428794879_R_P, &
                                0.177248881990510806450948894117630866_R_P, &
                                0.037852841894969442205730911486060045_R_P, &
                                0.608643183014299104586640548012144105_R_P, &
                                0.21543139743160999397325961548352576_R_P, &
                                0.206615256388584297435075834304708572_R_P, &
                                0.0415864076069796976020679375955263258_R_P, &
                                0.0219891884310924732122612617224296368_R_P, &
                                0.989308122265099302175072781512634032_R_P, &
                                0.00631990198598261519394374175258302103_R_P, &
                                0.374964072110531819131606796545490767_R_P, &
                                1.60802351510031950340964044336784702_R_P, &
                                0.096120912381818933135491706904441624_R_P])
   case(SCHEME_LSRK_144)
      ! Niegemann, Diehl & Busch (2012), RK(14,4): refined as lsrk-124
      w = williamson_2n_form(stages=14_I4P, &
                             a=[0._R_P, &
                                -0.718801210867240990806961443584980298_R_P, &
                                -0.778533117342156999752428347288951968_R_P, &
                                -0.0053282796654044002700616630883654833_R_P, &
                                -0.855297993402928163740330766626261246_R_P, &
                                -3.95641382457745649754233434433963653_R_P, &
                                -1.57805753805873850436949573945579132_R_P, &
                                -2.08370945525740539860032430423789601_R_P, &
                                -0.748333418276161000339910895957938281_R_P, &
                                -0.703286110656335900154813668546225659_R_P, &
                                0.00139170961176807722354234347954939049_R_P, &
                                -0.0932075369637459852120229310623858571_R_P, &
                                -0.951420047087594815693279566262634851_R_P, &
                                -7.11515716939225479985167445296341431_R_P], &
                             b=[0.0367762454319672520327170456138921919_R_P, &
                                0.313629660755395898425998041907778935_R_P, &
                                0.153184869186902702174308690077299731_R_P, &
                                0.0030097086818181498596939448223672154_R_P, &
                                0.332629379064611000988331340439099711_R_P, &
                                0.244025140535086397138565383586403736_R_P, &
                                0.371887923959227702990174162374558337_R_P, &
                                0.620412622158244400151288742361678159_R_P, &
                                0.152404317302874098667705793325072908_R_P, &
                                0.0760894927419266048236347643464793945_R_P, &
                                0.00776042140409784639617668048435139929_R_P, &
                                0.00246472847553823677998581205502636295_R_P, &
                                0.0780348340049385873626409088671944696_R_P, &
                                5.5059777270269627999323841695057052_R_P])
   endselect
   endfunction williamson_2n

   ! private procedures
   pure function zero_tableau(s, p) result(bt)
   !< A zero Butcher tableau of s stages and declared order p.
   !<
   !< A module procedure, not an internal one: an internal procedure of a pure function is pure, and a pure procedure
   !< may not define the host's result through host association (ifx 2026.2 rejects it; gfortran 16.2 and nvfortran
   !< 26.9 accept it silently).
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

   pure function zero_shu_osher(s) result(so)
   !< A zero Shu–Osher form of s stages (a module procedure: see zero_tableau).
   integer(I4P), intent(in) :: s  !< Stages.
   type(shu_osher_form)     :: so !< Shu–Osher form.

   so%stages = s
   allocate(so%alpha(s+1,s), so%beta(s+1,s))
   so%alpha = 0._R_P
   so%beta = 0._R_P
   endfunction zero_shu_osher
endmodule selah_schemes
