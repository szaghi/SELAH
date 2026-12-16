!< SELAH, L0: the transformations of the fully implicit Runge–Kutta schemes of issue #17 (generated: do not edit).
module selah_schemes_firk_transform
!< SELAH, L0: the transformations of the fully implicit Runge–Kutta schemes of issue #17 (generated: do not edit).
!<
!< Written by `python3 -I notes/fully-implicit-check.py --module > src/lib/selah_schemes_firk_transform.F90` from the
!< tableaux of `notes/methods/firk/<name>.json`, after it has checked each in 100-digit arithmetic: T^-1 A^-1 T = Lambda
!< to 1e-30, with Lambda = [gam 0 0; 0 alp bet; 0 -bet alp] for 3 stages (one real eigenvalue and a complex pair of
!< A^-1) and [alp bet; -bet alp] for 2 (a pair), bet > 0; the typed values to 1e-15 relative. T's columns are the
!< eigenvector of gam (3 stages) and the real and imaginary parts of the eigenvector of alp + i bet, each with last entry
!< 1. With them, SELAH's per-cell solve of the coupled stages (selah_newton, #17's 2.2) is one real m x m system per
!< real eigenvalue, (gam/dt - J), and one complex one, ((alp - i bet)/dt - J). Every value as 40 significant digits,
!< rounded once by the compiler (D2 of #14: no eigen-decomposition at run time). The arrays are sized by
!< FIRK_MAX_STAGES (#19, 0.1): T and T^-1 FIRK_MAX_STAGES x FIRK_MAX_STAGES, the pairs' alp(k) and bet(k)
!< FIRK_MAX_STAGES/2, so that a caller declaring its arrays with it is unchanged when more stages enter.
use penf, only : I4P
use selah_kind_parameters, only : R_P
implicit none
private
public :: FIRK_MAX_STAGES
public :: firk_transformation

integer(I4P), parameter :: FIRK_MAX_STAGES = 4_I4P !< The most stages of a scheme with a typed transformation.

contains
   pure subroutine firk_transformation(scheme, t, ti, gam, alp, bet, ok)
   !< T, T^-1 (the leading s x s part, zero elsewhere), Lambda's real eigenvalue gam (0 for an even s) and its complex
   !< pairs alp(k) +- i bet(k) (the first s/2, zero elsewhere) of one of these schemes; ok false (and every value zero)
   !< if the name is not one of them.
   character(*), intent(in)  :: scheme                                 !< Scheme name.
   real(R_P),    intent(out) :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES)    !< T.
   real(R_P),    intent(out) :: ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES)   !< T^-1.
   real(R_P),    intent(out) :: gam                                    !< The real eigenvalue of A^-1 (odd s; else 0).
   real(R_P),    intent(out) :: alp(FIRK_MAX_STAGES/2)                 !< Real parts of the complex pairs.
   real(R_P),    intent(out) :: bet(FIRK_MAX_STAGES/2)                 !< Imaginary parts of the pairs, > 0.
   logical,      intent(out) :: ok                                     !< The scheme is one of these.

   t = 0._R_P
   ti = 0._R_P
   gam = 0._R_P
   alp = 0._R_P
   bet = 0._R_P
   ok = .false.
   select case(trim(adjustl(scheme)))
   case('gauss-2')
      ! T^-1 A^-1 T = Lambda in 100 digits (Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5)
      ok = .true.
      gam = 0._R_P
      alp(1) = 3.0_R_P
      bet(1) = 1.732050807568877293527446341505872366943_R_P
      t(1,1) = 0._R_P
      t(1,2) = -0.2679491924311227064725536584941276330572_R_P
      t(2,1) = 1.0_R_P
      t(2,2) = 0._R_P
      ti(1,1) = 0._R_P
      ti(1,2) = 1.0_R_P
      ti(2,1) = -3.732050807568877293527446341505872366943_R_P
      ti(2,2) = 0._R_P
   case('gauss-3')
      ! T^-1 A^-1 T = Lambda in 100 digits (Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5)
      ok = .true.
      gam = 4.644370709252171185822941421408063969863_R_P
      alp(1) = 3.677814645373914407088529289295968015068_R_P
      bet(1) = 3.508761919567443321903661209182446413835_R_P
      t(1,1) = 0.07215185205520017032081769924397448153886_R_P
      t(1,2) = -0.08224123057363067064866206597516279862662_R_P
      t(1,3) = 0.06012073861930850173085948921438791619994_R_P
      t(2,1) = 0.1188325787412778070708888193730292756724_R_P
      t(2,2) = 0.05306509074206139504614411373957508064584_R_P
      t(2,3) = -0.3162050511322915732224862926182698987486_R_P
      t(3,1) = 1.0_R_P
      t(3,2) = 1.0_R_P
      t(3,3) = 0._R_P
      ti(1,1) = 5.991698084937800775649580743981288650476_R_P
      ti(1,2) = 1.13921429515573544456700223693400945693_R_P
      ti(1,3) = 0.4323121137838583855696375901180497837493_R_P
      ti(2,1) = -5.991698084937800775649580743981288650476_R_P
      ti(2,2) = -1.13921429515573544456700223693400945693_R_P
      ti(2,3) = 0.5676878862161416144303624098819502162507_R_P
      ti(3,1) = 1.246213273586231410815571640493081092835_R_P
      ti(3,2) = -2.925559646192313662599230367054972697732_R_P
      ti(3,3) = 0.2577352012734324923468722836888245740982_R_P
   case('lobatto-iiic-2')
      ! T^-1 A^-1 T = Lambda in 100 digits (Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5)
      ok = .true.
      gam = 0._R_P
      alp(1) = 1.0_R_P
      bet(1) = 1.0_R_P
      t(1,1) = 0._R_P
      t(1,2) = -1.0_R_P
      t(2,1) = 1.0_R_P
      t(2,2) = 0._R_P
      ti(1,1) = 0._R_P
      ti(1,2) = 1.0_R_P
      ti(2,1) = -1.0_R_P
      ti(2,2) = 0._R_P
   case('lobatto-iiic-3')
      ! T^-1 A^-1 T = Lambda in 100 digits (Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5)
      ok = .true.
      gam = 2.625816818958466716011888933765283331279_R_P
      alp(1) = 1.68709159052076664199405553311735833436_R_P
      bet(1) = 2.508731754924880510838743672432351514192_R_P
      t(1,1) = 0.455410041101028467211172034828748294958_R_P
      t(1,2) = -0.602705020550514233605586017414374147479_R_P
      t(1,3) = 0.4309321229203225731070721341350345638889_R_P
      t(2,1) = 0.2073983055356404377998207752658662409196_R_P
      t(2,2) = 0.1775508472321797811000896123670668795402_R_P
      t(2,3) = -0.5194499080011394844329178845743292375758_R_P
      t(3,1) = 1.0_R_P
      t(3,2) = 1.0_R_P
      t(3,3) = 0._R_P
      ti(1,1) = 0.9234665031131368612140762392432519779126_R_P
      ti(1,2) = 0.766101551858351241079239349573394780247_R_P
      ti(1,3) = 0.4205559181381766909344950150991348065152_R_P
      ti(2,1) = -0.9234665031131368612140762392432519779126_R_P
      ti(2,2) = -0.766101551858351241079239349573394780247_R_P
      ti(2,3) = 0.5794440818618233090655049849008651934848_R_P
      ti(3,1) = 0.05306214809504116746618873404230997578571_R_P
      ti(3,2) = -1.881093442936075912563125426209995453221_R_P
      ti(3,3) = 0.3659705575742745254721332009249516414254_R_P
   case('radau-iia-2')
      ! T^-1 A^-1 T = Lambda in 100 digits (Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5)
      ok = .true.
      gam = 0._R_P
      alp(1) = 2.0_R_P
      bet(1) = 1.41421356237309504880168872420969807857_R_P
      t(1,1) = 0.1111111111111111111111111111111111111111_R_P
      t(1,2) = -0.3142696805273544552892641609354884619044_R_P
      t(2,1) = 1.0_R_P
      t(2,2) = 0._R_P
      ti(1,1) = 0._R_P
      ti(1,2) = 1.0_R_P
      ti(2,1) = -3.181980515339463859803799629471820676782_R_P
      ti(2,2) = 0.3535533905932737622004221810524245196424_R_P
   case('radau-iia-3')
      ! T^-1 A^-1 T = Lambda in 100 digits (Hairer & Wanner, Solving ODEs II (2nd ed., Springer 1996), Section IV.5)
      ok = .true.
      gam = 3.637834252744495732208418513577775797946_R_P
      alp(1) = 2.681082873627752133895790743211112101027_R_P
      bet(1) = 3.050430199247410569426377624787567904441_R_P
      t(1,1) = 0.09443876248897524148749007950641658628681_R_P
      t(1,2) = -0.1412552950209542084279903838077973094093_R_P
      t(1,3) = 0.03002919410514742449186111708905386666838_R_P
      t(2,1) = 0.2502131229653333113765090675125016843586_R_P
      t(2,2) = 0.2041293522937999319959908102983381740865_R_P
      t(2,3) = -0.3829421127572619377954382335998732103578_R_P
      t(3,1) = 1.0_R_P
      t(3,2) = 1.0_R_P
      t(3,3) = 0._R_P
      ti(1,1) = 4.17871859155190472734646265851205623_R_P
      ti(1,2) = 0.3276828207610623870825332724296162342458_R_P
      ti(1,3) = 0.5233764454994495480399309159089875020601_R_P
      ti(2,1) = -4.17871859155190472734646265851205623_R_P
      ti(2,2) = -0.3276828207610623870825332724296162342458_R_P
      ti(2,3) = 0.4766235545005504519600690840910124979399_R_P
      ti(3,1) = 0.5028726349457868759512473431395442928592_R_P
      ti(3,2) = -2.571926949855605429186785353601675054694_R_P
      ti(3,3) = 0.5960392048282249249688219110993024032899_R_P
   endselect
   endsubroutine firk_transformation
endmodule selah_schemes_firk_transform
