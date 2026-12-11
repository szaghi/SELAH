!< SELAH, L0: linear multistep schemes: their coefficients, their order and their stability bounds.
module selah_lmm
!< SELAH, L0: linear multistep schemes: their coefficients, their order and their stability bounds.
!<
!< A k-step linear multistep scheme advances u' = R(t, u) by
!<
!< u^{n+1} = sum_{j=1..k} a_j u^{n+1-j} + dt sum_{j=0..k} b_j R^{n+1-j},  R^m = R(t^m, u^m),
!<
!< explicit when b_0 = 0. `lmm_coefficients` holds k, a(1:k) and b(0:k); it is the L0 data of every multistep family:
!< Adams–Bashforth, LMM-SSP, Adams–Moulton, Adams–Bashforth–Moulton (the corrector's) and BDF; the implicit ones
!< (b_0 /= 0) run by fixed-point stages (selah_stepper), whose step's bounds are fixed_point_*_axis_bound. Its
!< characteristic polynomials are
!< rho(zeta) = zeta^k - sum_j a_j zeta^{k-j} and sigma(zeta) = sum_j b_j zeta^{k-j}.
!<
!< **Order.** `lmm_order(c)` is the largest p for which the scheme is exact on the polynomials of degree <= p
!< (u = t^q, q = 0..p, with exact history), checked in R8P with the time origin at the middle of the k levels and each
!< condition scaled by the sum of the magnitudes of its terms: a condition holds when that relative residual is below
!< 1e3 eps(R_P) (the coefficients are R_P values). The order of an explicit k-step Adams–Bashforth scheme is k.
!<
!< **Stability.** On u' = mu u, z = mu dt, the scheme is stable when every root of rho(zeta) - z sigma(zeta) has
!< |zeta| <= 1: `lmm_roots` (Aberth–Ehrlich iterations in complex R8P), and from them `lmm_imag_axis_bound` (the
!< largest beta with z = i y stable for 0 <= y <= beta) and `lmm_real_axis_bound` (z = -x). Each is a scan by 1e-4 up
!< to 1e-2, by 1e-3 up to 3 and by 1e-2 up to 100 (100 means "at least 100"), ended by bisection to round-off at the
!< first crossing. Near z = 0 the principal root, zeta_1 = e^z (1 + delta) with delta ~ C z^{p+1}, leaves the unit
!< circle by far less than round-off (AB6: |zeta_1| - 1 ~ y^8 on the imaginary axis), so it is computed apart: Newton
!< on delta, with rho(e^z) - z sigma(e^z) summed as its Taylor series in z, whose terms of degree <= p (the order
!< conditions) are exactly zero and are dropped, and ln|zeta_1| = Re z + Re log(1 + delta) evaluated without
!< cancellation; it counts as stable when ln|zeta_1| <= 64 times the rounding bound of delta. The others count as stable when
!< |zeta| <= 1 + 64 eps. Computed in R8P in every build, as the Runge–Kutta bounds (selah_tableaux).
!<
!<| Scheme | k | Order | Real-axis bound | Imaginary-axis bound |
!<|--------|---|-------|-----------------|----------------------|
!<| `ab-1` (explicit Euler) | 1 | 1 | 2 | 0 |
!<| `ab-2` | 2 | 2 | 1 | 0 |
!<| `ab-3` | 3 | 3 | 6/11 | 0.7236 |
!<| `ab-<k>`, k <= 16 | k | k | `lmm_real_axis_bound` | `lmm_imag_axis_bound` |
!<| `am-<k>`, k <= 15 (implicit) | max(k, 1) | k + 1 | 100 (k <= 1), 6, 3, 1.8367, ... | 100 (k <= 1), ... |
!<| `abm-<k>`, k <= 16 (`am-<k-1>` corrects `ab-<k>`) | k | k | the corrector's | the corrector's |
!<| `bdf-<k>`, k <= 6 (implicit) | k | k | 100 | 100, 100, 0, 0, 0.7108, 0.8431 |
!<| `nystrom-<k>`, 3 <= k <= 16 | k | k | 0 (weakly stable) | `lmm_imag_axis_bound` |
!<| `milne-simpson-<k>`, k = 2, 4..15 (implicit) | k | k + 1 (4 for k = 2) | 0 (weakly stable) | the converged one's |
!<
!< The Adams–Bashforth coefficients b_j (a_1 = 1, the other a_j = 0, b_0 = 0) are exact rationals, solved from the
!< polynomial-exactness conditions in rational arithmetic and typed with 40 digits (notes/foodie-port-check.py prints
!< and checks them). The leapfrog, u^{n+1} = u^{n-1} + 2 dt R^n, is the 2-step scheme a = (0, 1), b = (0, 2, 0):
!< `lmm('leapfrog')`, whose bounds are those of selah_leapfrog without its filter (1 and 0).
!<
!< **Nystrom and Milne–Simpson** (#14): u^{n+1} = u^{n-1} + dt sum_j b_j R^{n+1-j}, explicit (`nystrom-<k>`, j = 1..k)
!< or implicit (`milne-simpson-<k>`, j = 0..k, run by fixed-point stages from U^n), the weights exact rationals typed
!< with 40 digits (notes/multistep-check.py). rho(zeta) = zeta^{k-2} (zeta^2 - 1): the root -1 sits on the unit circle,
!< so both families are only weakly stable: on u' = mu u with real mu < 0 a parasitic root leaves it at once, and its
!< mode grows (the leapfrog's flaw, without its filter). They suit the imaginary axis (oscillatory problems).
use penf, only : I4P, R8P
use selah_kind_parameters, only : R_P, SCHEME_NAME_LEN
use selah_schemes, only : SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33, SCHEME_SSP_54, SCHEME_RK4, SCHEME_CASH_KARP_54, &
                          SCHEME_CALVO_65, SCHEME_FEAGIN_108, butcher
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: lmm_coefficients
public :: AB_MAX_STEPS, ab_name, ab_steps
public :: AM_MAX_STEPS, am_name, am_steps
public :: ABM_MAX_STEPS, abm_name, abm_steps
public :: BDF_MAX_STEPS, bdf_name, bdf_steps
public :: NYSTROM_MAX_STEPS, nystrom_name, nystrom_steps
public :: MILNE_SIMPSON_MAX_STEPS, milne_simpson_name, milne_simpson_steps
public :: SCHEME_LMM_SSP_32, SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_53
public :: SCHEME_LMM_SSP_VSS_22, SCHEME_LMM_SSP_VSS_32, SCHEME_LMM_SSP_VSS_33, SCHEME_LMM_SSP_VSS_43
public :: SCHEME_LMM_SSP_VSS_53, LMM_SSP_SCHEMES
public :: lmm_ssp_family, lmm_ssp_vss, lmm_ssp_coefficient
public :: msrk_coefficients, SCHEME_MSRK_SSP_223, SCHEME_MSRK_SSP_323, SCHEME_MSRK_SSP_458, MSRK_SSP_SCHEMES, msrk
public :: lmm
public :: lmm_order
public :: lmm_roots
public :: lmm_imag_axis_bound
public :: lmm_real_axis_bound
public :: lmm_history
public :: multistep_registers
public :: multistep_order
public :: multistep_starter
public :: msrk_history
public :: starter_for_order
public :: multistep_predictor
public :: multistep_iterations
public :: fixed_point_real_axis_bound
public :: fixed_point_imag_axis_bound
public :: imex_lmm_coefficients, imex_lmm, IMEX_LMM_SCHEMES, SCHEME_SBDF_1, SCHEME_SBDF_2, SCHEME_SBDF_3, SCHEME_SBDF_4
public :: SCHEME_CNAB, SCHEME_MCNAB, SCHEME_CNLF, imex_lmm_history, imex_lmm_starter

integer, parameter :: RB = R8P !< The kind of the order and stability analysis (R8P in every build).

integer(I4P), parameter :: AB_MAX_STEPS = 16_I4P !< The largest Adams–Bashforth step count (FOODIE's).
integer(I4P), parameter :: AM_MAX_STEPS = 15_I4P !< The largest Adams–Moulton step count (FOODIE's am-0 .. am-15).
integer(I4P), parameter :: ABM_MAX_STEPS = 16_I4P !< The largest Adams–Bashforth–Moulton step count (FOODIE's).
integer(I4P), parameter :: BDF_MAX_STEPS = 6_I4P !< The largest BDF step count (FOODIE's; past 6 BDF is not zero-stable).
integer(I4P), parameter :: NYSTROM_MAX_STEPS = 16_I4P !< The largest Nystrom step count (#14: nystrom-3 .. nystrom-16).
integer(I4P), parameter :: MILNE_SIMPSON_MAX_STEPS = 15_I4P !< The largest Milne–Simpson k (#14: 2, 4 .. 15).

character(*), parameter :: SCHEME_LMM_SSP_32     = 'lmm-ssp-32'     !< SSP LMM, 3 steps, order 2, C = 1/2.
character(*), parameter :: SCHEME_LMM_SSP_43     = 'lmm-ssp-43'     !< SSP LMM, 4 steps, order 3, C = 1/3.
character(*), parameter :: SCHEME_LMM_SSP_53     = 'lmm-ssp-53'     !< SSP LMM, 5 steps, order 3, C = 1/2.
character(*), parameter :: SCHEME_LMM_SSP_VSS_22 = 'lmm-ssp-vss-22' !< Variable-step SSP LMM, 2 steps, order 2.
character(*), parameter :: SCHEME_LMM_SSP_VSS_32 = 'lmm-ssp-vss-32' !< Variable-step SSP LMM, 3 steps, order 2.
character(*), parameter :: SCHEME_LMM_SSP_VSS_33 = 'lmm-ssp-vss-33' !< Variable-step SSP LMM, 3 steps, order 3.
character(*), parameter :: SCHEME_LMM_SSP_VSS_43 = 'lmm-ssp-vss-43' !< Variable-step SSP LMM, 4 steps, order 3.
character(*), parameter :: SCHEME_LMM_SSP_VSS_53 = 'lmm-ssp-vss-53' !< Variable-step SSP LMM, 5 steps, order 3.
character(SCHEME_NAME_LEN), parameter :: LMM_SSP_SCHEMES(8) = [character(SCHEME_NAME_LEN) :: SCHEME_LMM_SSP_32, &
                                                                SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_53, &
                                                                SCHEME_LMM_SSP_VSS_22, SCHEME_LMM_SSP_VSS_32, &
                                                                SCHEME_LMM_SSP_VSS_33, SCHEME_LMM_SSP_VSS_43, &
                                                                SCHEME_LMM_SSP_VSS_53] !< The SSP linear multistep schemes.
character(*), parameter :: SCHEME_MSRK_SSP_223 = 'msrk-ssp-223' !< Multistep-multistage SSP RK: 2 steps, 2 stages, order 3.
character(*), parameter :: SCHEME_MSRK_SSP_323 = 'msrk-ssp-323' !< 3 steps, 2 stages, order 3.
character(*), parameter :: SCHEME_MSRK_SSP_458 = 'msrk-ssp-458' !< 4 steps, 5 stages, order 8.
character(SCHEME_NAME_LEN), parameter :: MSRK_SSP_SCHEMES(3) = [character(SCHEME_NAME_LEN) :: SCHEME_MSRK_SSP_223, &
                                                                 SCHEME_MSRK_SSP_323, SCHEME_MSRK_SSP_458] !< All.
character(*), parameter :: SCHEME_SBDF_1 = 'sbdf-1' !< IMEX Euler (Ascher, Ruuth & Wetton 1995), order 1.
character(*), parameter :: SCHEME_SBDF_2 = 'sbdf-2' !< Semi-implicit BDF2: BDF2 with R^E extrapolated, order 2.
character(*), parameter :: SCHEME_SBDF_3 = 'sbdf-3' !< Semi-implicit BDF3, order 3.
character(*), parameter :: SCHEME_SBDF_4 = 'sbdf-4' !< Semi-implicit BDF4, order 4.
character(*), parameter :: SCHEME_CNAB = 'cnab'     !< Crank-Nicolson / Adams-Bashforth 2, order 2.
character(*), parameter :: SCHEME_MCNAB = 'mcnab'   !< Modified CNAB (implicit weights 9/16, 3/8, 1/16), order 2.
character(*), parameter :: SCHEME_CNLF = 'cnlf'     !< Crank-Nicolson / leapfrog, order 2.
character(SCHEME_NAME_LEN), parameter :: IMEX_LMM_SCHEMES(7) = [character(SCHEME_NAME_LEN) :: SCHEME_SBDF_1, &
                                                                 SCHEME_SBDF_2, SCHEME_SBDF_3, SCHEME_SBDF_4, &
                                                                 SCHEME_CNAB, SCHEME_MCNAB, SCHEME_CNLF] !< All.
integer, parameter :: NAME_LEN_CHECK = 1/merge(1, 0, maxval([len(SCHEME_LMM_SSP_32), len(SCHEME_LMM_SSP_VSS_22), &
                                               len(SCHEME_MSRK_SSP_223)]) < SCHEME_NAME_LEN) !< Stops the build if a
                                                                                              !< name does not fit.

type :: imex_lmm_coefficients
   !< An IMEX linear multistep scheme of k steps (Ascher, Ruuth & Wetton 1995), its explicit residual R^E and implicit
   !< one R^I: U^{n+1} = sum_{j=1..k} a(j) U^{n+1-j} + dt sum_{j=1..k} b(j) R^E_{n+1-j} + dt sum_{j=0..k} g(j)
   !< R^I_{n+1-j}, R^{.}_m the residual of U^m; g(0) the implicit weight of U^{n+1}.
   integer(I4P)           :: k = 0_I4P     !< Steps, 0 for an unknown scheme.
   integer(I4P)           :: order = 0_I4P !< Order.
   real(R_P), allocatable :: a(:)          !< Solution weights [1:k].
   real(R_P), allocatable :: b(:)          !< Explicit residual weights [1:k].
   real(R_P), allocatable :: g(:)          !< Implicit residual weights [0:k].
endtype imex_lmm_coefficients

type :: msrk_coefficients
   !< A multistep-multistage Runge–Kutta scheme (Bresten et al. 2017), its levels j = 0 (U^n) .. steps - 1:
   !< Y_1 = U^n; Y_k = sum_j d(k,j) U^{n-j} + dt sum_{j>=1} ah(k,j) R^{n-j} + dt sum_{l<k} a(k,l) R(Y_l);
   !< U^{n+1} = sum_j q(j) U^{n-j} + dt sum_{j>=1} bh(j) R^{n-j} + dt sum_l b(l) R(Y_l). R^{n-j} is the residual of
   !< U^{n-j}: the first stage's residual of step n - j, kept (FOODIE evaluated it again, its defect F4).
   integer(I4P)           :: steps = 0_I4P    !< Steps (levels), 0 for an unknown scheme.
   integer(I4P)           :: stages = 0_I4P   !< Stages.
   integer(I4P)           :: order = 0_I4P    !< Order.
   real(R_P), allocatable :: d(:,:)           !< Solution weights of the stages [stages, 0:steps-1].
   real(R_P), allocatable :: ah(:,:)          !< Past residual weights of the stages [stages, 1:steps-1].
   real(R_P), allocatable :: a(:,:)           !< Stage residual weights [stages, stages].
   real(R_P), allocatable :: q(:)             !< Solution weights of the update [0:steps-1].
   real(R_P), allocatable :: bh(:)            !< Past residual weights of the update [1:steps-1].
   real(R_P), allocatable :: b(:)             !< Stage residual weights of the update [stages].
   real(R_P), allocatable :: c(:)             !< Abscissae: sum_j -j d(k,j) + sum_j ah(k,j) + sum_l a(k,l).
   real(R_P)              :: ssp = 0._R_P     !< SSP coefficient (Spijker's criterion, notes/foodie-port-check.py).
   real(R_P)              :: real_bound = 0._R_P !< Real-axis bound (60 digits, notes/foodie-port-check.py).
   real(R_P)              :: imag_bound = 0._R_P !< Imaginary-axis bound (60 digits, notes/foodie-port-check.py).
endtype msrk_coefficients

type :: lmm_coefficients
   !< A k-step linear multistep scheme: u^{n+1} = sum_{j=1..k} a(j) u^{n+1-j} + dt sum_{j=0..k} b(j) R^{n+1-j}.
   integer(I4P)           :: k = 0_I4P !< Steps (levels of history); 0 for an unknown scheme.
   real(R_P), allocatable :: a(:)      !< Solution weights [1:k].
   real(R_P), allocatable :: b(:)      !< Residual weights [0:k]; b(0) the implicit one.
endtype lmm_coefficients

type :: char_poly
   !< The characteristic polynomial of a step on u' = mu u, z = mu dt: sum_{i=0..k} sum_{l=0..nl} f(i,l) zeta^i z^l,
   !< whose roots in zeta at a given z decide stability: rho(zeta) - z sigma(zeta) for a linear multistep scheme
   !< (nl = 1), a polynomial of higher degree in z for the step a fixed number of fixed-point iterations makes of an
   !< implicit one. p: its order (the terms of degree <= p of its Taylor series at zeta = e^z vanish).
   integer(I4P)          :: k = 0_I4P  !< Degree in zeta.
   integer(I4P)          :: nl = 1_I4P !< Degree in z.
   integer(I4P)          :: p = -1_I4P !< Order.
   real(RB), allocatable :: f(:,:)     !< Coefficients [0:k, 0:nl].
endtype char_poly

real(RB), parameter :: TOL_UNIT = 64._RB * epsilon(1._RB) !< |zeta| <= 1 + TOL_UNIT counts as stable (non-principal).
integer(I4P), parameter :: SERIES_TERMS = 80_I4P !< Terms of the Taylor series of rho(e^z) - z sigma(e^z), |z| <= 1/4.

contains
   pure function ab_name(k) result(name)
   !< The name of the k-step Adams–Bashforth scheme, `ab-<k>`.
   integer(I4P), intent(in)  :: k    !< Steps.
   character(:), allocatable :: name !< Name.
   character(8)              :: buf  !< Digits.

   write(buf, '(I0)') k
   name = 'ab-'//trim(buf)
   endfunction ab_name

   pure function ab_steps(scheme) result(k)
   !< The step count of an Adams–Bashforth name (`ab-<k>`, 1 <= k <= AB_MAX_STEPS), 0 for any other name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: k      !< Steps, 0 if not an Adams–Bashforth name.
   character(:), allocatable :: name   !< Trimmed name.
   integer                   :: ios    !< I/O status.
   integer(I4P)              :: n      !< The digits read.

   k = 0_I4P
   name = trim(adjustl(scheme))
   if (len(name) < 4) return
   if (name(1:3) /= 'ab-') return
   if (verify(name(4:), '0123456789') /= 0) return
   read(name(4:), *, iostat=ios) n
   if (ios /= 0) return
   if (n < 1_I4P .or. n > AB_MAX_STEPS) return
   if (ab_name(n) /= name) return ! no leading zeros
   k = n
   endfunction ab_steps

   pure function am_name(k) result(name)
   !< The name of the k-step Adams–Moulton scheme, `am-<k>` (order k + 1; am-0 is backward Euler, am-1 the trapezoid).
   integer(I4P), intent(in)  :: k    !< Steps.
   character(:), allocatable :: name !< Name.
   character(8)              :: buf  !< Digits.

   write(buf, '(I0)') k
   name = 'am-'//trim(buf)
   endfunction am_name

   pure function am_steps(scheme) result(k)
   !< The step count of an Adams–Moulton name (`am-<k>`, 0 <= k <= AM_MAX_STEPS), -1 for any other name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: k      !< Steps, -1 if not an Adams–Moulton name.
   character(:), allocatable :: name   !< Trimmed name.
   integer                   :: ios    !< I/O status.
   integer(I4P)              :: n      !< The digits read.

   k = -1_I4P
   name = trim(adjustl(scheme))
   if (len(name) < 4) return
   if (name(1:3) /= 'am-') return
   if (verify(name(4:), '0123456789') /= 0) return
   read(name(4:), *, iostat=ios) n
   if (ios /= 0) return
   if (n < 0_I4P .or. n > AM_MAX_STEPS) return
   if (am_name(n) /= name) return ! no leading zeros
   k = n
   endfunction am_steps

   pure function abm_name(k) result(name)
   !< The name of the k-step Adams–Bashforth–Moulton predictor-corrector, `abm-<k>` (`ab-<k>` predicts, `am-<k-1>`
   !< corrects; order k).
   integer(I4P), intent(in)  :: k    !< Steps.
   character(:), allocatable :: name !< Name.
   character(8)              :: buf  !< Digits.

   write(buf, '(I0)') k
   name = 'abm-'//trim(buf)
   endfunction abm_name

   pure function abm_steps(scheme) result(k)
   !< The step count of an Adams–Bashforth–Moulton name (`abm-<k>`, 1 <= k <= ABM_MAX_STEPS), 0 for any other name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: k      !< Steps, 0 if not an Adams–Bashforth–Moulton name.
   character(:), allocatable :: name   !< Trimmed name.

   k = 0_I4P
   name = trim(adjustl(scheme))
   if (len(name) < 5) return
   if (name(1:4) /= 'abm-') return
   k = ab_steps('ab-'//name(5:)) ! the same digits as ab-<k>, 1..16 (ABM_MAX_STEPS = AB_MAX_STEPS)
   endfunction abm_steps

   pure function bdf_name(k) result(name)
   !< The name of the k-step backward differentiation formula, `bdf-<k>` (order k).
   integer(I4P), intent(in)  :: k    !< Steps.
   character(:), allocatable :: name !< Name.
   character(8)              :: buf  !< Digits.

   write(buf, '(I0)') k
   name = 'bdf-'//trim(buf)
   endfunction bdf_name

   pure function bdf_steps(scheme) result(k)
   !< The step count of a BDF name (`bdf-<k>`, 1 <= k <= BDF_MAX_STEPS), 0 for any other name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: k      !< Steps, 0 if not a BDF name.
   character(:), allocatable :: name   !< Trimmed name.
   integer(I4P)              :: n      !< A candidate.

   k = 0_I4P
   name = trim(adjustl(scheme))
   do n=1, BDF_MAX_STEPS
      if (name == bdf_name(n)) k = n
   enddo
   endfunction bdf_steps

   pure function nystrom_name(k) result(name)
   !< The name of the k-step explicit Nystrom scheme, `nystrom-<k>` (order k; Hairer, Nørsett & Wanner I, III.1).
   integer(I4P), intent(in)  :: k    !< Steps.
   character(:), allocatable :: name !< Name.
   character(8)              :: buf  !< Digits.

   write(buf, '(I0)') k
   name = 'nystrom-'//trim(buf)
   endfunction nystrom_name

   pure function nystrom_steps(scheme) result(k)
   !< The step count of a Nystrom name (`nystrom-<k>`, 3 <= k <= NYSTROM_MAX_STEPS: k <= 2 is the leapfrog), 0 for any
   !< other name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: k      !< Steps, 0 if not a Nystrom name.
   character(:), allocatable :: name   !< Trimmed name.
   integer(I4P)              :: n      !< A candidate.

   k = 0_I4P
   name = trim(adjustl(scheme))
   do n=3, NYSTROM_MAX_STEPS
      if (name == nystrom_name(n)) k = n
   enddo
   endfunction nystrom_steps

   pure function milne_simpson_name(k) result(name)
   !< The name of the implicit Milne–Simpson scheme of k backward differences, `milne-simpson-<k>` (order k + 1; 4 for
   !< k = 2, Simpson's rule; Hairer, Nørsett & Wanner I, III.1).
   integer(I4P), intent(in)  :: k    !< Backward differences.
   character(:), allocatable :: name !< Name.
   character(8)              :: buf  !< Digits.

   write(buf, '(I0)') k
   name = 'milne-simpson-'//trim(buf)
   endfunction milne_simpson_name

   pure function milne_simpson_steps(scheme) result(k)
   !< The k of a Milne–Simpson name (`milne-simpson-<k>`, k = 2 or 4 <= k <= MILNE_SIMPSON_MAX_STEPS: k = 3 repeats
   !< Simpson's rule with b_3 = 0, k = 1 is the leapfrog, k = 0 of order 1), 0 for any other name.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P)              :: k      !< Backward differences, 0 if not a Milne–Simpson name.
   character(:), allocatable :: name   !< Trimmed name.
   integer(I4P)              :: n      !< A candidate.

   k = 0_I4P
   name = trim(adjustl(scheme))
   do n=2, MILNE_SIMPSON_MAX_STEPS
      if (n /= 3_I4P .and. name == milne_simpson_name(n)) k = n
   enddo
   endfunction milne_simpson_steps

   pure subroutine lmm_ssp_family(scheme, k, p, vss)
   !< The steps, order and variable-step flag of an SSP linear multistep name (LMM_SSP_SCHEMES); k = 0 for any other.
   character(*), intent(in)  :: scheme !< Scheme name.
   integer(I4P), intent(out) :: k      !< Steps, 0 if not an SSP LMM.
   integer(I4P), intent(out) :: p      !< Order.
   logical,      intent(out) :: vss    !< Variable step.
   character(:), allocatable :: name   !< Trimmed name.

   k = 0_I4P ; p = 0_I4P ; vss = .false.
   name = trim(adjustl(scheme))
   if (.not. any(name == LMM_SSP_SCHEMES)) return
   vss = index(name, '-vss-') > 0
   k = index('0123456789', name(len(name)-1:len(name)-1)) - 1_I4P
   p = index('0123456789', name(len(name):len(name))) - 1_I4P
   endsubroutine lmm_ssp_family

   pure function lmm_ssp_vss(k, p, omega) result(c)
   !< The SSP linear multistep scheme of k steps and order p (2 or 3) at the step ratio sum omega = sum_{j=1..k-1}
   !< dt_{n-j} / dt_n (Hadjimichael, Ketcheson, Loczi & Nemeth 2016, SIAM J. Numer. Anal. 54, 2799), with the increment
   !< dt_n of the step being taken:
   !<
   !< p = 2: u^{n+1} = (omega^2 - 1)/omega^2 u^n + 1/omega^2 u^{n-k+1} + dt_n (omega + 1)/omega R^n;
   !< p = 3: u^{n+1} = (omega + 1)^2 (omega - 2)/omega^3 u^n + (3 omega + 2)/omega^3 u^{n-k+1}
   !<                 + dt_n (omega + 1)^2/omega^2 R^n + dt_n (omega + 1)/omega^2 R^{n-k+1}.
   !<
   !< At a constant step omega = k - 1, and these are the fixed-step schemes, each coefficient computed with one rounding
   !< of the literal (3/4, 1/4, 3/2; 16/27, 11/27, 16/9, 4/9; 25/32, 7/32, 25/16, 5/16).
   integer(I4P), intent(in) :: k     !< Steps.
   integer(I4P), intent(in) :: p     !< Order, 2 or 3.
   real(R_P),    intent(in) :: omega !< Sum of the step ratios.
   type(lmm_coefficients)   :: c     !< Coefficients.

   c%k = k
   allocate(c%a(k), c%b(0:k))
   c%a = 0._R_P ; c%b = 0._R_P
   if (p == 2_I4P) then
      c%a(1) = (omega**2 - 1._R_P) / omega**2
      c%a(k) = c%a(k) + 1._R_P / omega**2
      c%b(1) = (omega + 1._R_P) / omega
   else
      c%a(1) = (omega + 1._R_P)**2 * (omega - 2._R_P) / omega**3
      c%a(k) = c%a(k) + (3._R_P * omega + 2._R_P) / omega**3
      c%b(1) = (omega + 1._R_P)**2 / omega**2
      c%b(k) = c%b(k) + (omega + 1._R_P) / omega**2
   endif
   endfunction lmm_ssp_vss

   pure function lmm_ssp_coefficient(c) result(cssp)
   !< The SSP coefficient of an explicit linear multistep scheme: min_j a_j / b_j over b_j > 0, every a_j and b_j
   !< non-negative and a_j > 0 where b_j > 0; 0 otherwise (not SSP).
   type(lmm_coefficients), intent(in) :: c    !< Coefficients.
   real(R_P)                          :: cssp !< SSP coefficient.
   integer(I4P)                       :: j    !< Level.

   cssp = 0._R_P
   if (c%k == 0_I4P) return
   if (any(c%a < 0._R_P) .or. any(c%b < 0._R_P) .or. c%b(0) /= 0._R_P) return
   cssp = huge(1._R_P)
   do j=1, c%k
      if (c%b(j) > 0._R_P) then
         if (c%a(j) <= 0._R_P) then
            cssp = 0._R_P
            return
         endif
         cssp = min(cssp, c%a(j) / c%b(j))
      endif
   enddo
   if (cssp == huge(1._R_P)) cssp = 0._R_P
   endfunction lmm_ssp_coefficient

   pure function lmm(scheme) result(c)
   !< The coefficients of a linear multistep scheme (the SSP ones at a constant step); k = 0 if the name is unknown.
   character(*), intent(in) :: scheme !< Scheme name.
   type(lmm_coefficients)   :: c      !< Coefficients.
   integer(I4P)             :: k, p   !< Steps, order.
   logical                  :: vss    !< Variable step.

   call lmm_ssp_family(scheme, k, p, vss)
   if (k > 0_I4P) then
      c = lmm_ssp_vss(k, p, real(k - 1_I4P, R_P))
      return
   endif
   k = ab_steps(scheme)
   if (k > 0_I4P) then
      c%k = k
      allocate(c%a(k), c%b(0:k))
      c%a = 0._R_P ; c%a(1) = 1._R_P
      c%b(0) = 0._R_P
      c%b(1:k) = ab_beta(k)
   elseif (bdf_steps(scheme) > 0_I4P) then ! u^{n+1} = sum_j a_j u^{n+1-j} + dt beta R^{n+1}
      k = bdf_steps(scheme)
      c%k = k
      allocate(c%a(k), c%b(0:k))
      c%b = 0._R_P
      call bdf_weights(k, c%a, c%b(0))
   elseif (abm_steps(scheme) > 0_I4P) then ! the corrector am-<k-1> over the predictor's k levels (b_k = 0)
      k = abm_steps(scheme)
      c%k = k
      allocate(c%a(k), c%b(0:k))
      c%a = 0._R_P ; c%a(1) = 1._R_P
      c%b = 0._R_P
      c%b(0:k-1) = am_beta(k - 1_I4P)
   elseif (am_steps(scheme) >= 0_I4P) then ! levels R^{n+1} .. R^{n+1-k}; am-0 keeps one level (b_1 = 0)
      k = am_steps(scheme)
      c%k = max(k, 1_I4P)
      allocate(c%a(c%k), c%b(0:c%k))
      c%a = 0._R_P ; c%a(1) = 1._R_P
      c%b = 0._R_P
      c%b(0:k) = am_beta(k)
   elseif (nystrom_steps(scheme) > 0_I4P) then ! u^{n+1} = u^{n-1} + dt sum_{j=1..k} b_j R^{n+1-j}
      k = nystrom_steps(scheme)
      c%k = k
      allocate(c%a(k), c%b(0:k))
      c%a = 0._R_P ; c%a(2) = 1._R_P
      c%b(0) = 0._R_P
      c%b(1:k) = nystrom_beta(k)
   elseif (milne_simpson_steps(scheme) > 0_I4P) then ! u^{n+1} = u^{n-1} + dt sum_{j=0..k} b_j R^{n+1-j}
      k = milne_simpson_steps(scheme)
      c%k = k
      allocate(c%a(k), c%b(0:k))
      c%a = 0._R_P ; c%a(2) = 1._R_P
      c%b(0:k) = milne_simpson_beta(k)
   elseif (trim(adjustl(scheme)) == 'leapfrog') then
      c%k = 2_I4P
      c%a = [0._R_P, 1._R_P]
      allocate(c%b(0:2))
      c%b = [0._R_P, 2._R_P, 0._R_P]
   endif
   endfunction lmm

   pure function ab_beta(k) result(b)
   !< The k-step Adams–Bashforth weights b_1..b_k (exact rationals, 40 digits).
   integer(I4P), intent(in) :: k    !< Steps, 1..AB_MAX_STEPS.
   real(R_P)                :: b(k) !< Weights.

   select case(k)
   case(1)
      b(1:1) = [1._R_P]
   case(2)
      b(1:2) = [1.500000000000000000000000000000000000000_R_P, -0.5000000000000000000000000000000000000000_R_P]
   case(3)
      b(1:3) = [1.916666666666666666666666666666666666667_R_P, -1.333333333333333333333333333333333333333_R_P, &
                  0.4166666666666666666666666666666666666667_R_P]
   case(4)
      b(1:4) = [2.291666666666666666666666666666666666667_R_P, -2.458333333333333333333333333333333333333_R_P, &
                  1.541666666666666666666666666666666666667_R_P, -0.3750000000000000000000000000000000000000_R_P]
   case(5)
      b(1:5) = [2.640277777777777777777777777777777777778_R_P, -3.852777777777777777777777777777777777778_R_P, &
                  3.633333333333333333333333333333333333333_R_P, -1.769444444444444444444444444444444444444_R_P, &
                  0.3486111111111111111111111111111111111111_R_P]
   case(6)
      b(1:6) = [2.970138888888888888888888888888888888889_R_P, -5.502083333333333333333333333333333333333_R_P, &
                  6.931944444444444444444444444444444444444_R_P, -5.068055555555555555555555555555555555556_R_P, &
                  1.997916666666666666666666666666666666667_R_P, -0.3298611111111111111111111111111111111111_R_P]
   case(7)
      b(1:7) = [3.285730820105820105820105820105820105820_R_P, -7.395634920634920634920634920634920634921_R_P, &
                  11.66582341269841269841269841269841269841_R_P, -11.37989417989417989417989417989417989418_R_P, &
                  6.731795634920634920634920634920634920635_R_P, -2.223412698412698412698412698412698412698_R_P, &
                  0.3155919312169312169312169312169312169312_R_P]
   case(8)
      b(1:8) = [3.589955357142857142857142857142857142857_R_P, -9.525206679894179894179894179894179894180_R_P, &
                  18.05453869047619047619047619047619047619_R_P, -22.02775297619047619047619047619047619048_R_P, &
                  17.37965443121693121693121693121693121693_R_P, -8.612127976190476190476190476190476190476_R_P, &
                  2.445163690476190476190476190476190476190_R_P, -0.3042245370370370370370370370370370370370_R_P]
   case(9)
      b(1:9) = [3.884823357583774250440917107583774250441_R_P, -11.88415068342151675485008818342151675485_R_P, &
                  26.31084270282186948853615520282186948854_R_P, -38.54036100088183421516754850088183421517_R_P, &
                  38.02041446208112874779541446208112874780_R_P, -25.12473600088183421516754850088183421517_R_P, &
                  10.70146770282186948853615520282186948854_R_P, -2.663168540564373897707231040564373897707_R_P, &
                  0.2948680004409171075837742504409171075838_R_P]
   case(10)
      b(1:10) = [4.171798804012345679012345679012345679012_R_P, -14.46692970127865961199294532627865961199_R_P, &
                  36.64195877425044091710758377425044091711_R_P, -62.64629850088183421516754850088183421517_R_P, &
                  74.17932071208112874779541446208112874780_R_P, -61.28364225088183421516754850088183421517_R_P, &
                  34.80740520282186948853615520282186948854_R_P, -12.99428461199294532627865961199294532628_R_P, &
                  2.877647018298059964726631393298059964727_R_P, -0.2869754464285714285714285714285714285714_R_P]
   case(11)
      b(1:11) = [4.451988400456282400726845171289615734060_R_P, -17.26882566571802682913794024905136016247_R_P, &
                  49.25049061422759339426006092672759339426_R_P, -96.26905007415424082090748757415424082091_R_P, &
                  133.0191359653078403078403078403078403078_R_P, -131.8914205547538880872214205547538880872_R_P, &
                  93.64722045604858104858104858104858104858_R_P, -46.61703618526535193201859868526535193202_R_P, &
                  15.48617885827521244187910854577521244188_R_P, -3.088871410867938645716423494201271979050_R_P, &
                  0.2801895964439367217144994922772700550478_R_P]
   case(12)
      b(1:12) = [4.726253940487881460103682325904548126770_R_P, -20.28574660606561648228314894981561648228_R_P, &
                  64.33509531596554165998610443054887499332_R_P, -141.5228641793680856180856180856180856181_R_P, &
                  223.5267641757355299021965688632355299022_R_P, -258.6021000493526535193201859868526535193_R_P, &
                  220.3578999506473464806798140131473464807_R_P, -137.1246643956930415263748597081930415264_R_P, &
                  60.73999296348905723905723905723905723906_R_P, -18.17347611260588691144246699802255357811_R_P, &
                  3.297110536791526374859708193041526374860_R_P, -0.2742655400315990593768371546149323927102_R_P]
   case(13)
      b(1:13) = [4.995282787261530234413832297430181028065_R_P, -23.51409276734940177400494860812321129781_R_P, &
                  82.09099920302636076445600255124064647874_R_P, -200.7092104695708159663186118212573239028_R_P, &
                  356.6960433286916731857208047684238160429_R_P, -471.6729466940824827729589634351539113444_R_P, &
                  468.9405543694988139432583877028321472766_R_P, -350.1955110404228707800136371564942993514_R_P, &
                  193.9092721164452005225814749624273433797_R_P, -77.35982240280861725967546073366179186285_R_P, &
                  21.05301442385234547932960631373329786028_R_P, -3.502611701315384351098636812922527208241_R_P, &
                  0.2690288467736487743101499715256329012943_R_P]
   case(14)
      b(1:14) = [5.259634135628136744208172779601351029922_R_P, -26.95066029611528640133137487634842132197_R_P, &
                  102.7104043756216685284145601605919066237_R_P, -276.3136961024202777674999897222119444342_R_P, &
                  545.7072574108153276886742495208103673712_R_P, -811.8931320419050608782751639894497037354_R_P, &
                  922.5674681665955847503466551085598704646_R_P, -803.8224248375196415871019045622220225395_R_P, &
                  534.1294574642677786278976755167231357708_R_P, -266.3710364849322717626289054860483431912_R_P, &
                  96.65750005670180728051098421468791839162_R_P, -24.12201687391069211505719442227378735315_R_P, &
                  3.705596375539533401636576239750842925446_R_P, -0.2643513483666065097943404821711700018578_R_P]
   case(15)
      b(1:15) = [5.519770531755737781145629470144461326119_R_P, -30.59256984190170091845576854395196546872_R_P, &
                  126.3828164232333628897231190000149435776_R_P, -371.0033442928670552127342250799040922498_R_P, &
                  806.1037899345439656630683967544637738641_R_P, -1332.686197089362336827063458456756516721_R_P, &
                  1703.757065737781498673529096809520089943_R_P, -1696.610536347446400356453266506176559087_R_P, &
                  1315.319055035453692551080117217683355249_R_P, -787.1641015323895477114171999533551561770_R_P, &
                  357.0540325804304452549051314483413248845_R_P, -118.8116650643574695602914297799659351688_R_P, &
                  27.37800842315122776294513507917387987935_R_P, -3.906260894153021026918734149774714148612_R_P, &
                  0.2601363961276010369374566905431102961967_R_P]
   case(16)
      b(1:16) = [5.776080028330126933659781984296975478633_R_P, -34.43721229051753820616805625623967775643_R_P, &
                  153.2953135635442239037091329860289295915_R_P, -487.6241652342141196066736190192980316437_R_P, &
                  1155.966252758585158844886578572645592046_R_P, -2102.383615302252961827063458456756516721_R_P, &
                  2986.586096092599207006862430142853423277_R_P, -3345.962146803640596785024695077605130515_R_P, &
                  2964.670665491647888979651545789111926678_R_P, -2069.993131887207256044750533286688489510_R_P, &
                  1126.751450793321070254905131448341324885_R_P, -468.6741278883986627421096115981477533506_R_P, &
                  143.9988293644982921568845290185678192733_R_P, -30.81875803446388204090474813578870016260_R_P, &
                  4.104778844743438324649744402830822583909_R_P, -0.2563094965743891525141525141525141525142_R_P]
   case default
      b = 0._R_P
   endselect
   endfunction ab_beta

   pure function am_beta(k) result(b)
   !< The k-step Adams–Moulton weights b_0..b_k, b_0 the implicit one (exact rationals, 40 digits).
   integer(I4P), intent(in) :: k      !< Steps, 0..AM_MAX_STEPS.
   real(R_P)                :: b(0:k) !< Weights.

   select case(k)
   case(0)
      b(0:0) = [1._R_P]
   case(1)
      b(0:1) = [0.5000000000000000000000000000000000000000_R_P, 0.5000000000000000000000000000000000000000_R_P]
   case(2)
      b(0:2) = [0.4166666666666666666666666666666666666667_R_P, 0.6666666666666666666666666666666666666667_R_P, &
                  -0.08333333333333333333333333333333333333333_R_P]
   case(3)
      b(0:3) = [0.3750000000000000000000000000000000000000_R_P, 0.7916666666666666666666666666666666666667_R_P, &
                  -0.2083333333333333333333333333333333333333_R_P, 0.04166666666666666666666666666666666666667_R_P]
   case(4)
      b(0:4) = [0.3486111111111111111111111111111111111111_R_P, 0.8972222222222222222222222222222222222222_R_P, &
                  -0.3666666666666666666666666666666666666667_R_P, 0.1472222222222222222222222222222222222222_R_P, &
                  -0.02638888888888888888888888888888888888889_R_P]
   case(5)
      b(0:5) = [0.3298611111111111111111111111111111111111_R_P, 0.9909722222222222222222222222222222222222_R_P, &
                  -0.5541666666666666666666666666666666666667_R_P, 0.3347222222222222222222222222222222222222_R_P, &
                  -0.1201388888888888888888888888888888888889_R_P, 0.01875000000000000000000000000000000000000_R_P]
   case(6)
      b(0:6) = [0.3155919312169312169312169312169312169312_R_P, 1.076587301587301587301587301587301587302_R_P, &
                  -0.7682043650793650793650793650793650793651_R_P, 0.6201058201058201058201058201058201058201_R_P, &
                  -0.3341765873015873015873015873015873015873_R_P, 0.1043650793650793650793650793650793650794_R_P, &
                  -0.01426917989417989417989417989417989417989_R_P]
   case(7)
      b(0:7) = [0.3042245370370370370370370370370370370370_R_P, 1.156159060846560846560846560846560846561_R_P, &
                  -1.006919642857142857142857142857142857143_R_P, 1.017964616402116402116402116402116402116_R_P, &
                  -0.7320353835978835978835978835978835978836_R_P, 0.3430803571428571428571428571428571428571_R_P, &
                  -0.09384093915343915343915343915343915343915_R_P, 0.01136739417989417989417989417989417989418_R_P]
   case(8)
      b(0:8) = [0.2948680004409171075837742504409171075838_R_P, 1.231011353615520282186948853615520282187_R_P, &
                  -1.268902667548500881834215167548500881834_R_P, 1.541930665784832451499118165784832451499_R_P, &
                  -1.386992945326278659611992945326278659612_R_P, 0.8670464065255731922398589065255731922399_R_P, &
                  -0.3558239638447971781305114638447971781305_R_P, 0.08621968694885361552028218694885361552028_R_P, &
                  -0.009356536596119929453262786596119929453263_R_P]
   case(9)
      b(0:9) = [0.2869754464285714285714285714285714285714_R_P, 1.302044339726631393298059964726631393298_R_P, &
                  -1.553034611992945326278659611992945326279_R_P, 2.204905202821869488536155202821869488536_R_P, &
                  -2.381454750881834215167548500881834215168_R_P, 1.861508212081128747795414462081128747795_R_P, &
                  -1.018798500881834215167548500881834215168_R_P, 0.3703516313932980599647266313932980599647_R_P, &
                  -0.08038952270723104056437389770723104056437_R_P, 0.007892554012345679012345679012345679012346_R_P]
   case(10)
      b(0:10) = [0.2801895964439367217144994922772700550478_R_P, 1.369902839572978461867350756239645128534_R_P, &
                  -1.858397861301507134840468173801507134840_R_P, 3.019207200978034311367644700978034311368_R_P, &
                  -3.806483247655122655122655122655122655123_R_P, 3.571542408209074875741542408209074875742_R_P, &
                  -2.443826997655122655122655122655122655123_R_P, 1.184653629549462882796216129549462882796_R_P, &
                  -0.3857527720157928491261824595157928491262_R_P, 0.07575105385869274758163647052535941424830_R_P, &
                  -0.006785849984634706856929079151301373523596_R_P]
   case(11)
      b(0:11) = [0.2742655400315990593768371546149323927102_R_P, 1.435067460108692747581636470525359414248_R_P, &
                  -2.184220963980078563411896745230078563412_R_P, 3.996676509013748597081930415263748597082_R_P, &
                  -5.761421863726551226551226551226551226551_R_P, 6.308456470709074875741542408209074875742_R_P, &
                  -5.180741060155122655122655122655122655123_R_P, 3.139592245620891454224787558120891454225_R_P, &
                  -1.363222080051507134840468173801507134840_R_P, 0.4015741565372641761530650419539308428197_R_P, &
                  -0.07195047052034899257121479343701565923788_R_P, 0.005924056412337662337662337662337662337662_R_P]
   case(12)
      b(0:12) = [0.2690288467736487743101499715256329012943_R_P, 1.497907779204096168381882667596953311239_R_P, &
                  -2.529842719004797377813250829123844996861_R_P, 5.148749025762811311753110694909636708579_R_P, &
                  -8.353585026411942334561382180429799477419_R_P, 10.45591753100570064855779141493427207713_R_P, &
                  -10.01944563050118605674161229716785272341_R_P, 7.287053305917517227041036564846088655612_R_P, &
                  -3.955385242736898242850623803004755385708_R_P, 1.553646673286326890824245321599818954316_R_P, &
                  -0.4175722255450678069725688773307820926869_R_P, 0.06876437550774108313790853473393155932838_R_P, &
                  -0.005236693257950285066687183089299491415894_R_P]
   case(13)
      b(0:13) = [0.2643513483666065097943404821711700018578_R_P, 1.558715258495645607087406029204971003913_R_P, &
                  -2.894687594754094010046390998771951152904_R_P, 6.486513570176898963274624650286025947402_R_P, &
                  -11.69799638744716146336516706887077257448_R_P, 16.47585798086909508040460421412802365183_R_P, &
                  -18.04603289698571196587069602942618815635_R_P, 15.31364057240204313617012029710442408855_R_P, &
                  -9.975325692600292674697436602198506960412_R_P, 4.898058034321546019628030210040792051374_R_P, &
                  -1.755336769959155458494082832707171331510_R_P, 0.4336092512570377153710487043820377153710_R_P, &
                  -0.06604417254949972377221054469731718408967_R_P, 0.004677498407042264515809489354462899436444_R_P]
   case(14)
      b(0:14) = [0.2601363961276010369374566905431102961967_R_P, 1.617724589841722227083779111997806883168_R_P, &
                  -3.278248248503592040022816036925384368065_R_P, 8.020756185174891083180324802899758808048_R_P, &
                  -15.91716357869163979310584248855853794125_R_P, 24.91419236335805173988595505350355438539_R_P, &
                  -30.70353447071914695509272228848948425668_R_P, 29.77935665666882598099529316460533391750_R_P, &
                  -22.63282726633372766391946286126180306074_R_P, 13.33639241681050267910938104941632278493_R_P, &
                  -5.974503961203633788234758252394936698288_R_P, 1.967851866255029835276748856995770576017_R_P, &
                  -0.4496048262989977537486355828507503992513_R_P, 0.06368682975311888451218257214729877869208_R_P, &
                  -0.004214952239005472856883791628059705661117_R_P]
   case(15)
      b(0:15) = [0.2563094965743891525141525141525141525142_R_P, 1.675128083139900493433341757856749038407_R_P, &
                  -3.680072701590839904469754557937979454734_R_P, 9.761995481886298495783725060621004183614_R_P, &
                  -21.14088146882586203091604326172227406795_R_P, 36.40637172165334066306839675446377386413_R_P, &
                  -49.85716673454462849373012512342318338791_R_P, 54.40545528158730224495766823809151851480_R_P, &
                  -47.25892589125220392788183793474798765804_R_P, 32.49002468063598421774678388435002191616_R_P, &
                  -17.46668331949892271141719995335515617703_R_P, 7.191569756389252073086949630159506702717_R_P, &
                  -2.190844123010405166352035840571995774818_R_P, 0.4655112828403667489591210931598938653612_R_P, &
                  -0.06161844553718373920644643748700186089957_R_P, 0.003826899553211884423304176390596143682563_R_P]
   case default
      b = 0._R_P
   endselect
   endfunction am_beta

   pure function nystrom_beta(k) result(b)
   !< The weights b_1..b_k of `nystrom-<k>`, u^{n+1} = u^{n-1} + dt sum_j b_j R^{n+1-j} (exact rationals, 40 digits:
   !< notes/multistep-check.py --fortran nystrom).
   integer(I4P), intent(in) :: k      !< Steps, 3..NYSTROM_MAX_STEPS.
   real(R_P)                :: b(1:k) !< Weights.

   select case(k)
   case(3)
      b(1:3) = [2.333333333333333333333333333333333333333_R_P, -0.6666666666666666666666666666666666666667_R_P, &
                0.3333333333333333333333333333333333333333_R_P]
   case(4)
      b(1:4) = [2.666666666666666666666666666666666666667_R_P, -1.666666666666666666666666666666666666667_R_P, &
                1.333333333333333333333333333333333333333_R_P, -0.3333333333333333333333333333333333333333_R_P]
   case(5)
      b(1:5) = [2.988888888888888888888888888888888888889_R_P, -2.955555555555555555555555555555555555556_R_P, &
                3.266666666666666666666666666666666666667_R_P, -1.622222222222222222222222222222222222222_R_P, &
                0.3222222222222222222222222222222222222222_R_P]
   case(6)
      b(1:6) = [3.300000000000000000000000000000000000000_R_P, -4.511111111111111111111111111111111111111_R_P, &
                6.377777777777777777777777777777777777778_R_P, -4.733333333333333333333333333333333333333_R_P, &
                1.877777777777777777777777777777777777778_R_P, -0.3111111111111111111111111111111111111111_R_P]
   case(7)
      b(1:7) = [3.601322751322751322751322751322751322751_R_P, -6.319047619047619047619047619047619047619_R_P, &
                10.89761904761904761904761904761904761905_R_P, -10.75978835978835978835978835978835978836_R_P, &
                6.397619047619047619047619047619047619048_R_P, -2.119047619047619047619047619047619047619_R_P, &
                0.3013227513227513227513227513227513227513_R_P]
   case(8)
      b(1:8) = [3.894179894179894179894179894179894179894_R_P, -8.369047619047619047619047619047619047619_R_P, &
                17.04761904761904761904761904761904761905_R_P, -21.00978835978835978835978835978835978836_R_P, &
                16.64761904761904761904761904761904761905_R_P, -8.269047619047619047619047619047619047619_R_P, &
                2.351322751322751322751322751322751322751_R_P, -0.2928571428571428571428571428571428571429_R_P]
   case(9)
      b(1:9) = [4.179691358024691358024691358024691358025_R_P, -10.65313932980599647266313932980599647266_R_P, &
                25.04194003527336860670194003527336860670_R_P, -36.99843033509700176366843033509700176367_R_P, &
                36.63342151675485008818342151675485008818_R_P, -24.25768959435626102292768959435626102293_R_P, &
                10.34564373897707231040564373897707231041_R_P, -2.576948853615520282186948853615520282187_R_P, &
                0.2855114638447971781305114638447971781305_R_P]
   case(10)
      b(1:10) = [4.458774250440917107583774250440917107584_R_P, -13.16488536155202821869488536155202821869_R_P, &
                 35.08892416225749559082892416225749559083_R_P, -60.44139329805996472663139329805996472663_R_P, &
                 71.79786596119929453262786596119929453263_R_P, -59.42213403880070546737213403880070546737_R_P, &
                 33.78860670194003527336860670194003527337_R_P, -12.62393298059964726631393298059964726631_R_P, &
                 2.797257495590828924162257495590828924162_R_P, -0.2790828924162257495590828924162257495591_R_P]
   case(11)
      b(1:11) = [4.732177996900219122441344663566885789108_R_P, -15.89892282614504836727058949281171503394_R_P, &
                 47.39209275292608625941959275292608625942_R_P, -93.24984287317620650953984287317620650954_R_P, &
                 129.2126527176527176527176527176527176527_R_P, -128.3198781465448132114798781465448132115_R_P, &
                 91.20339345839345839345839345839345839346_R_P, -45.43238255571588904922238255571588904922_R_P, &
                 15.10042608625941959275292608625941959275_R_P, -3.013120357009245898134787023675912564801_R_P, &
                 0.2734037464593020148575704131259686815242_R_P]
   case(12)
      b(1:12) = [5.000519480519480519480519480519480519481_R_P, -18.85067914595692373470151247929025706803_R_P, &
                 62.15087435198546309657420768531879642991_R_P, -137.5261876703543370210036876703543370210_R_P, &
                 217.7653423120089786756453423120089786756_R_P, -252.2936435786435786435786435786435786436_R_P, &
                 215.1771588904922238255571588904922238256_R_P, -133.9850721500721500721500721500721500722_R_P, &
                 59.37677088343755010421677088343755010422_R_P, -17.77190195606862273528940195606862273529_R_P, &
                 3.225160066271177382288493399604510715622_R_P, -0.2683414836192613970391748169525947303725_R_P]
   case(13)
      b(1:13) = [5.264311634035179008723982268955813929359_R_P, -22.01618498814530560562306594052625798658_R_P, &
                 79.56115648402156338664275172211680148188_R_P, -195.5604614438080046545655011263476871942_R_P, &
                 348.3424583022797308511594225879940165654_R_P, -461.2170291630767821244011720202196392673_R_P, &
                 458.9211087389976278865167754056642945532_R_P, -342.9084577345053535529726005916482106958_R_P, &
                 189.9538868737083022797308511594225879940_R_P, -75.80617572952229036885121541206197290853_R_P, &
                 20.63544219830727767235703743640251576760_R_P, -3.433847325807643267960728278188595648913_R_P, &
                 0.2637921535156984892434627884363334098784_R_P]
   case(14)
      b(1:14) = [5.523985483994743254002513261772521031780_R_P, -25.39194503761964079424396884714345031805_R_P, &
                 99.81571678086757451836816916181995547075_R_P, -269.8271825322433788042253650719259184868_R_P, &
                 534.0092610233681662253090824519395947967_R_P, -795.4172740610359657978705597753216800836_R_P, &
                 904.5214352696098727844759590791336823083_R_P, -788.5087842651175984509317842651175984509_R_P, &
                 524.1541317716674859532002389145246288103_R_P, -261.4729784506107257430008752760075511398_R_P, &
                 94.90216328674265182201690138198074706011_R_P, -23.68840762265365439968614571789174963778_R_P, &
                 3.639552202990033677864365695053525741356_R_P, -0.2596738499595642452785309928167071024214_R_P]
   case(15)
      b(1:15) = [5.779906927883338818083086160687571622316_R_P, -28.97484525205997869137198943195415858555_R_P, &
                 123.1045681747297708497003029630895592095_R_P, -362.9825881076921641295539002770043334417_R_P, &
                 790.1866263558523258699625542659052359229_R_P, -1307.772004726004285087177503403252962336_R_P, &
                 1673.053531267062351718436374521030605687_R_P, -1666.831179690777574375457973341571225169_R_P, &
                 1292.686227769119964887160654356421552189_R_P, -773.8277091155790450323078189039388333921_R_P, &
                 351.0795286192268114666703731959463881862_R_P, -116.8438131981024397250146809229701645927_R_P, &
                 26.92840359685223000919649949632312948010_R_P, -3.842574064399902142406551577627415369920_R_P, &
                 0.2559214438885955640805728989150505905356_R_P]
   case(16)
      b(1:16) = [6.032389524904516086173934498449489631147_R_P, -32.76208420737763771273471449838292871803_R_P, &
                 149.6152408619533839992393784280909501368_R_P, -477.8621697523278211108898939586770274601_R_P, &
                 1134.825371289759296813970535310923317978_R_P, -2065.977243580599621163995061702292742857_R_P, &
                 2936.728929358054578513132305019430239889_R_P, -3291.556691522053294540067026839513612000_R_P, &
                 2917.411739600395685051769707854363939020_R_P, -2037.503107206571271827003749402338467594_R_P, &
                 1109.284767473822147543487931494986168708_R_P, -461.4825581320094106690226619679882466479_R_P, &
                 141.8079852414878869905324931779958234985_R_P, -30.35324675162351529194562704262880629724_R_P, &
                 4.043160399206254585443297965343820723009_R_P, -0.2524825970211772680908483377619180088316_R_P]
   endselect
   endfunction nystrom_beta

   pure function milne_simpson_beta(k) result(b)
   !< The weights b_0..b_k of `milne-simpson-<k>`, u^{n+1} = u^{n-1} + dt sum_j b_j R^{n+1-j}, b_0 the implicit one
   !< (exact rationals, 40 digits: notes/multistep-check.py --fortran milne-simpson).
   integer(I4P), intent(in) :: k      !< Backward differences, 2 or 4..MILNE_SIMPSON_MAX_STEPS.
   real(R_P)                :: b(0:k) !< Weights.

   select case(k)
   case(2)
      b(0:2) = [0.3333333333333333333333333333333333333333_R_P, 1.333333333333333333333333333333333333333_R_P, &
                0.3333333333333333333333333333333333333333_R_P]
   case(4)
      b(0:4) = [0.3222222222222222222222222222222222222222_R_P, 1.377777777777777777777777777777777777778_R_P, &
                0.2666666666666666666666666666666666666667_R_P, 0.04444444444444444444444444444444444444444_R_P, &
                -0.01111111111111111111111111111111111111111_R_P]
   case(5)
      b(0:5) = [0.3111111111111111111111111111111111111111_R_P, 1.433333333333333333333333333333333333333_R_P, &
                0.1555555555555555555555555555555555555556_R_P, 0.1555555555555555555555555555555555555556_R_P, &
                -0.06666666666666666666666666666666666666667_R_P, 0.01111111111111111111111111111111111111111_R_P]
   case(6)
      b(0:6) = [0.3013227513227513227513227513227513227513_R_P, 1.492063492063492063492063492063492063492_R_P, &
                0.008730158730158730158730158730158730158730_R_P, 0.3513227513227513227513227513227513227513_R_P, &
                -0.2134920634920634920634920634920634920635_R_P, 0.06984126984126984126984126984126984126984_R_P, &
                -0.009788359788359788359788359788359788359788_R_P]
   case(7)
      b(0:7) = [0.2928571428571428571428571428571428571429_R_P, 1.551322751322751322751322751322751322751_R_P, &
                -0.1690476190476190476190476190476190476190_R_P, 0.6476190476190476190476190476190476190476_R_P, &
                -0.5097883597883597883597883597883597883598_R_P, 0.2476190476190476190476190476190476190476_R_P, &
                -0.06904761904761904761904761904761904761905_R_P, 0.008465608465608465608465608465608465608466_R_P]
   case(8)
      b(0:8) = [0.2855114638447971781305114638447971781305_R_P, 1.610088183421516754850088183421516754850_R_P, &
                -0.3747266313932980599647266313932980599647_R_P, 1.058977072310405643738977072310405643739_R_P, &
                -1.023985890652557319223985890652557319224_R_P, 0.6589770723104056437389770723104056437390_R_P, &
                -0.2747266313932980599647266313932980599647_R_P, 0.06723104056437389770723104056437389770723_R_P, &
                -0.007345679012345679012345679012345679012346_R_P]
   case(9)
      b(0:9) = [0.2790828924162257495590828924162257495591_R_P, 1.667945326278659611992945326278659611993_R_P, &
                -0.6061552028218694885361552028218694885362_R_P, 1.598977072310405643738977072310405643739_R_P, &
                -1.833985890652557319223985890652557319224_R_P, 1.468977072310405643738977072310405643739_R_P, &
                -0.8147266313932980599647266313932980599647_R_P, 0.2986596119929453262786596119929453262787_R_P, &
                -0.06520282186948853615520282186948853615520_R_P, 0.006428571428571428571428571428571428571429_R_P]
   case(10)
      b(0:10) = [0.2734037464593020148575704131259686815242_R_P, 1.724736785847896959008070119181230292341_R_P, &
                 -0.8617167708834375501042167708834375501042_R_P, 2.280474587141253807920474587141253807920_R_P, &
                 -3.026606541606541606541606541606541606542_R_P, 2.900121853455186788520121853455186788520_R_P, &
                 -2.007347282347282347282347282347282347282_R_P, 0.9801571268237934904601571268237934904602_R_P, &
                 -0.3207643899310565977232643899310565977233_R_P, 0.06322003099780877558655336433114210891989_R_P, &
                 -0.005679145956923734701512479290257068034846_R_P]
   case(11)
      b(0:11) = [0.2683414836192613970391748169525947303725_R_P, 1.780421677088343755010421677088343755010_R_P, &
                 -1.140141227085671530115974560419004863449_R_P, 3.115747955747955747955747955747955747956_R_P, &
                 -4.697153278819945486612153278819945486612_R_P, 5.238887285553952220618887285553952220619_R_P, &
                 -4.346112714446047779381112714446047779381_R_P, 2.650703864037197370530703864037197370531_R_P, &
                 -1.156037758537758537758537758537758537759_R_P, 0.3416444872000427555983111538667094222650_R_P, &
                 -0.06136403719737053070386403719737053070386_R_P, 0.005062262840040617818395596173373951151729_R_P]
   case(12)
      b(0:12) = [0.2637921535156984892434627884363334098784_R_P, 1.835013638331098648558966019283479600940_R_P, &
                 -1.440397013920823444632968442492252016062_R_P, 4.116600578531795463012394229325446256663_R_P, &
                 -6.949071680083584845489607394369299131204_R_P, 8.841956727575775194822813870432918051966_R_P, &
                 -8.549693730138174582619027063471507915952_R_P, 6.253773306059020344734630448916163201877_R_P, &
                 -3.407956159801397896635991874087112182350_R_P, 1.342497109983882470654957427444199930972_R_P, &
                 -0.3616198240325224452208579192706176833161_R_P, 0.05965422408279551136693993836850979708123_R_P, &
                 -0.004549330103562907795712028516261320494125_R_P]
   case(13)
      b(0:13) = [0.2596738499595642452785309928167071024214_R_P, 1.888551584560843820103079362338621597881_R_P, &
                 -1.761624691299294473897648500823103997707_R_P, 5.294435395586189236982887776538570189364_R_P, &
                 -9.893658722719569280415841262402108962956_R_P, 14.14221340432054717769003483289197574912_R_P, &
                 -15.61670263246453722644198834675025151216_R_P, 13.32078220838538298855759173219490679808_R_P, &
                 -8.708212836546169879503212836546169879503_R_P, 4.287084152619866905581191295477009762724_R_P, &
                 -1.539454641086916219191351466483741616017_R_P, 0.3808819014612665406316199966993617787269_R_P, &
                 -0.05808727633330807933982537157140331743506_R_P, 0.004118303556134243964931795619626307456995_R_P]
   case(14)
      b(0:14) = [0.2559214438885955640805728989150505905356_R_P, 1.941085269554405356874492676961812764282_R_P, &
                 -2.103093643757444462911835045873846579314_R_P, 6.660311205418789193039633956741540515791_R_P, &
                 -13.64981719975921915957189325796027736063_R_P, 21.65453035839984693600213882400831254447_R_P, &
                 -26.88517806358348686391014433342475670518_R_P, 26.19903984394989685994977000268005559011_R_P, &
                 -19.97668826766511951697136882322067507253_R_P, 11.79940110669916666389329528659334655807_R_P, &
                 -5.295613118126566098347403462041910013691_R_P, 1.746757711293866496688366176902332105154_R_P, &
                 -0.3995562287914580683540119166221458990418_R_P, 0.05665198854969578073634511024281747385804_R_P, &
                 -0.003752406070968681197958093901656511885789_R_P]
   case(15)
      b(0:15) = [0.2524825970211772680908483377619180088316_R_P, 1.992667972565679796720361094258801489842_R_P, &
                 -2.464172564836365541832913966952767658235_R_P, 8.224986530094113868364309281416865191116_R_P, &
                 -18.34384317378519318554591923198625138660_R_P, 31.98138750125698979314499596686545540161_R_P, &
                 -44.09660663501205829248157290485332813375_R_P, 48.32801943578663155382732102308821885541_R_P, &
                 -42.10566785950185421084891984362883833783_R_P, 29.01082967812773809246472385802191798664_R_P, &
                 -15.62247026098370895549026060489905287083_R_P, 6.440783685319840522662392150928306131128_R_P, &
                 -1.964231553466782743678687241297470574367_R_P, 0.4177309096286168596574240313217385527791_R_P, &
                 -0.05533510908224312104382651119864523744594_R_P, 0.003438846867418295989724561153132581704010_R_P]
   endselect
   endfunction milne_simpson_beta

   pure subroutine bdf_weights(k, a, beta)
   !< The k-step BDF weights a_1..a_k and beta (exact rationals, 40 digits).
   integer(I4P), intent(in)  :: k    !< Steps, 1..BDF_MAX_STEPS.
   real(R_P),    intent(out) :: a(k) !< Solution weights.
   real(R_P),    intent(out) :: beta !< The implicit weight.

   select case(k)
   case(1)
      a(1:1) = [1._R_P]
      beta = 1._R_P
   case(2)
      a(1:2) = [1.333333333333333333333333333333333333333_R_P, -0.3333333333333333333333333333333333333333_R_P]
      beta = 0.6666666666666666666666666666666666666667_R_P
   case(3)
      a(1:3) = [1.636363636363636363636363636363636363636_R_P, -0.8181818181818181818181818181818181818182_R_P, &
                  0.1818181818181818181818181818181818181818_R_P]
      beta = 0.5454545454545454545454545454545454545455_R_P
   case(4)
      a(1:4) = [1.920000000000000000000000000000000000000_R_P, -1.440000000000000000000000000000000000000_R_P, &
                  0.6400000000000000000000000000000000000000_R_P, -0.1200000000000000000000000000000000000000_R_P]
      beta = 0.4800000000000000000000000000000000000000_R_P
   case(5)
      a(1:5) = [2.189781021897810218978102189781021897810_R_P, -2.189781021897810218978102189781021897810_R_P, &
                  1.459854014598540145985401459854014598540_R_P, -0.5474452554744525547445255474452554744526_R_P, &
                  0.08759124087591240875912408759124087591241_R_P]
      beta = 0.4379562043795620437956204379562043795620_R_P
   case(6)
      a(1:6) = [2.448979591836734693877551020408163265306_R_P, -3.061224489795918367346938775510204081633_R_P, &
                  2.721088435374149659863945578231292517007_R_P, -1.530612244897959183673469387755102040816_R_P, &
                  0.4897959183673469387755102040816326530612_R_P, -0.06802721088435374149659863945578231292517_R_P]
      beta = 0.4081632653061224489795918367346938775510_R_P
   case default
      a = 0._R_P ; beta = 0._R_P
   endselect
   endsubroutine bdf_weights

   pure subroutine lmm_history(c, ms, mr)
   !< The history a step of the scheme reads besides U^n and R^n: the solution levels U^{n-1} .. U^{n-ms} (ms, the
   !< last j with a(j+1) /= 0) and the residual levels R^{n-1} .. R^{n-mr} (mr, the last j with b(j+1) /= 0).
   type(lmm_coefficients), intent(in)  :: c  !< Coefficients.
   integer(I4P),           intent(out) :: ms !< Solution levels.
   integer(I4P),           intent(out) :: mr !< Residual levels.
   integer(I4P)                        :: j  !< Level.

   ms = 0_I4P ; mr = 0_I4P
   do j=1, c%k - 1
      if (c%a(j+1) /= 0._R_P) ms = j
      if (c%b(j+1) /= 0._R_P) mr = j
   enddo
   endsubroutine lmm_history

   pure subroutine msrk_history(m, ms, mr)
   !< The history a step of a multistep-multistage scheme reads besides U^n and R^n: ms solution levels (the last j
   !< with d(:,j) or q(j) /= 0) and mr residual levels (the last j with ah(:,j) or bh(j) /= 0).
   type(msrk_coefficients), intent(in)  :: m  !< Coefficients.
   integer(I4P),            intent(out) :: ms !< Solution levels.
   integer(I4P),            intent(out) :: mr !< Residual levels.
   integer(I4P)                         :: j  !< Level.

   ms = 0_I4P ; mr = 0_I4P
   do j=1, m%steps - 1
      if (any(m%d(:,j) /= 0._R_P) .or. m%q(j) /= 0._R_P) ms = j
      if (any(m%ah(:,j) /= 0._R_P) .or. m%bh(j) /= 0._R_P) mr = j
   enddo
   endsubroutine msrk_history

   pure function multistep_registers(scheme) result(n)
   !< The registers of a multistep scheme in the stepper's multistep form (selah_storage, FORM_MULTISTEP): the stage
   !< registers of its start-up scheme (a stage state and s - 1 stage residuals, none for a one-stage start-up), the
   !< residual ring (R^n and the mr residual levels) and the solution ring (the ms solution levels); -1 for a name
   !< that is no multistep scheme of that form.
   character(*), intent(in) :: scheme !< Scheme name.
   integer(I4P)             :: n      !< Registers.
   type(lmm_coefficients)   :: c      !< Coefficients.
   type(butcher_tableau)    :: bt     !< The start-up scheme.
   integer(I4P)             :: ms, mr !< History levels.
   character(:), allocatable :: st    !< The start-up scheme's name.

   type(msrk_coefficients)  :: m      !< A multistep-multistage scheme.
   integer(I4P)             :: s      !< Its stages (1 for a linear multistep scheme).
   integer(I4P)             :: nfix   !< The stage registers.
   logical                  :: implicit !< An implicit scheme (fixed-point stages).

   type(imex_lmm_coefficients) :: ci  !< An IMEX multistep scheme.
   integer(I4P)             :: mi     !< Its implicit ring (-1: none).

   n = -1_I4P
   if (multistep_order(scheme) == 0_I4P) return
   ci = imex_lmm(scheme)
   if (ci%k > 0_I4P) then ! E and two stage registers, the rings, the start-up pair's own registers (2 s + 2)
      call imex_lmm_history(ci, ms, mr, mi)
      n = 3_I4P + mr + 1_I4P + ms
      if (mi >= 0_I4P) n = n + mr + 1_I4P
      st = imex_lmm_starter(scheme)
      if (len(st) > 0) then
         bt = butcher(st)
         n = n + 2_I4P * bt%stages + 2_I4P
      endif
      return
   endif
   m = msrk(scheme)
   implicit = .false.
   if (m%steps > 0_I4P) then
      call msrk_history(m, ms, mr)
      s = m%stages
   else
      c = lmm(scheme)
      implicit = c%b(0) /= 0._R_P
      call fixed_point_history(c, multistep_predictor(scheme), ms, mr)
      s = 1_I4P
   endif
   st = multistep_starter(scheme)
   if (len(st) > 0) then
      bt = butcher(st)
      s = max(s, bt%stages)
   endif
   nfix = 0_I4P
   if (s > 1_I4P) nfix = s ! the stage state and the residuals of stages 2..s
   if (implicit) nfix = max(nfix, 3_I4P) ! the fixed-point stages: two stage registers (state, residual) and E
   n = mr + 1_I4P + ms + nfix
   endfunction multistep_registers

   pure subroutine fixed_point_history(c, cp, ms, mr)
   !< The history of a scheme and its predictor (cp%k = 0: none): the levels either reads (lmm_history).
   type(lmm_coefficients), intent(in)  :: c      !< Coefficients.
   type(lmm_coefficients), intent(in)  :: cp     !< The predictor's.
   integer(I4P),           intent(out) :: ms, mr !< Solution and residual levels.
   integer(I4P)                        :: ps, pr !< The predictor's.

   call lmm_history(c, ms, mr)
   if (cp%k > 0_I4P) then
      call lmm_history(cp, ps, pr)
      ms = max(ms, ps) ; mr = max(mr, pr)
   endif
   endsubroutine fixed_point_history

   pure function multistep_predictor(scheme) result(cp)
   !< The predictor of an implicit multistep scheme run by fixed-point stages: the explicit scheme whose step is the
   !< first iterate (k = 0: none, the iterations start from U^n).
   character(*), intent(in) :: scheme !< Scheme name.
   type(lmm_coefficients)   :: cp     !< The predictor's coefficients, k = 0 if none.

   character(:), allocatable :: name  !< Trimmed name.
   integer(I4P)             :: k      !< Steps.

   cp%k = 0_I4P
   k = 0_I4P
   name = trim(adjustl(scheme))
   k = abm_steps(name)
   if (k > 0_I4P) cp = lmm(ab_name(k)) ! abm-<k>: the k-step Adams–Bashforth scheme
   endfunction multistep_predictor

   pure function multistep_iterations(scheme) result(m)
   !< The default fixed-point iterations of an implicit multistep scheme (0 for an explicit one): the fewest that keep
   !< its order. From U^n each iteration gains one order (the iterate's error is O(dt) times the previous one's):
   !< `am-<k>` (order k + 1) needs k + 1, `bdf-<k>` (order k) k; `abm-<k>` starts from its predictor, `ab-<k>`, which
   !< has the order: 1 (PEC).
   !< FOODIE's default is 1 for every family (`iterations=1` reproduces it).
   character(*), intent(in) :: scheme !< Scheme name.
   integer(I4P)             :: m      !< Iterations.

   m = 0_I4P
   if (am_steps(scheme) >= 0_I4P) m = am_steps(scheme) + 1_I4P
   if (abm_steps(scheme) > 0_I4P) m = 1_I4P ! the predictor has the order: one correction (PEC) keeps it
   if (bdf_steps(scheme) > 0_I4P) m = bdf_steps(scheme)
   if (milne_simpson_steps(scheme) > 0_I4P) m = multistep_order(scheme) ! from U^n: one order per iteration
   if (any(trim(adjustl(scheme)) == IMEX_LMM_SCHEMES)) m = multistep_order(scheme) ! the implicit part's fixed point
   endfunction multistep_iterations

   pure function multistep_order(scheme) result(p)
   !< The order of a multistep scheme of the stepper's multistep form; 0 for any other name.
   character(*), intent(in) :: scheme !< Scheme name.
   integer(I4P)             :: p      !< Order.
   integer(I4P)             :: k      !< Steps.
   logical                  :: vss    !< Variable step.

   type(msrk_coefficients)  :: m      !< A multistep-multistage scheme.
   type(imex_lmm_coefficients) :: ci  !< An IMEX multistep scheme.

   ci = imex_lmm(scheme)
   p = ci%order
   if (p > 0_I4P) return
   p = ab_steps(scheme)
   if (p > 0_I4P) return
   p = am_steps(scheme) + 1_I4P
   if (p > 0_I4P) return
   p = abm_steps(scheme)
   if (p > 0_I4P) return
   p = bdf_steps(scheme)
   if (p > 0_I4P) return
   p = nystrom_steps(scheme)
   if (p > 0_I4P) return
   p = milne_simpson_steps(scheme)
   if (p > 0_I4P) then
      p = merge(4_I4P, p + 1_I4P, p == 2_I4P) ! Simpson's rule: order 4 (its b_3 vanishes)
      return
   endif
   call lmm_ssp_family(scheme, k, p, vss)
   if (p > 0_I4P) return
   m = msrk(scheme)
   p = m%order
   endfunction multistep_order

   pure function multistep_starter(scheme) result(name)
   !< The built-in start-up of a multistep scheme of order p (D8 of #10): `starter_for_order(max(p - 1, 1), ssp)`,
   !< ssp when the scheme is SSP (the LMM_SSP_SCHEMES); '' when the catalogue has no explicit Runge–Kutta scheme of
   !< that order (p > 11): the caller writes the history.
   character(*), intent(in)  :: scheme !< Scheme name.
   character(:), allocatable :: name   !< The start-up scheme, '' if none.

   name = starter_for_order(max(multistep_order(scheme) - 1_I4P, 1_I4P), &
                            any(trim(adjustl(scheme)) == LMM_SSP_SCHEMES) .or. &
                            any(trim(adjustl(scheme)) == MSRK_SSP_SCHEMES))
   endfunction multistep_starter

   pure function starter_for_order(r, ssp) result(name)
   !< The catalogue's explicit Runge–Kutta scheme of fewest stages with order >= r: euler, ssp-22, ssp-33, rk4
   !< (ssp: ssp-54), cash-karp-54, calvo-65, feagin-108 (orders 7 to 10); '' for r > 10. No explicit Runge–Kutta scheme
   !< is SSP past order 4: ssp asks for the SSP one up to order 4 and is ignored beyond.
   integer(I4P), intent(in)  :: r    !< Order needed.
   logical,      intent(in)  :: ssp  !< Strong stability preserving, if the order allows.
   character(:), allocatable :: name !< Scheme, '' if none.

   select case(r)
   case(:1)
      name = SCHEME_EULER
   case(2)
      name = SCHEME_SSP_22
   case(3)
      name = SCHEME_SSP_33
   case(4)
      if (ssp) then
         name = SCHEME_SSP_54
      else
         name = SCHEME_RK4
      endif
   case(5)
      name = SCHEME_CASH_KARP_54
   case(6)
      name = SCHEME_CALVO_65
   case(7:10)
      name = SCHEME_FEAGIN_108
   case default
      name = ''
   endselect
   endfunction starter_for_order

   pure function imex_lmm(scheme) result(c)
   !< The coefficients of an IMEX linear multistep scheme (Ascher, Ruuth & Wetton 1995, SIAM J. Numer. Anal. 32, 797,
   !< their (2.4)-(2.9) divided by the weight of U^{n+1}); k = 0 for any other name. SBDF-k: BDF-k for R^I, R^E
   !< extrapolated from U^n .. U^{n+1-k} (g(j >= 1) = 0); CNAB: trapezoidal R^I, AB2 R^E; MCNAB: R^I weights 9/16,
   !< 3/8, 1/16; CNLF: the leapfrog on R^E, the trapezoidal rule over 2 dt on R^I.
   character(*), intent(in)    :: scheme !< Scheme name.
   type(imex_lmm_coefficients) :: c      !< Coefficients.
   real(R_P)                   :: a(4), b(4), g(0:4) !< Typed weights.
   integer(I4P)                :: k, p   !< Steps, order.

   a = 0._R_P ; b = 0._R_P ; g = 0._R_P ; k = 0_I4P ; p = 0_I4P
   select case(trim(adjustl(scheme)))
   case(SCHEME_SBDF_1) ! U^{n+1} - U^n = dt (R^E_n + R^I_{n+1})
      k = 1 ; p = 1 ; a(1) = 1._R_P ; b(1) = 1._R_P ; g(0) = 1._R_P
   case(SCHEME_SBDF_2) ! (3 U^{n+1} - 4 U^n + U^{n-1}) / 2 = dt (2 R^E_n - R^E_{n-1} + R^I_{n+1})
      k = 2 ; p = 2
      a(1:2) = [4._R_P, -1._R_P] / 3._R_P ; b(1:2) = [4._R_P, -2._R_P] / 3._R_P ; g(0) = 2._R_P / 3._R_P
   case(SCHEME_SBDF_3) ! (11 U^{n+1} - 18 U^n + 9 U^{n-1} - 2 U^{n-2}) / 6 = dt (3 R^E_n - 3 R^E_{n-1} + R^E_{n-2} + R^I)
      k = 3 ; p = 3
      a(1:3) = [18._R_P, -9._R_P, 2._R_P] / 11._R_P ; b(1:3) = [18._R_P, -18._R_P, 6._R_P] / 11._R_P
      g(0) = 6._R_P / 11._R_P
   case(SCHEME_SBDF_4) ! (25 U^{n+1} - 48 U^n + 36 U^{n-1} - 16 U^{n-2} + 3 U^{n-3}) / 12 = dt (4 R^E_n - 6 R^E_{n-1}
      k = 4 ; p = 4    !  + 4 R^E_{n-2} - R^E_{n-3} + R^I_{n+1})
      a = [48._R_P, -36._R_P, 16._R_P, -3._R_P] / 25._R_P ; b = [48._R_P, -72._R_P, 48._R_P, -12._R_P] / 25._R_P
      g(0) = 12._R_P / 25._R_P
   case(SCHEME_CNAB) ! U^{n+1} - U^n = dt (3/2 R^E_n - 1/2 R^E_{n-1} + 1/2 R^I_{n+1} + 1/2 R^I_n)
      k = 2 ; p = 2 ; a(1) = 1._R_P ; b(1:2) = [1.5_R_P, -0.5_R_P] ; g(0:1) = [0.5_R_P, 0.5_R_P]
   case(SCHEME_MCNAB) ! U^{n+1} - U^n = dt (3/2 R^E_n - 1/2 R^E_{n-1} + 9/16 R^I_{n+1} + 3/8 R^I_n + 1/16 R^I_{n-1})
      k = 2 ; p = 2 ; a(1) = 1._R_P ; b(1:2) = [1.5_R_P, -0.5_R_P]
      g(0:2) = [9._R_P / 16._R_P, 3._R_P / 8._R_P, 1._R_P / 16._R_P]
   case(SCHEME_CNLF) ! U^{n+1} - U^{n-1} = 2 dt R^E_n + dt (R^I_{n+1} + R^I_{n-1})
      k = 2 ; p = 2 ; a(2) = 1._R_P ; b(1) = 2._R_P ; g(0) = 1._R_P ; g(2) = 1._R_P
   endselect
   c%k = k ; c%order = p
   if (k == 0_I4P) return
   c%a = a(1:k) ; c%b = b(1:k)
   allocate(c%g(0:k)) ; c%g(0:k) = g(0:k) ! an assignment of the section would make its lower bound 1
   endfunction imex_lmm

   pure subroutine imex_lmm_history(c, ms, mr, mi)
   !< The history an IMEX multistep scheme reads besides U^n and its residuals: ms solution levels U^{n-j}, mr explicit
   !< residual levels R^E_{n-j} and the implicit ring: mi = -1 when no R^I_{n-j}, j >= 0, is read (SBDF, no ring), else
   !< mr, its levels beyond R^I_n (the ring has mr + 1 slots and turns with the explicit one).
   type(imex_lmm_coefficients), intent(in)  :: c          !< Coefficients.
   integer(I4P),                intent(out) :: ms, mr, mi !< Levels.
   integer(I4P)                             :: j          !< Level.

   ms = 0_I4P ; mr = 0_I4P ; mi = -1_I4P
   do j=2, c%k
      if (c%a(j) /= 0._R_P) ms = j - 1_I4P
      if (c%b(j) /= 0._R_P) mr = max(mr, j - 1_I4P)
   enddo
   do j=1, c%k
      if (c%g(j) /= 0._R_P) mi = j - 1_I4P
   enddo
   if (mi >= 0_I4P) then
      mr = max(mr, mi) ; mi = mr
   endif
   endsubroutine imex_lmm_history

   pure function imex_lmm_starter(scheme) result(name)
   !< The built-in start-up of an IMEX multistep scheme (#14 2.6, as D8 of #10: one order below the scheme's): the IMEX
   !< pair `ars-111` (order 1) for the second-order schemes, `ars-222` for sbdf-3, `ars-343` for sbdf-4; '' for sbdf-1,
   !< which needs no history.
   character(*), intent(in)    :: scheme !< Scheme name.
   character(:), allocatable   :: name   !< The start-up pair, '' if none.
   type(imex_lmm_coefficients) :: c      !< Coefficients.

   name = ''
   c = imex_lmm(scheme)
   if (c%k < 2_I4P) return
   select case(c%order)
   case(:2)
      name = 'ars-111'
   case(3)
      name = 'ars-222'
   case default
      name = 'ars-343'
   endselect
   endfunction imex_lmm_starter

   pure function msrk(scheme) result(m)
   !< The coefficients of a multistep-multistage SSP Runge–Kutta scheme; steps = 0 for any other name. From FOODIE
   !< (Bresten, Gottlieb, Grant, Higgs, Ketcheson & Nemeth 2017), through notes/foodie-port-check.py (decision D5 of
   !< #10): msrk-ssp-223 and -323 refined onto their order conditions in 60 digits (changes <= 3.7e-16), FOODIE's
   !< entries below 1e-18 taken as the zeros they are (its optimiser's residues: 223's ah(2,1) = -1.1e-19, 323's
   !< d(2,1) and q(1), 1e-24); msrk-ssp-458 as FOODIE types it (the nearest exact set is 9.5e-15 away, beyond the
   !< published digits; its conditions hold to 2.5e-16 relative to their terms).
   character(*), intent(in) :: scheme !< Scheme name.
   type(msrk_coefficients)  :: m      !< Coefficients.
   integer(I4P)             :: k, j   !< Stage, level.

   select case(trim(adjustl(scheme)))
   case(SCHEME_MSRK_SSP_223) ! refined, largest change 3.67e-16
      call allocate_msrk(m, 2_I4P, 2_I4P, 3_I4P)
      m%d(2,1) = 0.333333333333333292476345381114817058_R_P
      m%d(2,0) = 0.666666666666666707523654618885182942_R_P
      m%a(2,1) = 0.910683602522959021602304672880787788_R_P
      m%q(1) = 0.607695154586736026722459489373692809_R_P
      m%q(0) = 0.392304845413263973277540510626307191_R_P
      m%bh(1) = 0.267949192431122633239230994856035022_R_P
      m%b(1) = 0.535898384862245167950089647026505628_R_P
      m%b(2) = 0.803847577293368225533138847491152158_R_P
      m%ssp = 0.732050807568876923505884660122197903_R_P
      m%real_bound = 2.196152423_R_P ; m%imag_bound = 1.17995968_R_P
   case(SCHEME_MSRK_SSP_323) ! refined, largest change 3.0e-16
      call allocate_msrk(m, 3_I4P, 2_I4P, 3_I4P)
      m%d(2,2) = 0.186433848116852130284388937562070709_R_P
      m%d(2,0) = 0.813566151883147869715611062437929291_R_P
      m%ah(2,2) = 0.127467809251819707439227077278367697_R_P
      m%a(2,1) = 0.731058363135786031991995047597490885_R_P
      m%q(2) = 0.312198313277933050214215031066784727_R_P
      m%q(0) = 0.687801686722066949785784968933215273_R_P
      m%bh(2) = 0.246670340394147700321783399942566028_R_P
      m%b(1) = 0.618048297723782161276766698282716775_R_P
      m%b(2) = 0.759677988437936238829879963908286651_R_P
      m%ssp = 1.11286070312746987967043998568251743_R_P
      m%real_bound = 2.490628748_R_P ; m%imag_bound = 0.9933823362_R_P
   case(SCHEME_MSRK_SSP_458) ! FOODIE published values kept (refinement moves 9.52e-15 > 2e-15)
      call allocate_msrk(m, 4_I4P, 5_I4P, 8_I4P)
      m%d(2,3) = 0.0273928990974108_R_P
      m%d(2,2) = 0.554039201229659_R_P
      m%d(2,1) = 0.348927848402249_R_P
      m%d(2,0) = 0.0696400512706807_R_P
      m%ah(2,3) = 4.22703250336666e-4_R_P
      m%ah(2,2) = 0.259546324808661_R_P
      m%ah(2,1) = 0.752684925098657_R_P
      m%a(2,1) = 0.011235568795208_R_P
      m%d(3,3) = 0.283607987548794_R_P
      m%d(3,2) = 0.0914454235177934_R_P
      m%d(3,1) = 0.437897855084625_R_P
      m%d(3,0) = 0.187048733848788_R_P
      m%ah(3,3) = 0.0959783036454617_R_P
      m%ah(3,2) = 0.382496291927802_R_P
      m%ah(3,1) = 0.563081036068107_R_P
      m%a(3,1) = 0.782384118905967_R_P
      m%d(4,3) = 0.064224142193796_R_P
      m%d(4,2) = 0.198601843371796_R_P
      m%d(4,1) = 0.662266498804591_R_P
      m%d(4,0) = 0.0749075156298171_R_P
      m%ah(4,3) = 0.0140562464699573_R_P
      m%ah(4,2) = 0.195323228972419_R_P
      m%ah(4,1) = 0.209815168854422_R_P
      m%a(4,1) = 0.0997788285846345_R_P
      m%a(4,2) = 0.775239818309315_R_P
      m%a(4,3) = 0.522304633131092_R_P
      m%d(5,3) = 0.194681462814288_R_P
      m%d(5,2) = 0.293086617882372_R_P
      m%d(5,1) = 0.158740367819382_R_P
      m%d(5,0) = 0.353491551483958_R_P
      m%ah(5,3) = 0.0519851819388547_R_P
      m%ah(5,2) = 0.435648262830826_R_P
      m%ah(5,1) = 0.151720560507208_R_P
      m%a(5,1) = 0.0173871875042219_R_P
      m%a(5,2) = 0.781995253645396_R_P
      m%a(5,3) = 0.0817254029032851_R_P
      m%a(5,4) = 0.654483113500859_R_P
      m%q(3) = 0.0273988434707855_R_P
      m%q(2) = 0.286296288278021_R_P
      m%q(1) = 0.484893800452111_R_P
      m%q(0) = 0.201411067799082_R_P
      m%bh(3) = 0.00614782373612238_R_P
      m%bh(2) = 0.13822634191806_R_P
      m%bh(1) = 0.541410372692778_R_P
      m%b(1) = 0.711472565648602_R_P
      m%b(2) = 0.0953138922500395_R_P
      m%b(3) = 0.0808915576045876_R_P
      m%b(4) = 0.214580109044146_R_P
      m%b(5) = 0.351640244526174_R_P
      m%ssp = 0.239075320330305188492180521093474861_R_P
      m%real_bound = 1.60559055_R_P ; m%imag_bound = 1.453828139_R_P
   case default
      return
   endselect
   do k=1, m%stages
      m%c(k) = sum([(-real(j, R_P) * m%d(k,j), j=0, m%steps-1)]) + sum(m%ah(k,:)) + sum(m%a(k,:))
   enddo
   m%c(1) = 0._R_P
   contains
      pure subroutine allocate_msrk(m, steps, stages, order)
      !< Allocate, zeroed, with stage 1 = U^n.
      type(msrk_coefficients), intent(inout) :: m      !< Coefficients.
      integer(I4P),            intent(in)    :: steps  !< Steps.
      integer(I4P),            intent(in)    :: stages !< Stages.
      integer(I4P),            intent(in)    :: order  !< Order.

      m%steps = steps ; m%stages = stages ; m%order = order
      allocate(m%d(stages,0:steps-1), m%ah(stages,1:steps-1), m%a(stages,stages), m%q(0:steps-1), m%bh(1:steps-1), &
               m%b(stages), m%c(stages))
      m%d = 0._R_P ; m%ah = 0._R_P ; m%a = 0._R_P ; m%q = 0._R_P ; m%bh = 0._R_P ; m%b = 0._R_P ; m%c = 0._R_P
      m%d(1,0) = 1._R_P
      endsubroutine allocate_msrk
   endfunction msrk

   pure function lmm_order(c) result(p)
   !< The order of the scheme by polynomial exactness (see "Order" above); -1 if it is not even consistent with
   !< constants (sum a_j /= 1).
   type(lmm_coefficients), intent(in) :: c   !< Coefficients.
   integer(I4P)                       :: p   !< Order.
   real(RB)                           :: tau(0:c%k), a(1:c%k), b(0:c%k) !< Level times, weights.
   real(RB)                           :: lhs, rhs, mag, tol !< Condition terms, their magnitude, tolerance.
   integer(I4P)                       :: q, j !< Degree, level.

   tol = 1.e3_RB * real(epsilon(1._R_P), RB)
   do j=0, c%k
      tau(j) = 0.5_RB * real(c%k, RB) - real(j, RB) ! level n+1-j at -j, origin at -k/2
   enddo
   a = real(c%a, RB) ; b = real(c%b, RB)
   p = -1_I4P
   do q=0, 2_I4P * c%k + 4_I4P
      lhs = pw(tau(0), q)
      rhs = 0._RB ; mag = abs(lhs)
      do j=1, c%k
         rhs = rhs + a(j) * pw(tau(j), q)
         mag = mag + abs(a(j) * pw(tau(j), q))
      enddo
      if (q > 0) then
         do j=0, c%k
            rhs = rhs + real(q, RB) * b(j) * pw(tau(j), q - 1)
            mag = mag + abs(real(q, RB) * b(j) * pw(tau(j), q - 1))
         enddo
      endif
      if (abs(lhs - rhs) > tol * mag) exit
      p = q
   enddo
   endfunction lmm_order

   pure function pw(x, q) result(y)
   !< x**q with 0**0 = 1.
   real(RB),     intent(in) :: x !< Base.
   integer(I4P), intent(in) :: q !< Exponent.
   real(RB)                 :: y !< Power.

   if (q == 0_I4P) then
      y = 1._RB
   else
      y = x**q
   endif
   endfunction pw

   pure subroutine lmm_roots(c, z, roots, guess)
   !< The k roots of rho(zeta) - z sigma(zeta) (Aberth–Ehrlich iterations, complex R8P); a root at infinity (an
   !< implicit scheme with z b_0 = 1) is returned as huge. `guess`, the roots at a nearby z, starts the iterations
   !< (unless two of its values coincide: a multiple root, from which Aberth's iterations cannot separate them).
   type(lmm_coefficients), intent(in)           :: c            !< Coefficients.
   complex(RB),            intent(in)           :: z            !< mu dt.
   complex(RB),            intent(out)          :: roots(c%k)   !< Roots.
   complex(RB),            intent(in), optional :: guess(c%k)   !< Starting values.

   call poly_roots(lmm_poly(c), z, roots, guess)
   endsubroutine lmm_roots

   pure function lmm_poly(c) result(cp)
   !< rho(zeta) - z sigma(zeta) as a characteristic polynomial: f(k-m,0) = -a_m (f(k,0) = 1), f(k-m,1) = -b_m.
   type(lmm_coefficients), intent(in) :: c  !< Coefficients.
   type(char_poly)                    :: cp !< Polynomial.
   integer(I4P)                       :: m  !< Power.

   cp%k = c%k ; cp%nl = 1_I4P
   allocate(cp%f(0:c%k,0:1))
   cp%f(c%k,0) = 1._RB
   do m=1, c%k
      cp%f(c%k - m,0) = -real(c%a(m), RB)
   enddo
   do m=0, c%k
      cp%f(c%k - m,1) = -real(c%b(m), RB)
   enddo
   cp%p = -1_I4P
   if (c%k > 0_I4P) cp%p = lmm_order(c)
   endfunction lmm_poly

   pure function fixed_point_poly(c, cp, m) result(fp)
   !< The characteristic polynomial of the step that m fixed-point iterations make of the implicit scheme c, from the
   !< predictor cp (k = 0: from U^n). On u' = mu u, g = z b_0 and E = sum_j e_j U^{n+1-j}, e_j = a_j + z b_j (j >= 1),
   !< the iterates Y <- E + g Y from Y = P give U^{n+1} = S(g) E + g^m P, S(g) = 1 + g + .. + g^{m-1}, P = U^n or
   !< P = sum_j (ap_j + z bp_j) U^{n+1-j}: zeta^K - sum_j c_j(z) zeta^{K-j}, c_j = S e_j + g^m P_j, of degree m + 1 in z.
   !< Its order: min(p, pp + m), p the scheme's, pp the predictor's (0 for U^n): each iteration gains one.
   type(lmm_coefficients), intent(in) :: c        !< The implicit scheme.
   type(lmm_coefficients), intent(in) :: cp       !< The predictor (k = 0: none).
   integer(I4P),           intent(in) :: m        !< Iterations, >= 1.
   type(char_poly)                    :: fp       !< Polynomial.
   real(RB)                           :: sg(0:m-1) !< S(g) by power of z: b_0^i.
   real(RB)                           :: e(0:1), pj(0:1) !< e_j and P_j by power of z.
   integer(I4P)                       :: kk, j, i, pp !< Degree in zeta, level, power, predictor's order.

   kk = max(c%k, cp%k)
   fp%k = kk ; fp%nl = m + 1_I4P
   allocate(fp%f(0:kk,0:m+1))
   fp%f = 0._RB
   fp%f(kk,0) = 1._RB
   sg(0) = 1._RB
   do i=1, m - 1_I4P
      sg(i) = sg(i-1) * real(c%b(0), RB)
   enddo
   do j=1, kk
      e = 0._RB
      if (j <= c%k) e = [real(c%a(j), RB), real(c%b(j), RB)]
      pj = 0._RB
      if (cp%k == 0_I4P) then
         if (j == 1_I4P) pj(0) = 1._RB
      elseif (j <= cp%k) then
         pj = [real(cp%a(j), RB), real(cp%b(j), RB)]
      endif
      do i=0, m - 1_I4P
         fp%f(kk-j,i) = fp%f(kk-j,i) - sg(i) * e(0)
         fp%f(kk-j,i+1) = fp%f(kk-j,i+1) - sg(i) * e(1)
      enddo
      fp%f(kk-j,m) = fp%f(kk-j,m) - real(c%b(0), RB)**m * pj(0)
      fp%f(kk-j,m+1) = fp%f(kk-j,m+1) - real(c%b(0), RB)**m * pj(1)
   enddo
   pp = 0_I4P
   if (cp%k > 0_I4P) pp = lmm_order(cp)
   fp%p = min(lmm_order(c), pp + m)
   endfunction fixed_point_poly

   pure function fixed_point_real_axis_bound(c, cp, m) result(beta)
   !< The real-axis bound of the step m fixed-point iterations make of the implicit scheme c from the predictor cp
   !< (cp%k = 0: from U^n): what a stepper running it has (fixed_point_poly); the converged scheme's is
   !< lmm_real_axis_bound(c), reached only where the iterations contract, |z b_0| < 1.
   type(lmm_coefficients), intent(in) :: c    !< The implicit scheme.
   type(lmm_coefficients), intent(in) :: cp   !< The predictor (k = 0: none).
   integer(I4P),           intent(in) :: m    !< Iterations, >= 1.
   real(R_P)                          :: beta !< Bound.

   beta = real(first_crossing(fixed_point_poly(c, cp, m), .false.), R_P)
   endfunction fixed_point_real_axis_bound

   pure function fixed_point_imag_axis_bound(c, cp, m) result(beta)
   !< The imaginary-axis bound of the step m fixed-point iterations make of the implicit scheme c (as
   !< fixed_point_real_axis_bound).
   type(lmm_coefficients), intent(in) :: c    !< The implicit scheme.
   type(lmm_coefficients), intent(in) :: cp   !< The predictor (k = 0: none).
   integer(I4P),           intent(in) :: m    !< Iterations, >= 1.
   real(R_P)                          :: beta !< Bound.

   beta = real(first_crossing(fixed_point_poly(c, cp, m), .true.), R_P)
   endfunction fixed_point_imag_axis_bound

   pure function poly_at(cp, i, z) result(v)
   !< The coefficient of zeta^i at z: sum_l f(i,l) z^l, summed by increasing l.
   type(char_poly), intent(in) :: cp !< Polynomial.
   integer(I4P),    intent(in) :: i  !< Power of zeta.
   complex(RB),     intent(in) :: z  !< z.
   complex(RB)                 :: v  !< Coefficient.
   complex(RB)                 :: zl !< z^l.
   integer(I4P)                :: l  !< Power of z.

   v = cp%f(i,0) + z * cp%f(i,1)
   zl = z
   do l=2, cp%nl
      zl = zl * z
      v = v + zl * cp%f(i,l)
   enddo
   endfunction poly_at

   pure subroutine poly_roots(cp, z, roots, guess)
   !< The k roots in zeta of the characteristic polynomial at z (as lmm_roots). Started from the guess, the iterations
   !< on a real polynomial stay real and never find a complex pair (two real roots that meet and leave the axis): when
   !< they do not converge, they start again from the circle, whose points are complex.
   type(char_poly), intent(in)           :: cp           !< Polynomial.
   complex(RB),     intent(in)           :: z            !< mu dt.
   complex(RB),     intent(out)          :: roots(cp%k)  !< Roots.
   complex(RB),     intent(in), optional :: guess(cp%k)  !< Starting values.
   complex(RB)                           :: p(0:cp%k)    !< Monic polynomial, p(m) the coefficient of zeta^m.
   complex(RB)                           :: lead, f, df, w, s !< Leading coefficient, value, derivative, step.
   real(RB)                              :: radius, change !< Cauchy bound, largest step.
   integer(I4P)                          :: i, j, m, it !< Counters.
   real(RB), parameter                   :: PI = acos(-1._RB) !< Pi.
   logical                               :: use_guess !< The guess starts the iterations.
   logical                               :: converged !< The iterations converged.
   integer(I4P)                          :: attempt   !< 1: from the guess; 2: from the circle.

   lead = poly_at(cp, cp%k, z)
   if (abs(lead) <= epsilon(1._RB)) then
      roots = cmplx(huge(1._RB), 0._RB, RB)
      return
   endif
   p(cp%k) = cmplx(1._RB, 0._RB, RB)
   do j=1, cp%k
      p(cp%k - j) = poly_at(cp, cp%k - j, z) / lead
   enddo
   if (cp%k == 1_I4P) then
      roots(1) = -p(0)
      return
   endif
   use_guess = present(guess)
   if (use_guess) then ! coincident starting values never separate (Aberth): then start afresh
      do i=1, cp%k
         do j=i+1, cp%k
            if (abs(guess(i) - guess(j)) <= 1.e-6_RB * max(1._RB, abs(guess(i)))) use_guess = .false.
         enddo
      enddo
   endif
   do attempt=1, 2 ! the guess, then (if it did not converge) the circle
      if (use_guess .and. attempt == 1) then
         roots = guess
      else
         if (attempt == 2 .and. .not. use_guess) exit
         radius = 1._RB + maxval(abs(p(0:cp%k-1)))
         do i=1, cp%k
            roots(i) = 0.5_RB * radius * exp(cmplx(0._RB, 2._RB * PI * (real(i, RB) - 0.75_RB) / real(cp%k, RB), RB))
         enddo
      endif
      converged = .false.
      do it=1, 500
         change = 0._RB
         do i=1, cp%k
            f = p(cp%k) ; df = cmplx(0._RB, 0._RB, RB)
            do m=cp%k-1, 0, -1
               df = df * roots(i) + f
               f = f * roots(i) + p(m)
            enddo
            if (abs(f) == 0._RB) cycle
            w = f / df
            s = cmplx(0._RB, 0._RB, RB)
            do j=1, cp%k
               if (j /= i) then
                  if (roots(i) /= roots(j)) s = s + 1._RB / (roots(i) - roots(j))
               endif
            enddo
            w = w / (1._RB - w * s)
            roots(i) = roots(i) - w
            change = max(change, abs(w) / max(1._RB, abs(roots(i))))
         enddo
         if (change <= 4._RB * epsilon(1._RB)) then
            converged = .true.
            exit
         endif
      enddo
      if (converged .or. attempt == 2) exit
   enddo
   endsubroutine poly_roots

   pure function lmm_imag_axis_bound(c) result(beta)
   !< The largest beta with every root |zeta| <= 1 for z = i y, 0 <= y <= beta (see "Stability" above).
   type(lmm_coefficients), intent(in) :: c    !< Coefficients.
   real(R_P)                          :: beta !< Bound.

   beta = 0._R_P
   if (c%k == 0_I4P) return
   beta = real(first_crossing(lmm_poly(c), .true.), R_P)
   endfunction lmm_imag_axis_bound

   pure function lmm_real_axis_bound(c) result(beta)
   !< The largest beta with every root |zeta| <= 1 for z = -x, 0 <= x <= beta (see "Stability" above).
   type(lmm_coefficients), intent(in) :: c    !< Coefficients.
   real(R_P)                          :: beta !< Bound.

   beta = 0._R_P
   if (c%k == 0_I4P) return
   beta = real(first_crossing(lmm_poly(c), .false.), R_P)
   endfunction lmm_real_axis_bound

   pure function first_crossing(cp, imag) result(beta)
   !< The first y (imag) or x (real) where the root condition fails (see "Stability" above), 100 if not before 100.
   type(char_poly), intent(in) :: cp   !< Polynomial.
   logical,         intent(in) :: imag !< Imaginary axis, else the negative real axis.
   real(RB)                    :: beta !< Bound.
   real(RB)                    :: x, dx, lo, hi, mid !< Scan, bisection.
   real(RB)                    :: d(0:SERIES_TERMS), derr(0:SERIES_TERMS) !< Taylor coefficients of the polynomial at
                                                                         !< zeta = e^z, their rounding.
   complex(RB)                 :: r(cp%k), r0(cp%k) !< Roots at the scan point, at the last stable one.

   beta = 0._RB
   if (cp%k == 0_I4P) return
   call taylor_coefficients(cp, d, derr)
   call poly_roots(cp, point(0._RB), r0)
   x = 0._RB
   do
      if (x < 1.e-2_RB - 0.5e-4_RB) then
         dx = 1.e-4_RB
      elseif (x < 3._RB - 0.5e-3_RB) then
         dx = 1.e-3_RB
      else
         dx = 1.e-2_RB
      endif
      if (x + dx > 100._RB) then
         beta = 100._RB
         return
      endif
      call poly_roots(cp, point(x + dx), r, r0)
      if (.not. stable_at(cp, d, derr, point(x + dx), r)) exit
      x = x + dx
      r0 = r
   enddo
   lo = x ; hi = x + dx
   do while (hi - lo > 4._RB * spacing(hi))
      mid = 0.5_RB * (lo + hi)
      if (mid <= lo .or. mid >= hi) exit
      call poly_roots(cp, point(mid), r, r0)
      if (stable_at(cp, d, derr, point(mid), r)) then
         lo = mid
      else
         hi = mid
      endif
   enddo
   beta = lo
   contains
      pure function point(t) result(zz)
      !< z on the axis.
      real(RB), intent(in) :: t  !< Abscissa.
      complex(RB)          :: zz !< z.

      if (imag) then
         zz = cmplx(0._RB, t, RB)
      else
         zz = cmplx(-t, 0._RB, RB)
      endif
      endfunction point
   endfunction first_crossing

   pure subroutine taylor_coefficients(cp, d, derr)
   !< P(e^z, z) = sum_q d(q) z^q for P(zeta, z) = sum_i sum_l f(i,l) zeta^i z^l: d(q) = sum_l sum_i f(i,l) i^{q-l} /
   !< (q-l)! (for rho(zeta) - z sigma(zeta): sum_m alpha_m m^q / q! - sum_m beta_m m^{q-1} / (q-1)!); the terms of
   !< degree <= the order are zero exactly (the order conditions) and are set to zero. derr(q): the rounding bound of
   !< d(q), eps times its terms' magnitudes.
   type(char_poly), intent(in)  :: cp                       !< Polynomial.
   real(RB),        intent(out) :: d(0:SERIES_TERMS)        !< Taylor coefficients.
   real(RB),        intent(out) :: derr(0:SERIES_TERMS)     !< Their rounding bounds.
   real(RB)                     :: t(0:cp%k,0:cp%nl)        !< t(i,l) = i^{q-l} / (q-l)! (0 for q < l).
   integer(I4P)                 :: q, m, l                  !< Degree, power of zeta, power of z.

   t = 0._RB
   t(:,0) = 1._RB ! q = 0: m^0 / 0! (0^0 = 1)
   d(0) = sum(cp%f(:,0))
   derr(0) = epsilon(1._RB) * sum(abs(cp%f(:,0)))
   do q=1, SERIES_TERMS
      do l=cp%nl, 1, -1
         t(:,l) = t(:,l-1)                                ! m^{q-l} / (q-l)!
      enddo
      t(:,0) = t(:,0) * [(real(m, RB), m=0, cp%k)] / real(q, RB) ! m^q / q!
      d(q) = sum(cp%f(:,0) * t(:,0))
      derr(q) = sum(abs(cp%f(:,0) * t(:,0)))
      do l=1, cp%nl
         d(q) = d(q) + sum(cp%f(:,l) * t(:,l))
         derr(q) = derr(q) + sum(abs(cp%f(:,l) * t(:,l)))
      enddo
      derr(q) = epsilon(1._RB) * derr(q)
   enddo
   if (cp%p >= 0_I4P) then
      d(0:min(cp%p, SERIES_TERMS)) = 0._RB
      derr(0:min(cp%p, SERIES_TERMS)) = 0._RB
   endif
   endsubroutine taylor_coefficients

   pure function stable_at(cp, d, derr, z, r) result(yes)
   !< The root condition at z (see "Stability" above): the principal root computed apart, the others from r.
   type(char_poly), intent(in) :: cp                   !< Polynomial.
   real(RB),        intent(in) :: d(0:SERIES_TERMS)    !< Taylor coefficients of the polynomial at zeta = e^z.
   real(RB),        intent(in) :: derr(0:SERIES_TERMS) !< Their rounding bounds.
   complex(RB),     intent(in) :: z                    !< mu dt.
   complex(RB),     intent(in) :: r(cp%k)              !< Roots.
   logical                     :: yes                  !< Stable.
   real(RB)                    :: lnmod, dmod, emod    !< ln|zeta_1|, |delta|, its rounding bound.
   logical                     :: ok                   !< The principal root was found apart.
   integer(I4P)                :: i1, i                !< The root nearest e^z, a root.

   i1 = minloc(abs(r - exp(z)), dim=1)
   call principal_root(cp, d, derr, z, lnmod, dmod, emod, ok)
   if (ok) then
      yes = lnmod <= 64._RB * (epsilon(1._RB) * dmod + emod)
   else
      yes = abs(r(i1)) <= 1._RB + TOL_UNIT
   endif
   if (cp%k > 1_I4P) yes = yes .and. all(abs(r) <= 1._RB + TOL_UNIT .or. [(i == i1, i=1, cp%k)])
   endfunction stable_at

   pure subroutine principal_root(cp, d, derr, z, lnmod, dmod, emod, ok)
   !< The principal root zeta_1 = e^z (1 + delta) by Newton on delta from 0: ln|zeta_1|; |delta| times the condition
   !< of its equation (sum_m |p_m e^{mz} m (1 + delta)^{m-1}| / |F'|), and the rounding bound of P(e^z, z) over |F'|,
   !< whose sum, times eps, bounds the rounding of delta; ok false when Newton does not converge to a small delta
   !< (|delta| < 1/2).
   type(char_poly), intent(in)  :: cp                   !< Polynomial.
   real(RB),        intent(in)  :: d(0:SERIES_TERMS)    !< Taylor coefficients of the polynomial at zeta = e^z.
   real(RB),        intent(in)  :: derr(0:SERIES_TERMS) !< Their rounding bounds.
   complex(RB),     intent(in)  :: z                    !< mu dt.
   real(RB),        intent(out) :: lnmod                !< ln|zeta_1|.
   real(RB),        intent(out) :: dmod                 !< |delta| times the condition of its equation.
   real(RB),        intent(out) :: emod                 !< Rounding bound of delta.
   logical,         intent(out) :: ok                   !< Converged.
   complex(RB)                  :: pz(0:cp%k), em(0:cp%k) !< Coefficients at z, e^{m z}.
   complex(RB)                  :: p0, f, df, delta, step, bm, dp !< P(e^z), F, F', delta, Newton step.
   integer(I4P)                 :: m, i, it !< Counters.
   real(RB)                     :: x    !< 2 Re delta + |delta|^2.
   real(RB)                     :: perr !< Rounding bound of P(e^z).
   real(RB)                     :: cnd  !< Condition of the Newton equation.

   do m=0, cp%k
      pz(m) = poly_at(cp, m, z)
   enddo
   do m=0, cp%k
      em(m) = exp(real(m, RB) * z)
   enddo
   if (abs(z) <= 0.25_RB) then ! the series, its order terms dropped: no cancellation
      p0 = cmplx(0._RB, 0._RB, RB) ; perr = 0._RB
      do i=SERIES_TERMS, 0, -1
         p0 = p0 * z + d(i)
         perr = perr * abs(z) + derr(i)
      enddo
   else
      p0 = sum(pz * em)
      perr = epsilon(1._RB) * sum(abs(pz * em))
   endif
   delta = cmplx(0._RB, 0._RB, RB)
   ok = .false.
   do it=1, 60
      f = p0 ; df = cmplx(0._RB, 0._RB, RB) ; cnd = 0._RB
      do m=1, cp%k ! (1 + delta)^m - 1 by its binomial sum, and m (1 + delta)^{m-1}
         bm = cmplx(0._RB, 0._RB, RB) ; dp = cmplx(1._RB, 0._RB, RB)
         do i=1, m
            dp = dp * delta * real(m - i + 1, RB) / real(i, RB) ! binom(m, i) delta^i
            bm = bm + dp
         enddo
         f = f + pz(m) * em(m) * bm
         df = df + pz(m) * em(m) * real(m, RB) * (1._RB + delta)**(m - 1)
         cnd = cnd + abs(pz(m) * em(m) * real(m, RB) * (1._RB + delta)**(m - 1))
      enddo
      if (abs(df) == 0._RB) return
      cnd = cnd / abs(df) ! the condition of F(delta) = 0: its residual's rounding is eps cnd |delta| |F'|
      step = f / df
      delta = delta - step
      if (abs(delta) >= 0.5_RB) return
      if (abs(step) <= 4._RB * epsilon(1._RB) * cnd * abs(delta) .or. abs(delta) == 0._RB) then
         ok = .true.
         exit
      endif
   enddo
   if (.not. ok) return
   dmod = abs(delta) * cnd
   emod = perr / abs(df)
   x = 2._RB * real(delta, RB) + abs(delta)**2
   lnmod = real(z, RB) + 0.5_RB * log1p_rb(x)
   endsubroutine principal_root

   pure function log1p_rb(x) result(y)
   !< log(1 + x) without cancellation for small x (Kahan's formula; Fortran has no log1p).
   real(RB), intent(in) :: x !< Argument, > -1.
   real(RB)             :: y !< log(1 + x).
   real(RB)             :: u !< 1 + x rounded.

   u = 1._RB + x
   if (u == 1._RB) then
      y = x
   else
      y = log(u) * x / (u - 1._RB)
   endif
   endfunction log1p_rb
endmodule selah_lmm
