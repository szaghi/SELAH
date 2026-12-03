!< SELAH, L0: the leapfrog and its Robert–Asselin–Williams filter: the schemes, the filter's coefficients, the stability.
module selah_leapfrog
!< SELAH, L0: the leapfrog and its Robert–Asselin–Williams filter: the schemes, the filter's coefficients, the stability.
!<
!< The leapfrog is a two-step method on three time levels, U^{n+1} = U^{n-1} + 2 dt R(t^n, U^n): one residual
!< evaluation per step. The filter of Williams (2009, Mon. Wea. Rev. 137, 2538, eqs. (7)-(9)) damps its computational
!< mode: d = nu/2 (U^{n-1} - 2 U^n + U^{n+1}), U^n += alpha d, U^{n+1} += (alpha - 1) d, the leapfrog step reading the
!< singly filtered U^n and the doubly filtered U^{n-1}. alpha = 1 is the Robert–Asselin filter (Robert 1966, Asselin
!< 1972), alpha = 1/2 conserves the three-level mean.
!<
!<| Scheme | nu | alpha | Amplitude drift order | Phase order | Imaginary-axis bound | Source |
!<|--------|----|-------|-----------------------|-------------|----------------------|--------|
!<| `leapfrog`     | 0   | —    | exact | 2 | 1      | — |
!<| `leapfrog-raw` | 0.2 | 0.53 | 1 (a small constant, nearly 3) | 2 | 0.4371 | Williams (2009), Figs. 2 and 5 |
!<
!< `nu` and `alpha` can be set at the stepper's initialisation (alpha = 1: Robert–Asselin; alpha = 1/2: third-order
!< amplitude drift, unconditionally unstable). The amplitude orders are those of the amplification factor (Williams's
!< measure). The state after a filtered step is the singly filtered U^{n+1}, offset from the solution by (alpha - 1) d
!< = O(nu (1 - alpha) dt^2), an offset that does not grow: the error of the state at a fixed time is second order at best
!< for every alpha /= 1 (notes/integrators-adam-move.md §2.2). On y' = mu y one step is a 2x2 map whose characteristic polynomial is
!< Williams's eq. (11), A^2 - (nu + 2 (1 - nu (1 - alpha)/2) mu dt) A + (nu - 1 + alpha nu mu dt) = 0 (notes/
!< integrators-adam-move.md §2): `leapfrog_roots`, and from them the axis bounds.
use penf, only : I4P
use selah_kind_parameters, only : R_P, SCHEME_NAME_LEN
implicit none
private
public :: SCHEME_LEAPFROG, SCHEME_LEAPFROG_RAW, LEAPFROG_SCHEMES
public :: leapfrog_filter
public :: leapfrog
public :: leapfrog_roots
public :: leapfrog_imag_axis_bound
public :: leapfrog_real_axis_bound

character(*), parameter :: SCHEME_LEAPFROG     = 'leapfrog'     !< Leapfrog, unfiltered.
character(*), parameter :: SCHEME_LEAPFROG_RAW = 'leapfrog-raw' !< Leapfrog with the RAW filter.
character(SCHEME_NAME_LEN), parameter :: LEAPFROG_SCHEMES(2) = [character(SCHEME_NAME_LEN) :: SCHEME_LEAPFROG, &
                                                                SCHEME_LEAPFROG_RAW] !< All.
integer, parameter :: NAME_LEN_CHECK = 1/merge(1, 0, max(len(SCHEME_LEAPFROG), len(SCHEME_LEAPFROG_RAW)) < SCHEME_NAME_LEN)
                                       !< Stops the build if a name does not fit the lists.

type :: leapfrog_filter
   !< The filter's coefficients (nu = 0: no filter).
   real(R_P) :: nu    = 0._R_P !< Filter strength, 0 <= nu < 1.
   real(R_P) :: alpha = 1._R_P !< Share of the displacement on U^n, 0 <= alpha <= 1 (1 - alpha on U^{n+1}).
endtype leapfrog_filter

real(R_P), parameter :: TOL_UNIT = 64._R_P * epsilon(1._R_P) !< |A| <= 1 + TOL_UNIT counts as stable.

contains
   pure function leapfrog(scheme) result(f)
   !< The filter of a leapfrog scheme; nu < 0 if the name is unknown.
   character(*), intent(in) :: scheme !< Scheme name.
   type(leapfrog_filter)    :: f      !< Filter.

   select case(trim(adjustl(scheme)))
   case(SCHEME_LEAPFROG)
      f = leapfrog_filter(nu=0._R_P, alpha=1._R_P)
   case(SCHEME_LEAPFROG_RAW)
      f = leapfrog_filter(nu=0.2_R_P, alpha=0.53_R_P)
   case default
      f = leapfrog_filter(nu=-1._R_P, alpha=1._R_P)
   endselect
   endfunction leapfrog

   pure subroutine leapfrog_roots(f, z, a_phys, a_comp)
   !< The roots of Williams's eq. (11) at z = mu dt: the physical mode (the root nearer 1) and the computational one.
   type(leapfrog_filter), intent(in)  :: f      !< Filter.
   complex(R_P),          intent(in)  :: z      !< mu dt.
   complex(R_P),          intent(out) :: a_phys !< Physical mode.
   complex(R_P),          intent(out) :: a_comp !< Computational mode.
   complex(R_P)                       :: t, d, r, a1, a2 !< Trace, determinant, discriminant root, roots.

   t = f%nu + 2._R_P * (1._R_P - 0.5_R_P * f%nu * (1._R_P - f%alpha)) * z
   d = f%nu - 1._R_P + f%alpha * f%nu * z
   r = sqrt(t * t - 4._R_P * d)
   a1 = 0.5_R_P * (t + r)
   a2 = 0.5_R_P * (t - r)
   if (abs(a1 - 1._R_P) <= abs(a2 - 1._R_P)) then
      a_phys = a1 ; a_comp = a2
   else
      a_phys = a2 ; a_comp = a1
   endif
   endsubroutine leapfrog_roots

   pure function leapfrog_imag_axis_bound(f) result(beta)
   !< The largest beta with max |A| <= 1 for z = i y, 0 <= y <= beta: an oscillatory mode of frequency omega is stable
   !< for omega dt <= beta. 0 for alpha = 1/2 with nu > 0 (|A_phys| - 1 ~ +y^4: unconditionally unstable, Williams
   !< 2009 §3); 1 unfiltered. A scan by 1e-3, then bisection to round-off (as selah_tableaux `imag_axis_bound`).
   type(leapfrog_filter), intent(in) :: f    !< Filter.
   real(R_P)                         :: beta !< Bound.

   if (f%nu > 0._R_P .and. f%alpha == 0.5_R_P) then
      beta = 0._R_P
      return
   endif
   beta = first_crossing(f, .true.)
   endfunction leapfrog_imag_axis_bound

   pure function leapfrog_real_axis_bound(f) result(beta)
   !< The largest beta with max |A| <= 1 for z = -x, 0 <= x <= beta: a decay of rate lambda is stable for
   !< lambda dt <= beta. 0 unfiltered (|A_comp| = x + sqrt(1 + x^2)); about nu with the filter.
   type(leapfrog_filter), intent(in) :: f    !< Filter.
   real(R_P)                         :: beta !< Bound.

   beta = first_crossing(f, .false.)
   endfunction leapfrog_real_axis_bound

   pure function first_crossing(f, imag) result(beta)
   !< The first y (imag) or x (real) where max |A| exceeds 1 + TOL_UNIT, 0 if at once, 3 if not before 3.
   type(leapfrog_filter), intent(in) :: f    !< Filter.
   logical,               intent(in) :: imag !< Imaginary axis, else the negative real axis.
   real(R_P)                         :: beta !< Bound.
   real(R_P)                         :: x, lo, hi, mid !< Scan, bisection.

   beta = 0._R_P
   if (.not. stable(f, imag, 1.e-6_R_P)) return
   x = 0._R_P
   do while (x < 3._R_P)
      if (.not. stable(f, imag, x + 1.e-3_R_P)) exit
      x = x + 1.e-3_R_P
   enddo
   if (x >= 3._R_P) then
      beta = 3._R_P
      return
   endif
   lo = x ; hi = x + 1.e-3_R_P
   do while (hi - lo > 4._R_P * spacing(hi))
      mid = 0.5_R_P * (lo + hi)
      if (mid <= lo .or. mid >= hi) exit
      if (stable(f, imag, mid)) then
         lo = mid
      else
         hi = mid
      endif
   enddo
   beta = lo
   endfunction first_crossing

   pure function stable(f, imag, x) result(yes)
   !< max |A| <= 1 + TOL_UNIT at z = i x (imag) or z = -x.
   type(leapfrog_filter), intent(in) :: f    !< Filter.
   logical,               intent(in) :: imag !< Imaginary axis.
   real(R_P),             intent(in) :: x    !< Abscissa.
   logical                           :: yes  !< Stable.
   complex(R_P)                      :: ap, ac !< Roots.

   if (imag) then
      call leapfrog_roots(f, cmplx(0._R_P, x, kind=R_P), ap, ac)
   else
      call leapfrog_roots(f, cmplx(-x, 0._R_P, kind=R_P), ap, ac)
   endif
   yes = max(abs(ap), abs(ac)) <= 1._R_P + TOL_UNIT
   endfunction stable
endmodule selah_leapfrog
