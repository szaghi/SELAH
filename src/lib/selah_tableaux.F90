!< SELAH, L0: the coefficient forms of a Runge–Kutta scheme and their conversion to the Butcher tableau.
module selah_tableaux
!< SELAH, L0: the coefficient forms of a Runge–Kutta scheme and their conversion to the Butcher tableau.
!<
!< Plain data, no behaviour beyond pure queries: the kernels (L1) and the stepper (L2) read these coefficients, the
!< tests verify them. Every form converts to the Butcher tableau, the form the order conditions and the reflux weights
!< (`b`) are stated in. For an autonomous system \(u' = F(u)\) the forms are:
!<
!<+ **Butcher**: \(Y_i = u^n + \Delta t \sum_j a_{ij} F(Y_j)\), \(u^{n+1} = u^n + \Delta t \sum_j b_j F(Y_j)\),
!<  \(c = A \mathbf{1}\);
!<+ **Shu–Osher**: \(Y_1 = u^n\), \(Y_i = \sum_{k<i} \left(\alpha_{ik} Y_k + \Delta t \beta_{ik} F(Y_k)\right)\) for
!<  \(i = 2, \dots, s+1\), \(u^{n+1} = Y_{s+1}\), each row of \(\alpha\) summing to 1;
!<+ **two-register Shu–Osher**: \(Y_{i+1} = a_i Y_1 + b_i Y_i + c_i \Delta t F(Y_i)\), the special case that needs
!<  only \(u^n\) and the current stage (ADAM's low-storage `ark`, `brk`, `crk`);
!<+ **Williamson 2N**: \(\Delta Q_i = A_i \Delta Q_{i-1} + \Delta t F(Y_i)\), \(Y_{i+1} = Y_i + B_i \Delta Q_i\),
!<  \(A_1 = 0\), \(Y_1 = u^n\), \(u^{n+1} = Y_{s+1}\) (Williamson 1980).
!<
!< The tableau `a` is not assumed strictly lower triangular: `is_explicit` tells (notes/PLAN.md, "Beyond v0.x").
use penf, only : I4P, R8P
use selah_kind_parameters, only : R_P
implicit none
private
public :: butcher_tableau
public :: shu_osher_form
public :: ketcheson_3s_form
public :: rkc_form
public :: shu_osher_2r_form
public :: williamson_2n_form
public :: butcher_from_shu_osher
public :: butcher_from_shu_osher_2r
public :: butcher_from_williamson_2n
public :: shu_osher_from_2r
public :: is_explicit
public :: is_fully_implicit
public :: one_sign_columns
public :: downwind_ssp_coefficient
public :: is_additive
public :: imex_low_storage_depth
public :: ssp_coefficient
public :: euler_step_fractions
public :: stability_polynomial
public :: imag_axis_bound
public :: real_axis_bound
public :: embedded_step_size
public :: dense_weights

type :: butcher_tableau
   !< Butcher tableau of an s-stage Runge–Kutta scheme.
   integer(I4P)           :: stages = 0_I4P          !< Stages number s.
   integer(I4P)           :: order  = 0_I4P          !< Declared order of accuracy.
   real(R_P), allocatable :: a(:,:)                  !< Matrix A [s, s].
   real(R_P), allocatable :: b(:)                    !< Weights b [s].
   real(R_P), allocatable :: c(:)                    !< Abscissas c [s].
   real(R_P), allocatable :: b_hat(:)                !< Embedded weights [s], unallocated when the scheme has none.
   integer(I4P)           :: embedded_order = 0_I4P  !< Order of the embedded weights, 0 when the scheme has none.
   real(R_P), allocatable :: b_hat2(:)               !< Second embedded weights [s] (a pair with two estimates).
   integer(I4P)           :: embedded_order2 = 0_I4P !< Order of the second embedded weights, 0 when there are none.
   real(R_P), allocatable :: b_dense(:,:)            !< Continuous extension: b_i(theta) = sum_j b_dense(i,j) theta^j [s, m].
   integer(I4P)           :: dense_order = 0_I4P     !< Order of the continuous extension, 0 when there is none.
   real(R_P)              :: ssp_coefficient = 0._R_P !< SSP coefficient, 0 when the scheme is not SSP.
   logical                :: downwind = .false.      !< The stages with b_k < 0 evaluate the downwind residual (#16).
   ! an additive (IMEX) pair (#13): a, b, c, b_hat above are its explicit tableau, these its implicit one (a DIRK on the
   ! same stages); unallocated for every other scheme
   real(R_P), allocatable :: a_im(:,:)               !< Implicit matrix [s, s], lower triangular with its diagonal.
   real(R_P), allocatable :: b_im(:)                 !< Implicit weights [s].
   real(R_P), allocatable :: c_im(:)                 !< Implicit abscissae [s].
   real(R_P), allocatable :: b_hat_im(:)             !< Implicit embedded weights [s], with b_hat.
endtype butcher_tableau

type :: shu_osher_form
   !< Shu–Osher form: `alpha(i,k)` and `beta(i,k)` for i = 2..s+1, k = 1..i-1; row 1 and the upper triangle are zero.
   integer(I4P)           :: stages = 0_I4P !< Stages number s.
   real(R_P), allocatable :: alpha(:,:)     !< State coefficients [s+1, s].
   real(R_P), allocatable :: beta(:,:)      !< Residual coefficients [s+1, s].
endtype shu_osher_form

type :: shu_osher_2r_form
   !< Two-register Shu–Osher form: stage i+1 from u^n and stage i only.
   integer(I4P)           :: stages = 0_I4P !< Stages number s.
   real(R_P), allocatable :: a(:)           !< Coefficient of u^n [s].
   real(R_P), allocatable :: b(:)           !< Coefficient of the current stage [s].
   real(R_P), allocatable :: c(:)           !< Coefficient of dt F(current stage) [s].
endtype shu_osher_2r_form

type :: ketcheson_3s_form
   !< Ketcheson's 3S* low-storage form (#14 2.4), per stage i = 1..s: S2 += delta_i S1; S1 = gamma1_i S1 + gamma2_i S2
   !< + gamma3_i S3 + beta_i dt F(S1), S1 = S3 = u^n and S2 = 0 at the start (Parsani, Ketcheson & Deconinck 2013).
   integer(I4P)           :: stages = 0_I4P !< Stages number s.
   real(R_P), allocatable :: g1(:)          !< gamma1_i [s].
   real(R_P), allocatable :: g2(:)          !< gamma2_i [s].
   real(R_P), allocatable :: g3(:)          !< gamma3_i [s].
   real(R_P), allocatable :: beta(:)        !< beta_i [s].
   real(R_P), allocatable :: delta(:)       !< delta_i [s].
endtype ketcheson_3s_form

type :: rkc_form
   !< Runge-Kutta-Chebyshev coefficients (#14, phase 3): Y_1 = Y_0 + mut_1 dt F(Y_0); for j >= 2
   !< Y_j = (1 - mu_j - nu_j) Y_0 + mu_j Y_{j-1} + nu_j Y_{j-2} + mut_j dt F(Y_{j-1}) + gamt_j dt F(Y_0); u^{n+1} = Y_s.
   integer(I4P)           :: stages = 0_I4P !< Stages number s.
   integer(I4P)           :: kind = 0_I4P   !< 1 (RKC1, first order) or 2 (RKC2, second order).
   real(R_P), allocatable :: mu(:)          !< mu_j [s] (mu_1 = 0).
   real(R_P), allocatable :: nu(:)          !< nu_j [s] (nu_1 = 0).
   real(R_P), allocatable :: mut(:)         !< mut_j [s].
   real(R_P), allocatable :: gamt(:)        !< gamt_j [s] (0 for RKC1, and gamt_1 = 0).
   real(R_P)              :: beta = 0._R_P  !< Real-axis limit of the stability polynomial.
endtype rkc_form

type :: williamson_2n_form
   !< Williamson 2N low-storage form.
   integer(I4P)           :: stages = 0_I4P !< Stages number s.
   real(R_P), allocatable :: a(:)           !< A_i [s], A_1 = 0.
   real(R_P), allocatable :: b(:)           !< B_i [s].
endtype williamson_2n_form


integer, parameter :: RB = R8P !< The axis bounds' kind: R8P in every build. In R4P the stability polynomial of a scheme
                               !< of 12 to 14 stages loses its small coefficients to cancellation, and the scan finds false
                               !< crossings (lsrk-124's imaginary bound 7.06 instead of 10.95, lsrk-144's real one 17.49
                               !< instead of 18.52): the bounds are host scalars, so they are computed in R8P and returned in R_P.
contains
   pure function butcher_from_shu_osher(so, order) result(bt)
   !< Butcher tableau of a Shu–Osher form.
   !<
   !< Each stage is written as \(Y_i = u^n + \Delta t \sum_j B_{ij} F(Y_j)\): row i of B is the alpha-weighted sum of
   !< the rows k < i plus `beta(i,k)` on column k. Rows 1..s give A, row s+1 gives b, and c = A·1. The summation order
   !< is that of ADAM's `ssp_tableau` (k ascending, the alpha term before the beta term), so a Shu–Osher form with the
   !< same coefficients gives the same tableau bitwise.
   type(shu_osher_form),   intent(in)           :: so    !< Shu–Osher form.
   integer(I4P),           intent(in), optional :: order !< Declared order.
   type(butcher_tableau)                        :: bt    !< Butcher tableau.
   real(R_P), allocatable                       :: bb(:,:) !< Stage coefficients [s+1, s].
   integer(I4P)                                 :: i, k    !< Counters.

   associate(s=>so%stages)
   allocate(bb(s+1,s))
   bb = 0._R_P
   do i=2, s+1
      do k=1, i-1
         bb(i,:) = bb(i,:) + so%alpha(i,k) * bb(k,:)
         bb(i,k) = bb(i,k) + so%beta(i,k)
      enddo
   enddo
   bt%stages = s
   ! allocated before the assignments, as ADAM does: nvfortran 26.9 leaves an unallocated allocatable component
   ! unallocated when assigned the result of sum(..., dim=2)
   allocate(bt%a(s,s), bt%b(s), bt%c(s))
   bt%a = bb(1:s,:)
   bt%b = bb(s+1,:)
   bt%c = sum(bt%a, dim=2)
   endassociate
   if (present(order)) bt%order = order
   bt%ssp_coefficient = ssp_coefficient(so)
   endfunction butcher_from_shu_osher

   pure function shu_osher_from_2r(r) result(so)
   !< Shu–Osher form of a two-register form: alpha(i+1,1) = a_i, alpha(i+1,i) += b_i, beta(i+1,i) = c_i.
   type(shu_osher_2r_form), intent(in) :: r  !< Two-register form.
   type(shu_osher_form)                :: so !< Shu–Osher form.
   integer(I4P)                        :: i  !< Counter.

   associate(s=>r%stages)
   so%stages = s
   allocate(so%alpha(s+1,s), so%beta(s+1,s))
   so%alpha = 0._R_P
   so%beta = 0._R_P
   do i=1, s
      so%alpha(i+1,1) = so%alpha(i+1,1) + r%a(i)
      so%alpha(i+1,i) = so%alpha(i+1,i) + r%b(i)
      so%beta(i+1,i) = r%c(i)
   enddo
   endassociate
   endfunction shu_osher_from_2r

   pure function butcher_from_shu_osher_2r(r, order) result(bt)
   !< Butcher tableau of a two-register Shu–Osher form.
   type(shu_osher_2r_form), intent(in)           :: r     !< Two-register form.
   integer(I4P),            intent(in), optional :: order !< Declared order.
   type(butcher_tableau)                         :: bt    !< Butcher tableau.

   bt = butcher_from_shu_osher(shu_osher_from_2r(r), order)
   endfunction butcher_from_shu_osher_2r

   pure function butcher_from_williamson_2n(w, order) result(bt)
   !< Butcher tableau of a Williamson 2N form.
   !<
   !< \(\Delta Q_i = \sum_j D_{ij} \Delta t F(Y_j)\) with \(D_i = A_i D_{i-1} + e_i\); the stage rows follow
   !< \(Y_{i+1} = Y_i + B_i D_i\). Rows 1..s give A, row s+1 gives b, and c = A·1.
   type(williamson_2n_form), intent(in)           :: w       !< Williamson 2N form.
   integer(I4P),             intent(in), optional :: order   !< Declared order.
   type(butcher_tableau)                          :: bt      !< Butcher tableau.
   real(R_P), allocatable                         :: yy(:,:) !< Stage coefficients [s+1, s].
   real(R_P), allocatable                         :: dd(:)   !< Coefficients of Delta Q [s].
   integer(I4P)                                   :: i       !< Counter.

   associate(s=>w%stages)
   allocate(yy(s+1,s), dd(s))
   yy = 0._R_P
   dd = 0._R_P
   do i=1, s
      dd = w%a(i) * dd
      dd(i) = dd(i) + 1._R_P
      yy(i+1,:) = yy(i,:) + w%b(i) * dd
   enddo
   bt%stages = s
   allocate(bt%a(s,s), bt%b(s), bt%c(s)) ! before the assignments (see butcher_from_shu_osher)
   bt%a = yy(1:s,:)
   bt%b = yy(s+1,:)
   bt%c = sum(bt%a, dim=2)
   endassociate
   if (present(order)) bt%order = order
   endfunction butcher_from_williamson_2n

   pure function is_explicit(bt) result(yes)
   !< True when the tableau is strictly lower triangular (and not an additive pair, whose implicit tableau is not).
   type(butcher_tableau), intent(in) :: bt  !< Butcher tableau.
   logical                           :: yes !< Explicit scheme.
   integer(I4P)                      :: i   !< Counter.

   yes = .not. allocated(bt%a_im)
   if (.not. yes) return
   do i=1, bt%stages
      if (any(bt%a(i,i:) /= 0._R_P)) then
         yes = .false.
         return
      endif
   enddo
   endfunction is_explicit

   pure function is_fully_implicit(bt) result(yes)
   !< True when A has a nonzero entry above its diagonal (Gauss, Radau IIA, Lobatto IIIC: #17): the stages couple, and
   !< no stage follows from the ones before it; false for an additive pair, whose two tableaux are lower triangular.
   type(butcher_tableau), intent(in) :: bt  !< Butcher tableau.
   logical                           :: yes !< Fully implicit scheme.
   integer(I4P)                      :: i   !< Counter.

   yes = .false.
   if (allocated(bt%a_im) .or. .not. allocated(bt%a)) return
   do i=1, bt%stages - 1_I4P
      if (any(bt%a(i,i+1:) /= 0._R_P)) then
         yes = .true.
         return
      endif
   enddo
   endfunction is_fully_implicit

   pure function one_sign_columns(bt) result(yes)
   !< True when every column k of the explicit tableau, a(k+1:s,k) and b(k), has one sign (zeros allowed): what a
   !< downwind scheme needs (#16), each stage evaluating F where its column is >= 0 and F~ where it is <= 0 (Ruuth &
   !< Spiteri 2004, Eq. (2.3)). A column whose b(k) is zero must be zero.
   type(butcher_tableau), intent(in) :: bt  !< Butcher tableau.
   logical                           :: yes !< One sign per column.
   integer(I4P)                      :: k   !< Column.
   real(R_P)                         :: sg  !< The sign of the column, that of b(k).

   yes = .true.
   do k=1, bt%stages
      sg = sign(1._R_P, bt%b(k))
      if (bt%b(k) == 0._R_P) then
         if (any(bt%a(k+1:bt%stages,k) /= 0._R_P)) yes = .false.
      elseif (any(sg * bt%a(k+1:bt%stages,k) < 0._R_P)) then
         yes = .false.
      endif
      if (.not. yes) return
   enddo
   endfunction one_sign_columns

   pure function downwind_ssp_coefficient(bt) result(c)
   !< The SSP coefficient of an explicit tableau with one sign per column (one_sign_columns) when the stages of its
   !< negative columns evaluate the downwind residual F~ (#16): Kraaijevanger's radius of absolute monotonicity of |K|,
   !< K = [[A, 0], [b^T, 0]] (Ruuth & Spiteri 2004; notes/downwind.md). With P = (I + r|K|)^-1, the stages are a convex
   !< combination of forward Euler steps with F and backward ones with F~ of size dt/r while P|K| >= 0 and P 1 >= 0; C
   !< is the largest such r, found by bisection (the set of such r is an interval). An entry that vanishes at the
   !< optimum comes out at about the coefficients' rounding: violations below 16 eps(R_P), relative to the largest
   !< entry, are not counted (notes/analysis.py's rule). The radius overshoots in proportion to that tolerance: with
   !< the printed 15 digits, 16 eps gives the published C within 4.1e-14 in R8P, 64 eps 1.7e-13, while 4 eps reads
   !< the rounding of a vanishing entry as a violation (C 1e-7 too small). 0 for a tableau with a column of both
   !< signs, or not SSP.
   type(butcher_tableau), intent(in) :: bt   !< Butcher tableau, explicit.
   real(R_P)                         :: c    !< SSP coefficient with F~ on the negative columns.
   real(R_P), parameter              :: TOL = 16._R_P * epsilon(1._R_P) !< Above the typed digits' rounding.
   real(R_P), allocatable            :: k(:,:)  !< |K|.
   real(R_P)                         :: lo, up  !< Bracket.
   integer(I4P)                      :: n, it   !< Size, iteration.

   c = 0._R_P
   if (.not. one_sign_columns(bt)) return
   n = bt%stages + 1_I4P
   allocate(k(n,n))
   k = 0._R_P
   k(1:bt%stages,1:bt%stages) = abs(bt%a)
   k(n,1:bt%stages) = abs(bt%b)
   if (.not. monotone(sqrt(TOL))) return
   lo = 0._R_P ; up = 1._R_P
   do it=1, 60 ! bracket: C is below 2^60 for every scheme of the catalogue
      if (.not. monotone(up)) exit
      lo = up ; up = 2._R_P * up
   enddo
   do it=1, 200
      if (up - lo <= 4._R_P * epsilon(1._R_P) * up) exit
      c = 0.5_R_P * (lo + up)
      if (monotone(c)) then
         lo = c
      else
         up = c
      endif
   enddo
   c = lo
   contains
      pure function monotone(r) result(yes)
      !< P|K| >= 0 and P 1 >= 0 at r, P = (I + r|K|)^-1, by forward substitution (|K| is strictly lower triangular).
      real(R_P), intent(in) :: r          !< Radius tried.
      logical               :: yes        !< Absolutely monotonic at r.
      real(R_P)             :: pk(n,n)    !< P|K|.
      real(R_P)             :: p1(n)      !< P 1.
      integer(I4P)          :: i          !< Row.

      do i=1, n ! (I + r|K|) X = Y row by row: X(i,:) = Y(i,:) - r sum_{j<i} |K|(i,j) X(j,:)
         pk(i,:) = k(i,:) - r * matmul(k(i,1:i-1), pk(1:i-1,:))
         p1(i) = 1._R_P - r * dot_product(k(i,1:i-1), p1(1:i-1))
      enddo
      yes = all(pk >= -TOL * max(1._R_P, maxval(abs(pk)))) .and. all(p1 >= -TOL)
      endfunction monotone
   endfunction downwind_ssp_coefficient

   pure function imex_low_storage_depth(bt) result(r)
   !< The low-storage depth of an additive pair (Cavaglieri & Bewley 2015, [rR]): the smallest r >= 2 with
   !< a(i,j) = b_j and a_im(i,j) = b_im(j) for every j < i - r + 1 (each tableau with its own weights); a stage then needs
   !< only the derivatives of the r - 1 stages before it beyond the running sum q^n + dt sum_j (b_j K^E_j + b_im(j)
   !< K^I_j). 0 for a scheme that is not a pair.
   type(butcher_tableau), intent(in) :: bt  !< Butcher tableau.
   integer(I4P)                      :: r   !< Depth.
   integer(I4P)                      :: i, j !< Counters.
   logical                           :: ok  !< Structure holds.

   r = 0_I4P
   if (.not. allocated(bt%a_im)) return
   do r=2_I4P, max(2_I4P, bt%stages)
      ok = .true.
      do i=1, bt%stages
         do j=1, i - r
            ok = ok .and. bt%a(i,j) == bt%b(j) .and. bt%a_im(i,j) == bt%b_im(j)
         enddo
      enddo
      if (ok) return
   enddo
   endfunction imex_low_storage_depth

   pure function is_additive(bt) result(yes)
   !< True for an additive (IMEX) pair: the tableau carries an implicit tableau (a_im, b_im, c_im) besides a, b, c.
   type(butcher_tableau), intent(in) :: bt  !< Butcher tableau.
   logical                           :: yes !< An additive pair.

   yes = allocated(bt%a_im)
   endfunction is_additive

   pure function ssp_coefficient(so) result(ssp)
   !< SSP coefficient of a Shu–Osher form: \(\min \alpha_{ik} / \beta_{ik}\) over \(\beta_{ik} > 0\).
   !<
   !< 0 when a coefficient is negative, or when \(\beta_{ik} > 0\) with \(\alpha_{ik} = 0\): the form is then not a
   !< convex combination of forward-Euler steps. It is the coefficient of this representation, a lower bound of the
   !< scheme's optimal one; the catalogue stores the optimal representations.
   type(shu_osher_form), intent(in) :: so  !< Shu–Osher form.
   real(R_P)                        :: ssp !< SSP coefficient.
   integer(I4P)                     :: i, k !< Counters.

   ssp = 0._R_P
   if (any(so%alpha < 0._R_P) .or. any(so%beta < 0._R_P)) return
   ssp = huge(1._R_P)
   do i=2, so%stages+1
      do k=1, i-1
         if (so%beta(i,k) > 0._R_P) then
            if (so%alpha(i,k) <= 0._R_P) then
               ssp = 0._R_P
               return
            endif
            ssp = min(ssp, so%alpha(i,k) / so%beta(i,k))
         endif
      enddo
   enddo
   if (ssp == huge(1._R_P)) ssp = 0._R_P
   endfunction ssp_coefficient
   pure function euler_step_fractions(so) result(f)
   !< Per stage k, the largest forward-Euler step its residual takes in a Shu–Osher form, as a fraction of the step:
   !< \(f_k = \max_{i > k,\ \beta_{ik} > 0} \beta_{ik} / \alpha_{ik}\).
   !<
   !< Stage i of the form is the convex combination \(Y_i = \sum_{k<i} \alpha_{ik} (Y_k + \Delta t\, (\beta_{ik} /
   !< \alpha_{ik}) F(Y_k))\): the residual of stage k enters forward-Euler steps of \(\Delta t\, \beta_{ik} /
   !< \alpha_{ik}\). A limiter that makes \(Y_k + \tau F(Y_k)\) admissible (positive, bounded) for \(\tau = f_k
   !< \Delta t\) makes it so for every \(0 \le \tau \le f_k \Delta t\) (a convex combination of \(Y_k\) and that
   !< state), hence every later stage and the step. \(\max_k f_k = 1 / C\), C the SSP coefficient of the form.
   !< Every \(f_k\) is 0 when the form is not a convex combination of forward-Euler steps (a negative coefficient, or
   !< \(\beta_{ik} > 0\) with \(\alpha_{ik} = 0\): `ssp_coefficient` is 0 then), and \(f_k = 0\) for a stage whose
   !< residual no later stage uses.
   type(shu_osher_form), intent(in) :: so             !< Shu–Osher form.
   real(R_P)                        :: f(so%stages)   !< Forward-Euler fractions [s].
   integer(I4P)                     :: i, k           !< Counters.

   f = 0._R_P
   if (ssp_coefficient(so) <= 0._R_P) return
   do k=1, so%stages
      do i=k+1, so%stages+1
         if (so%beta(i,k) > 0._R_P) f(k) = max(f(k), so%beta(i,k) / so%alpha(i,k))
      enddo
   enddo
   endfunction euler_step_fractions
   pure function stability_polynomial(bt) result(g)
   !< Coefficients of the stability polynomial of an explicit tableau, \(R(z) = \sum_{k=0}^{s} g_k z^k\):
   !< \(g_0 = 1\), \(g_k = b^T A^{k-1} \mathbf 1\).
   type(butcher_tableau), intent(in) :: bt                 !< Butcher tableau (explicit).
   real(R_P)                         :: g(0:bt%stages)     !< Coefficients.
   real(R_P)                         :: v(bt%stages)       !< A^{k-1} 1.
   integer(I4P)                      :: k                  !< Counter.

   g(0) = 1._R_P
   v = 1._R_P
   do k=1, bt%stages
      g(k) = sum(bt%b * v)
      v = matmul(bt%a, v)
   enddo
   endfunction stability_polynomial

   pure function stability_polynomial_rb(bt) result(g)
   !< stability_polynomial in RB: the axis bounds' kind (R8P, also in a single-precision build).
   type(butcher_tableau), intent(in) :: bt             !< Butcher tableau (explicit).
   real(RB)                          :: g(0:bt%stages) !< Coefficients.
   real(RB)                          :: v(bt%stages)   !< A^{k-1} 1.
   integer(I4P)                      :: k              !< Counter.

   g(0) = 1._RB
   v = 1._RB
   do k=1, bt%stages
      g(k) = sum(real(bt%b, RB) * v)
      v = matmul(real(bt%a, RB), v)
   enddo
   endfunction stability_polynomial_rb

   pure function imag_axis_bound(bt) result(beta)
   !< The imaginary-axis stability bound: the largest \(\beta\) with \(|R(iy)| \le 1\) for \(|y| \le \beta\), 0 when
   !< none (euler, ssp-22). The step of an oscillatory mode of frequency \(\omega\) (a gyration, a wave) is stable
   !< for \(\omega \Delta t \le \beta\).
   !<
   !< \(P(w) = |R(iy)|^2 - 1\) is a polynomial in \(w = y^2\); its coefficients of \(w^j\), \(2j \le p\), vanish
   !< for a scheme of order p (\(R\) agrees with \(e^z\) to \(z^p\)) and are set to 0, so that the rounding of the
   !< tableau's digits does not decide the sign near 0 (for y <= 1 only: beyond, P is evaluated as computed); so are the
   !< later ones within 64 eps of the sum of their terms' magnitudes (a scheme whose R agrees with \(e^z\) beyond its
   !< order: shanks-7b, to \(z^8\)).
   !< \(\beta = 0\) when the lowest remaining coefficient is
   !< positive, else \(\sqrt{w^*}\), \(w^*\) the first point where \(P\) turns positive (a scan of \(y\) by
   !< 1e-3, then bisection to round-off). Computed in R8P (RB) whatever R_P is, from the tableau's R_P coefficients.
   type(butcher_tableau), intent(in) :: bt          !< Butcher tableau (explicit).
   real(R_P)                         :: beta        !< Bound.
   real(RB)                          :: bound       !< Bound, in RB.
   real(RB)                         :: g(0:bt%stages), pw(0:bt%stages) !< R's coefficients; P's in w.
   real(RB)                         :: pf(0:bt%stages) !< P's coefficients as computed, before the zeroing.
   real(RB)                         :: pa(0:bt%stages) !< The sums of |terms| of P's coefficients: their rounding.
   real(RB)                         :: re(0:bt%stages), im(0:bt%stages) !< Re R(iy) and Im R(iy)/y as polynomials in w.
   real(RB)                         :: lo, hi, mid !< Bisection.
   integer(I4P)                      :: j, k, s     !< Counters, stages.

   s = bt%stages
   g = stability_polynomial_rb(bt)
   re = 0._RB ; im = 0._RB
   do k=0, s
      if (mod(k, 2_I4P) == 0_I4P) then
         re(k/2) = re(k/2) + (-1._RB)**(k/2) * g(k)
      else
         im((k-1)/2) = im((k-1)/2) + (-1._RB)**((k-1)/2) * g(k)
      endif
   enddo
   pw = 0._RB ; pa = 0._RB
   do j=0, s
      do k=0, s - j
         pw(j+k) = pw(j+k) + re(j) * re(k)
         pa(j+k) = pa(j+k) + abs(re(j) * re(k))
         if (j + k + 1 <= s) then
            pw(j+k+1) = pw(j+k+1) + im(j) * im(k)
            pa(j+k+1) = pa(j+k+1) + abs(im(j) * im(k))
         endif
      enddo
   enddo
   pw(0) = pw(0) - 1._RB
   pf = pw
   do j=0, s
      ! zero for the order, or zero to the rounding of the tableau's R_P digits (shanks-7b: R agrees with e^z to z^8,
      ! so the coefficient of w^4 is 0, and its computed sign was the compiler's)
      if (2 * j <= bt%order .or. abs(pw(j)) <= 64._RB * real(epsilon(1._R_P), RB) * pa(j)) pw(j) = 0._RB
   enddo
   beta = 0._R_P
   do j=0, s
      if (pw(j) > 0._RB) return
      if (pw(j) < 0._RB) exit
   enddo
   if (all(pw == 0._RB)) then
      beta = huge(1._R_P)
      return
   endif
   hi = 0._RB
   do while (p_of(hi + 1.e-3_RB) <= 0._RB .and. hi < 100._RB)
      hi = hi + 1.e-3_RB
   enddo
   lo = hi ; hi = hi + 1.e-3_RB
   do k=1, 100
      mid = 0.5_RB * (lo + hi)
      if (p_of(mid) <= 0._RB) then ; lo = mid ; else ; hi = mid ; endif
   enddo
   bound = lo
   beta = real(bound, R_P)
   contains
      pure function p_of(y) result(p)
      !< P(y^2), Horner: with the low coefficients zeroed for y <= 1, where their rounding would decide the sign, and
      !< as computed beyond, where zeroing them would shift P by their rounding times w^j: for an R4P tableau of 12
      !< stages that is 1e-3 at y = 10.5, larger than the margin of |R|^2 there (lsrk-124: 1.5e-4).
      real(RB), intent(in) :: y
      real(RB)             :: p
      integer(I4P)          :: i

      if (y <= 1._RB) then
         p = pw(s)
         do i=s-1, 0, -1
            p = p * y**2 + pw(i)
         enddo
      else
         p = pf(s)
         do i=s-1, 0, -1
            p = p * y**2 + pf(i)
         enddo
      endif
      endfunction p_of
   endfunction imag_axis_bound

   pure function real_axis_bound(bt) result(beta)
   !< The real-axis stability bound: the largest \(\beta\) with \(|R(-x)| \le 1\) for \(0 \le x \le \beta\) (a decay of
   !< rate \(\lambda\) is stable for \(\lambda \Delta t \le \beta\)); a scan by 1e-3, then bisection. Computed in
   !< R8P (RB) whatever R_P is, from the tableau's R_P coefficients.
   type(butcher_tableau), intent(in) :: bt          !< Butcher tableau (explicit).
   real(R_P)                         :: beta        !< Bound.
   real(RB)                          :: bound       !< Bound, in RB.
   real(RB)                         :: g(0:bt%stages) !< R's coefficients.
   real(RB)                         :: lo, hi, mid !< Bisection.
   integer(I4P)                      :: k           !< Counter.

   g = stability_polynomial_rb(bt)
   hi = 0._RB
   do while (abs(r_of(-(hi + 1.e-3_RB))) <= 1._RB .and. hi < 100._RB)
      hi = hi + 1.e-3_RB
   enddo
   lo = hi ; hi = hi + 1.e-3_RB
   do k=1, 100
      mid = 0.5_RB * (lo + hi)
      if (abs(r_of(-mid)) <= 1._RB) then ; lo = mid ; else ; hi = mid ; endif
   enddo
   bound = lo
   beta = real(bound, R_P)
   contains
      pure function r_of(x) result(r)
      !< R(x), Horner.
      real(RB), intent(in) :: x
      real(RB)             :: r
      integer(I4P)          :: i

      r = g(bt%stages)
      do i=bt%stages-1, 0, -1
         r = r * x + g(i)
      enddo
      endfunction r_of
   endfunction real_axis_bound

   elemental function embedded_step_size(dt, err, tol, embedded_order) result(dt_new)
   !< FOODIE's step-size rule for an embedded pair: dt_new = 0.9 dt (tol / err)^(1/(p_hat + 1)) when the error exceeds
   !< the tolerance (the step is rejected, and redone with dt_new), dt itself otherwise. err is the caller's norm of
   !< the error estimate (stepper%step_error gives its parts: the largest scaled error and the sum of their squares,
   !< to reduce over the boxes and the ranks), p_hat the embedded order (butcher_tableau%embedded_order).
   real(R_P),    intent(in) :: dt             !< The step just tried.
   real(R_P),    intent(in) :: err            !< Its error, in the norm of the caller's choice.
   real(R_P),    intent(in) :: tol            !< The tolerance on that norm.
   integer(I4P), intent(in) :: embedded_order !< Order of the embedded weights.
   real(R_P)                :: dt_new         !< The step to try next.

   dt_new = dt
   if (err > tol) dt_new = 0.9_R_P * dt * (tol / err)**(1._R_P / real(embedded_order + 1, R_P))
   endfunction embedded_step_size

   pure function dense_weights(bt, theta) result(w)
   !< The weights b_i(theta) of a continuous extension at theta in [0, 1] (Horner on b_dense's columns): the state at
   !< t^n + theta dt is u = q^n + dt sum_i b_i(theta) R_i; b_i(1) = b_i. Zero weights if the scheme has none.
   type(butcher_tableau), intent(in) :: bt            !< Butcher tableau.
   real(R_P),             intent(in) :: theta         !< Fraction of the step.
   real(R_P)                         :: w(bt%stages)  !< Weights.
   integer(I4P)                      :: j             !< Counter.

   w = 0._R_P
   if (.not. allocated(bt%b_dense)) return
   do j=size(bt%b_dense, 2), 1, -1
      w = (w + bt%b_dense(:,j)) * theta
   enddo
   endfunction dense_weights
endmodule selah_tableaux
