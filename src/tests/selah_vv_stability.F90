!< SELAH verification A5: the linear stability of every Runge–Kutta scheme, from the library's own tableaux.
program selah_vv_stability
!< SELAH verification A5: the linear stability of every Runge–Kutta scheme, from the library's own tableaux.
!<
!< For y' = lambda y a step multiplies y by R(z), z = lambda dt. For an explicit tableau R is the polynomial
!< R(z) = 1 + sum_{j=1..s} b^T A^{j-1} 1 z^j, computed here from butcher(scheme) in quadruple precision (QP; R8P where
!< the compiler has no quad kind). Asserted:
!<+ the first p+1 coefficients are those of exp(z), 1/j! (the order p, through the tall trees);
!<+ the limits on the negative real axis and on the imaginary axis match the closed forms where they are known:
!<  euler and ssp-22 -2 and 0; ssp-33 -2.512745 and sqrt(3); rk4 -2.785294 and 2 sqrt(2); and, for the 2N schemes ported
!<  from FOODIE (#10), the limits notes/foodie-port-check.py computes in 60 digits;
!<+ an SSP scheme with coefficient C is stable on the disc |z + C| <= C (checked on 720 points of its boundary), so
!<  its real-axis limit is at most -2C.
!< Report mode (SELAH_VV_DIR): |R| on a grid around each scheme's region (stability-<scheme>.dat), the coefficients
!< and the limits (stability-summary.dat), and every tableau's A and b with its stored SSP coefficient (tableaux.dat:
!< notes/analysis-check.py reads its committed copy notes/methods/library-tableaux.dat, for the schemes typed only in
!< Fortran), and their stored low-storage forms (forms.dat: the Shu–Osher alpha and beta, the Williamson 2N A and B;
!< committed copy notes/methods/library-forms.dat, for the internal amplification of each form, #14 1.2).
!< And the linear-SSP family's tableaux (lssp-tableaux.dat, copied to notes/methods/library-lssp.dat, #14 1.6).
use selah, lib_stability_polynomial => stability_polynomial
use selah_test_tools, only : QP, check, failures
use selah_vv_cases
implicit none
real(QP), parameter   :: PI_Q = acos(-1._QP)
real(QP), parameter   :: TOL = max(1.e-9_QP, 1.e3_QP * real(epsilon(1._R_P), QP)) !< R4P coefficients: ~1e-4
real(QP), parameter   :: TOL_PORT = merge(1.e-3_QP, 1.e-2_QP, epsilon(1._R_P) < 1.e-10_R_P) !< The limits of #10's schemes
real(QP), parameter   :: TOL_AXIS = 64._QP * real(epsilon(1._R_P), QP) !< |R| - 1 allowed on the imaginary axis: the
                                                                       !< rounding of the coefficients
type(butcher_tableau) :: bt
real(QP), allocatable :: coef(:)
real(QP)              :: xr, yi
integer               :: s, i, j, us, ut, uf
type(shu_osher_form)     :: so
type(williamson_2n_form) :: wn
character(:), allocatable :: name

if (vv_report()) call vv_open('stability-summary.dat', us, &
                              'scheme stages order real_limit imag_limit ssp_coefficient coef_0..coef_s (R(z) = sum coef_j z^j)')
if (vv_report()) call vv_open('tableaux.dat', ut, &
                              'scheme stages order ssp_coefficient embedded_order (stored form); then the s rows of A; '// &
                              'then b; then b_hat when embedded_order > 0 (R8P digits)')
if (vv_report()) call vv_open('forms.dat', uf, &
                              'scheme form stages; shu-osher: s+1 rows of alpha, s+1 rows of beta; williamson-2n: A, B')
do s=1, size(RK_SCHEMES)
   name = trim(RK_SCHEMES(s))
   bt = butcher(name)
   coef = stability_polynomial(bt)
   call check(all([(abs(coef(j+1) - 1._QP / gamma(real(j+1, QP))) < TOL, j=0, bt%order)]), &
              name//': R(z) agrees with exp(z) up to z^p')
   xr = real_limit(coef) ; yi = imag_limit(coef)
   ! no interval when the lowest coefficient of |R(iy)|^2 - 1 the order leaves is positive (cash-karp-54): the 1 + TOL_AXIS
   ! of the bisection would report the width it opens (0.0216 in R8P)
   if (no_interval(coef, bt%order)) yi = 0._QP
   print '(A,2F12.6,A,2F12.6)', '        '//name//' real and imaginary limits:', real(xr, R8P), real(yi, R8P), &
                                '; the library''s:', -real(real_axis_bound(bt), R8P), real(imag_axis_bound(bt), R8P)
   ! the library's bounds (selah_tableaux, R_P arithmetic) against this QP bisection
   ! the library decides "no interval" from the lowest coefficient of |R(iy)|^2 - 1 that the order leaves (the
   ! bisection's 1 + TOL_AXIS opens one of width (TOL_AXIS / c)^(1/2m): 0.59 for cash-karp-54 in R4P), and it ends the
   ! interval at |R| = 1, the bisection at 1 + TOL_AXIS: TOL_AXIS / (d|R|/dy) apart, 0.014 for dopri-54 in R4P
   ! a pair whose |R(iy)| stays within the coefficients' rounding of 1 over a stretch of the axis (pp-54a, tsit-pap-86,
   ! enright-ver-87, verner-89 in R4P: |R| - 1 below 64 eps up to y ~ 1 to 3) has no limit that rounding resolves: there
   ! the two agree when |R(iy)| - 1 stays within 1e3 TOL_AXIS between them
   call check((abs(real(imag_axis_bound(bt), QP) - merge(0._QP, yi, no_interval(coef, bt%order) .or. yi < 0.1_QP)) < &
               max(1.e-6_QP, 1.e3_QP*TOL_AXIS, 4._QP*TOL_AXIS/imag_slope(coef, yi)) .or. &
               flat_between(coef, real(imag_axis_bound(bt), QP), yi, 1.e3_QP*TOL_AXIS)) .and. &
              abs(real(real_axis_bound(bt), QP) + xr) < max(1.e-6_QP, 1.e3_QP*TOL_AXIS), &
              name//': imag_axis_bound and real_axis_bound agree with the bisection')
   select case(name)
   case('euler', 'ssp-22')
      ! no interval on the imaginary axis: |R(iy)| - 1 ~ y^4/8 (ssp-22), so the rounding opens one up to (8 TOL_AXIS)^(1/4)
      call check(abs(xr + 2._QP) < TOL .and. yi <= (8._QP * TOL_AXIS)**0.25_QP + 1.e-3_QP, name//': limits -2 and 0')
   case('ssp-33')
      call check(abs(xr + 2.5127453266183286_QP) < TOL .and. abs(yi - sqrt(3._QP)) < TOL, &
                 name//': limits -2.512745 and sqrt(3)')
   case('rk4')
      call check(abs(xr + 2.7852935634761548_QP) < TOL .and. abs(yi - 2._QP*sqrt(2._QP)) < TOL, &
                 name//': limits -2.785294 and 2 sqrt(2)')
   ! the 2N schemes of #10: the limits computed in 60 digits by notes/foodie-port-check.py, within 1e-3 (R4P: 1e-2)
   case('lsrk-64')
      call check(abs(xr + 3.22891898357_QP) < TOL_PORT .and. abs(yi - 4.89476447069_QP) < TOL_PORT, &
                 name//': limits -3.228919 and 4.894764 (60 digits)')
   case('lsrk-74')
      call check(abs(xr + 3.95746745007_QP) < TOL_PORT .and. abs(yi - 5.67698878951_QP) < TOL_PORT, &
                 name//': limits -3.957467 and 5.676989 (60 digits)')
   case('lsrk-124')
      call check(abs(xr + 4.04650360578_QP) < TOL_PORT .and. abs(yi - 10.9537944392_QP) < TOL_PORT, &
                 name//': limits -4.046504 and 10.953794 (60 digits)')
   case('lsrk-134')
      call check(abs(xr + 10.9261607958_QP) < TOL_PORT .and. abs(yi - 6.54910181076_QP) < TOL_PORT, &
                 name//': limits -10.926161 and 6.549102 (60 digits)')
   case('lsrk-144')
      call check(abs(xr + 18.5214680639_QP) < TOL_PORT .and. abs(yi - 6.07932816394_QP) < TOL_PORT, &
                 name//': limits -18.521468 and 6.079328 (60 digits)')
   endselect
   if (bt%ssp_coefficient > 0._R_P) then
      call check(disc_stable(coef, real(bt%ssp_coefficient, QP)), name//': stable on the disc |z + C| <= C (SSP)')
      call check(xr <= -2._QP * real(bt%ssp_coefficient, QP) + TOL, name//': real limit <= -2C')
   endif
   if (vv_report()) then
      write(us, '(A,2I4,3ES24.15,*(ES24.15))') name, bt%stages, bt%order, real(xr, R8P), real(yi, R8P), &
            real(bt%ssp_coefficient, R8P), real(coef, R8P)
      call write_grid(name, coef, xr, yi)
      write(ut, '(A,2I4,ES26.17E3,I4)') name, bt%stages, bt%order, real(bt%ssp_coefficient, R8P), bt%embedded_order
      do i=1, bt%stages
         write(ut, '(*(ES26.17E3))') real(bt%a(i,:), R8P)
      enddo
      write(ut, '(*(ES26.17E3))') real(bt%b, R8P)
      if (bt%embedded_order > 0) write(ut, '(*(ES26.17E3))') real(bt%b_hat, R8P)
      so = shu_osher(name)
      if (so%stages > 0) then
         write(uf, '(A,1X,A,I4)') name, 'shu-osher', so%stages
         do i=1, so%stages + 1
            write(uf, '(*(ES26.17E3))') real(so%alpha(i,:), R8P)
         enddo
         do i=1, so%stages + 1
            write(uf, '(*(ES26.17E3))') real(so%beta(i,:), R8P)
         enddo
      endif
      wn = williamson_2n(name)
      if (wn%stages > 0) then
         write(uf, '(A,1X,A,I4)') name, 'williamson-2n', wn%stages
         write(uf, '(*(ES26.17E3))') real(wn%a, R8P)
         write(uf, '(*(ES26.17E3))') real(wn%b, R8P)
      endif
   endif
enddo
if (vv_report()) close(us)
if (vv_report()) close(ut)
if (vv_report()) then ! the linear-SSP family, for its linear order and SSP coefficient (#14 1.6): lssp-tableaux.dat
   call vv_open('lssp-tableaux.dat', ut, 'scheme stages order ssp_coefficient embedded_order; A; b (R8P digits)')
   do s=2, LSSP_MAX_STAGES
      do j=1, 2
         name = lssp_name(int(s, I4P), j == 1)
         bt = butcher(name)
         write(ut, '(A,2I4,ES26.17E3,I4)') name, bt%stages, bt%order, real(bt%ssp_coefficient, R8P), 0
         do i=1, bt%stages
            write(ut, '(*(ES26.17E3))') real(bt%a(i,:), R8P)
         enddo
         write(ut, '(*(ES26.17E3))') real(bt%b, R8P)
      enddo
   enddo
   close(ut)
endif
if (vv_report()) close(uf)
if (failures > 0) error stop 'selah_vv_stability: failed'
print '(A)', 'selah_vv_stability: ok'

contains
   function stability_polynomial(bt) result(c)
   !< c(j+1) = b^T A^{j-1} 1 (c(1) = 1): R(z) = sum_j c(j+1) z^j, in QP.
   type(butcher_tableau), intent(in) :: bt
   real(QP), allocatable             :: c(:), a(:,:), v(:)
   integer                           :: j

   a = real(bt%a, QP)
   allocate(c(bt%stages+1)) ; c(1) = 1._QP
   v = [(1._QP, j=1, bt%stages)]
   do j=1, bt%stages
      c(j+1) = sum(real(bt%b, QP) * v)
      v = matmul(a, v)
   enddo
   endfunction stability_polynomial

   pure function no_interval(c, p) result(none)
   !< True when |R(iy)|^2 - 1 = sum_j w_j y^(2j) has its lowest coefficient with 2j > p positive: no interval of the
   !< imaginary axis around 0, whatever the rounding (the library's criterion, selah_tableaux imag_axis_bound).
   real(QP),     intent(in) :: c(:) !< R's coefficients, c(1) = 1.
   integer(I4P), intent(in) :: p    !< Order.
   logical                  :: none
   real(QP)                 :: re(0:size(c)), im(0:size(c)), w(0:2*size(c))
   integer                  :: m, n, s

   s = size(c) - 1
   re = 0._QP ; im = 0._QP ; w = 0._QP
   ! (the indices m, n: the separation check reads i, j, k plus an offset as a stencil)
   do n=0, s
      if (mod(n, 2) == 0) then
         re(n/2) = re(n/2) + (-1._QP)**(n/2) * c(n+1)
      else
         im((n-1)/2) = im((n-1)/2) + (-1._QP)**((n-1)/2) * c(n+1)
      endif
   enddo
   do m=0, s
      do n=0, s
         w(m+n) = w(m+n) + re(m) * re(n)
         w(m+n+1) = w(m+n+1) + im(m) * im(n)
      enddo
   enddo
   w(0) = w(0) - 1._QP
   none = .false.
   do m=0, 2*s
      if (2 * m <= p) cycle
      if (w(m) > 0._QP) then
         none = .true. ; return
      endif
      if (w(m) < 0._QP) return
   enddo
   endfunction no_interval

   pure function flat_between(c, y1, y2, band) result(flat)
   !< |R(iy)| - 1 <= band at 400 points of [min(y1, y2), max(y1, y2)]: the axis there is within the rounding of 1.
   real(QP), intent(in) :: c(:), y1, y2, band
   logical              :: flat
   integer              :: j
   real(QP)             :: y

   flat = .true.
   do j=0, 400
      y = min(y1, y2) + (max(y1, y2) - min(y1, y2)) * j / 400._QP
      flat = flat .and. absr(c, cmplx(0._QP, y, QP)) - 1._QP <= band
   enddo
   endfunction flat_between

   pure function imag_slope(c, y) result(d)
   !< d|R(iy)|/dy at y (central difference), at least tiny: the rate at which |R| leaves 1 at the limit.
   real(QP), intent(in) :: c(:), y
   real(QP)             :: d, h

   h = 1.e-6_QP * max(1._QP, y)
   d = max(abs(absr(c, cmplx(0._QP, y + h, QP)) - absr(c, cmplx(0._QP, max(y - h, 0._QP), QP))) / (2._QP * h), &
           tiny(1._QP))
   endfunction imag_slope

   pure function absr(c, z) result(r)
   !< |R(z)|, Horner.
   real(QP),    intent(in) :: c(:)
   complex(QP), intent(in) :: z
   real(QP)                :: r
   complex(QP)             :: p
   integer                 :: j

   p = cmplx(c(size(c)), 0._QP, QP)
   do j=size(c)-1, 1, -1
      p = p * z + c(j)
   enddo
   r = abs(p)
   endfunction absr

   function real_limit(c) result(x)
   !< The left end of the interval of the negative real axis that contains 0 and where |R| <= 1.
   real(QP), intent(in) :: c(:)
   real(QP)             :: x, lo, hi, mid
   integer              :: k

   x = 0._QP
   do while (absr(c, cmplx(x - 1.e-3_QP, 0._QP, QP)) <= 1._QP .and. x > -100._QP)
      x = x - 1.e-3_QP
   enddo
   lo = x - 1.e-3_QP ; hi = x                          ! |R(lo)| > 1, |R(hi)| <= 1
   do k=1, 200
      mid = 0.5_QP * (lo + hi)
      if (absr(c, cmplx(mid, 0._QP, QP)) <= 1._QP) then ; hi = mid ; else ; lo = mid ; endif
   enddo
   x = hi
   endfunction real_limit

   function imag_limit(c) result(y)
   !< The top end of the interval of the imaginary axis that contains 0 and where |R| <= 1 + TOL_AXIS (0 if none): the
   !< tolerance of the coefficients' rounding (rk4 is tangent to |R| = 1 at 0, and R4P coefficients cross it by ~1e-8).
   real(QP), intent(in) :: c(:)
   real(QP)             :: y, lo, hi, mid
   integer              :: k

   y = 0._QP
   do while (absr(c, cmplx(0._QP, y + 1.e-3_QP, QP)) <= 1._QP + TOL_AXIS .and. y < 100._QP)
      y = y + 1.e-3_QP
   enddo
   if (y == 0._QP) return
   lo = y ; hi = y + 1.e-3_QP
   do k=1, 200
      mid = 0.5_QP * (lo + hi)
      if (absr(c, cmplx(0._QP, mid, QP)) <= 1._QP + TOL_AXIS) then ; lo = mid ; else ; hi = mid ; endif
   enddo
   y = lo
   endfunction imag_limit

   function disc_stable(c, cssp) result(ok)
   !< |R| <= 1 on the boundary of the disc |z + C| <= C (720 points; the maximum principle covers the inside).
   real(QP), intent(in) :: c(:), cssp
   logical              :: ok
   integer              :: k

   ok = .true.
   do k=0, 719
      if (absr(c, cmplx(-cssp + cssp*cos(2*PI_Q*k/720), cssp*sin(2*PI_Q*k/720), QP)) > 1._QP + TOL) ok = .false.
   enddo
   endfunction disc_stable

   subroutine write_grid(name, c, xr, yi)
   !< |R| on a grid covering the region: x from 1.15 xr - 0.5 to 1, y symmetric beyond the region, 241 x 241.
   character(*), intent(in) :: name
   real(QP),     intent(in) :: c(:), xr, yi
   real(QP)                 :: x0, x1, y1, x, y
   integer                  :: u, i, k

   x0 = 1.15_QP * xr - 0.5_QP ; x1 = 1._QP ; y1 = max(0.75_QP * (x1 - x0), 1.6_QP * yi + 1._QP)
   call vv_open('stability-'//name//'.dat', u, 'x y |R(x + i y)|, 241 x 241, x fastest')
   do k=0, 240
      y = -y1 + 2._QP * y1 * k / 240
      do i=0, 240
         x = x0 + (x1 - x0) * i / 240
         write(u, '(3ES14.6)') real(x, R8P), real(y, R8P), real(min(absr(c, cmplx(x, y, QP)), 1.e3_QP), R8P)
      enddo
   enddo
   close(u)
   endsubroutine write_grid
endprogram selah_vv_stability
