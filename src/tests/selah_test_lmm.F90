!< SELAH test: linear multistep coefficients (selah_lmm): the order by polynomial exactness, the axis bounds.
program selah_test_lmm
!< SELAH test: linear multistep coefficients (selah_lmm): the order by polynomial exactness, the axis bounds.
!<
!<+ **The leapfrog through the root condition.** lmm('leapfrog') (a = (0, 1), b = (0, 2, 0)) has the bounds of
!<  selah_leapfrog's unfiltered leapfrog, from its own 2x2 map: imaginary 1, real 0, within 1e-6 (R4P: 1e-5).
!<+ **Textbook bounds.** AB1 (explicit Euler) real 2, imaginary 0; AB2 real 1, imaginary 0; AB3 real 6/11,
!<  imaginary 0.7236 (Hairer & Wanner, Fig. V.1.1), within 1e-4.
!<+ **The order.** Every ab-<k>, k = 1..16, is exact on polynomials of degree k and not of degree k + 1; so is the
!<  leapfrog of order 2.
!<+ **The roots.** At z = 0 the roots of AB-k are 1 (simple) and 0 (k - 1 times); the leapfrog's are 1 and -1.
!<+ **Names.** ab_name and ab_steps round-trip for k = 1..16; ab-0, ab-17, ab-01 and ab-x are no scheme.
!<+ **Adams–Moulton (#10, step 4.2).** Every am-<k>, k = 0..15, is implicit (b_0 > 0) and exact on polynomials of
!<  degree k + 1, not k + 2; its roots at z = 0 are 1 and 0; am_name and am_steps round-trip (am-16, am-01, am-x:
!<  none). The converged real-axis bounds against the literature (Lambert 1991, Table 3.6; the mpmath values of
!<  notes/foodie-port-check.py): am-2 6, am-3 3, am-4 1.8367, am-5 1.1842, am-6 0.7686, within 1e-4; am-0 and am-1
!<  A-stable (100, the scan's end). The default iterations k + 1 (multistep_iterations), no predictor.
!<+ **Adams–Bashforth–Moulton (#10, step 4.3).** Every abm-<k>, k = 1..16: lmm gives its corrector am-<k-1> over k
!<  levels (order k, b_k = 0), multistep_predictor the k-step Adams–Bashforth scheme (bitwise lmm(ab-<k>)), one
!<  iteration by default, order k for the stepper's form; abm_name and abm_steps round-trip (abm-0, abm-17, abm-01:
!<  none).
!<+ **BDF (#10, step 4.4).** Every bdf-<k>, k = 1..6: implicit, order k (exact on degree k, not k + 1), its roots at
!<  z = 0 inside the unit circle but the principal one, k iterations by default, no predictor; bdf_name and bdf_steps
!<  round-trip (bdf-0, bdf-7: none). Converged bounds (the mpmath values of notes/foodie-port-check.py, 80 digits):
!<  real 100 for all (A(alpha)-stable: the scan's end); imaginary 100 for bdf-1 and bdf-2 (A-stable), 0 for bdf-3
!<  and bdf-4 (|zeta_1| - 1 = y^4/4 and y^6/3 near the origin), 0.7108 and 0.8431 for bdf-5 and bdf-6, within 1e-4.
!<+ **Nystrom and Milne–Simpson (#14, step 2.7).** Every nystrom-<k> (k = 3..16, explicit) and milne-simpson-<k>
!<  (k = 2, 4..15, implicit) is exact on polynomials of its order (k; k + 1, Simpson's rule k = 2 of order 4) and not
!<  of the next; the names round-trip (nystrom-2, nystrom-17, milne-simpson-3, milne-simpson-16: none); its roots at
!<  z = 0 are 1 and -1 on the unit circle (weakly stable) and 0. **Parasitic growth.** On u' = -u at dt = 1/10 a
!<  perturbation of the history alternating in sign, run through the scheme's recurrence (the implicit ones solved
!<  exactly), grows per step as the largest root of rho(zeta) - z sigma(zeta) other than the principal one: within 5 %
!<  of it (from lmm_roots), and lmm_roots agrees with the 60-digit roots of notes/multistep-check.py (nystrom-3, -8,
!<  -16; milne-simpson-2, -8, -15) within 1e-8 (R4P: 1e-4, the weights rounded).
use penf, only : I4P, R8P
use selah
use selah_test_tools, only : check, failures
implicit none
type(lmm_coefficients) :: c, cp, cam, cab
integer(I4P)           :: k
real(R_P)              :: tol_lf
real(R_P)              :: bi, br
complex(R8P), allocatable :: r(:)
character(8)           :: tag

tol_lf = max(1.e-6_R_P, 100._R_P * epsilon(1._R_P))
c = lmm(SCHEME_LEAPFROG)
call check(c%k == 2 .and. lmm_order(c) == 2, 'leapfrog: k = 2, order 2')
bi = lmm_imag_axis_bound(c) ; br = lmm_real_axis_bound(c)
print '(A,2ES16.8)', '        leapfrog: imaginary and real bounds through the root condition', bi, br
call check(abs(bi - leapfrog_imag_axis_bound(leapfrog(SCHEME_LEAPFROG))) <= tol_lf, &
           'leapfrog: imaginary-axis bound = selah_leapfrog''s')
call check(abs(br - leapfrog_real_axis_bound(leapfrog(SCHEME_LEAPFROG))) <= tol_lf, &
           'leapfrog: real-axis bound = selah_leapfrog''s')
allocate(r(2))
call lmm_roots(c, (0._R8P, 0._R8P), r)
call check(minval(abs(r - 1._R8P)) < 1.e-12_R8P .and. minval(abs(r + 1._R8P)) < 1.e-12_R8P, 'leapfrog: roots 1, -1 at z = 0')
deallocate(r)

call textbook('ab-1', 2._R_P, 0._R_P)
call textbook('ab-2', 1._R_P, 0._R_P)
call textbook('ab-3', 6._R_P / 11._R_P, 0.7236_R_P)

do k=1, AB_MAX_STEPS
   write(tag, '(I0)') k
   call check(ab_steps(ab_name(k)) == k, 'ab-'//trim(tag)//': the name round-trips')
   c = lmm(ab_name(k))
   call check(c%k == k .and. lmm_order(c) == k, 'ab-'//trim(tag)//': exact on degree '//trim(tag)//', not on the next')
   allocate(r(k))
   call lmm_roots(c, (0._R8P, 0._R8P), r)
   call check(minval(abs(r - 1._R8P)) < 1.e-12_R8P .and. count(abs(r) < 0.2_R8P) == k - 1, &
              'ab-'//trim(tag)//': roots 1 and 0 (k - 1 times) at z = 0')
   deallocate(r)
   print '(A,I3,2F10.6)', '        ab-k: real-axis and imaginary-axis bounds', k, lmm_real_axis_bound(c), &
         lmm_imag_axis_bound(c)
enddo
call check(all([ab_steps('ab-0'), ab_steps('ab-17'), ab_steps('ab-01'), ab_steps('ab-x'), ab_steps('ab-')] == 0), &
           'ab-0, ab-17, ab-01, ab-x, ab- are no scheme')
c = lmm('rk4')
call check(c%k == 0, 'an unknown name has k = 0')

do k=0, AM_MAX_STEPS
   write(tag, '(I0)') k
   call check(am_steps(am_name(k)) == k, 'am-'//trim(tag)//': the name round-trips')
   c = lmm(am_name(k))
   call check(c%b(0) > 0._R_P .and. lmm_order(c) == k + 1, &
              'am-'//trim(tag)//': implicit, exact on degree k + 1, not on the next')
   allocate(r(c%k))
   call lmm_roots(c, (0._R8P, 0._R8P), r)
   call check(minval(abs(r - 1._R8P)) < 1.e-12_R8P .and. count(abs(r) < 0.2_R8P) == c%k - 1, &
              'am-'//trim(tag)//': roots 1 and 0 at z = 0')
   deallocate(r)
   cp = multistep_predictor(am_name(k))
   call check(multistep_iterations(am_name(k)) == k + 1 .and. cp%k == 0, &
              'am-'//trim(tag)//': k + 1 iterations by default, from U^n')
   if (k >= 2) print '(A,I3,2F10.6)', '        am-k: converged real-axis and imaginary-axis bounds', k, &
         lmm_real_axis_bound(c), lmm_imag_axis_bound(c)
enddo
call check(all([am_steps('am-16'), am_steps('am-01'), am_steps('am-x'), am_steps('am-')] == -1), &
           'am-16, am-01, am-x, am- are no scheme')
call check(lmm_real_axis_bound(lmm('am-0')) == 100._R_P .and. lmm_real_axis_bound(lmm('am-1')) == 100._R_P, &
           'am-0, am-1: A-stable (the scan''s end)')
do k=1, ABM_MAX_STEPS
   write(tag, '(I0)') k
   call check(abm_steps(abm_name(k)) == k, 'abm-'//trim(tag)//': the name round-trips')
   c = lmm(abm_name(k))
   cam = lmm(am_name(k - 1))
   cab = lmm(ab_name(k))
   cp = multistep_predictor(abm_name(k))
   call check(c%k == k .and. lmm_order(c) == k .and. c%b(k) == 0._R_P .and. all(c%b(0:k-1) == cam%b(0:k-1)) &
              .and. multistep_order(abm_name(k)) == k, &
              'abm-'//trim(tag)//': the corrector am-<k-1> over k levels, order k')
   call check(cp%k == k .and. all(cp%b == cab%b) .and. all(cp%a == cab%a) .and. &
              multistep_iterations(abm_name(k)) == 1, 'abm-'//trim(tag)//': predicted by ab-<k>, one correction')
enddo
call check(all([abm_steps('abm-0'), abm_steps('abm-17'), abm_steps('abm-01'), abm_steps('abm-')] == 0), &
           'abm-0, abm-17, abm-01, abm- are no scheme')
do k=1, BDF_MAX_STEPS
   write(tag, '(I0)') k
   call check(bdf_steps(bdf_name(k)) == k, 'bdf-'//trim(tag)//': the name round-trips')
   c = lmm(bdf_name(k))
   cp = multistep_predictor(bdf_name(k))
   call check(c%k == k .and. c%b(0) > 0._R_P .and. all(c%b(1:k) == 0._R_P) .and. lmm_order(c) == k .and. &
              multistep_order(bdf_name(k)) == k, 'bdf-'//trim(tag)//': implicit, exact on degree k, not on the next')
   allocate(r(k))
   call lmm_roots(c, (0._R8P, 0._R8P), r)
   call check(minval(abs(r - 1._R8P)) < merge(1.e-12_R8P, 1.e-5_R8P, R_P == R8P) .and. &
              count(abs(r) < 1._R8P - 1.e-3_R8P) == k - 1, & ! R4P: the rounded a_j move the root 1 by ~eps
              'bdf-'//trim(tag)//': roots at z = 0 inside the unit circle but the principal one')
   deallocate(r)
   call check(multistep_iterations(bdf_name(k)) == k .and. cp%k == 0, 'bdf-'//trim(tag)//': k iterations, from U^n')
   print '(A,I3,2F12.6)', '        bdf-k: converged real-axis and imaginary-axis bounds', k, lmm_real_axis_bound(c), &
         lmm_imag_axis_bound(c)
enddo
call check(all([bdf_steps('bdf-0'), bdf_steps('bdf-7'), bdf_steps('bdf-01'), bdf_steps('bdf-')] == 0), &
           'bdf-0, bdf-7, bdf-01, bdf- are no scheme')
call textbook('bdf-1', 100._R_P, 100._R_P)
call textbook('bdf-2', 100._R_P, 100._R_P)
call textbook('bdf-3', 100._R_P, 0._R_P)
call textbook('bdf-4', 100._R_P, 0._R_P)
call textbook('bdf-5', 100._R_P, 0.710807671_R_P)
call textbook('bdf-6', 100._R_P, 0.8431381621_R_P)
call textbook('am-2', 6._R_P, 0._R_P)
call textbook('am-3', 3._R_P, 0._R_P)
call check(abs(lmm_real_axis_bound(lmm('am-4')) - 1.836734694_R_P) <= 1.e-4_R_P .and. &
           abs(lmm_real_axis_bound(lmm('am-5')) - 1.184210526_R_P) <= 1.e-4_R_P .and. &
           abs(lmm_real_axis_bound(lmm('am-6')) - 0.768605124_R_P) <= 1.e-4_R_P, &
           'am-4, am-5, am-6: real-axis bounds 1.8367, 1.1842, 0.7686 (Lambert; mpmath)')

do k=3, NYSTROM_MAX_STEPS
   write(tag, '(I0)') k
   c = lmm(nystrom_name(k))
   call check(nystrom_steps(nystrom_name(k)) == k .and. c%k == k .and. c%b(0) == 0._R_P .and. lmm_order(c) == k .and. &
              multistep_order(nystrom_name(k)) == k, 'nystrom-'//trim(tag)//': explicit, exact on degree k, not k + 1')
   call two_step_roots(c, 'nystrom-'//trim(tag))
   call parasitic_growth(c, 'nystrom-'//trim(tag))
enddo
do k=2, MILNE_SIMPSON_MAX_STEPS
   if (k == 3) cycle
   write(tag, '(I0)') k
   c = lmm(milne_simpson_name(k))
   call check(milne_simpson_steps(milne_simpson_name(k)) == k .and. c%k == k .and. c%b(0) > 0._R_P .and. &
              lmm_order(c) == multistep_order(milne_simpson_name(k)) .and. &
              multistep_order(milne_simpson_name(k)) == merge(4, k + 1, k == 2) .and. &
              multistep_iterations(milne_simpson_name(k)) == multistep_order(milne_simpson_name(k)), &
              'milne-simpson-'//trim(tag)//': implicit, exact on its order, not the next; that many iterations')
   call two_step_roots(c, 'milne-simpson-'//trim(tag))
   call parasitic_growth(c, 'milne-simpson-'//trim(tag))
enddo
call check(all([nystrom_steps('nystrom-2'), nystrom_steps('nystrom-17'), nystrom_steps('nystrom-03'), &
                milne_simpson_steps('milne-simpson-3'), milne_simpson_steps('milne-simpson-16'), &
                milne_simpson_steps('milne-simpson-1')] == 0), &
           'nystrom-2, nystrom-17, nystrom-03, milne-simpson-1, -3, -16 are no scheme')
call reference_root('nystrom-3', 1.16965114123_R8P)
call reference_root('nystrom-8', 2.05223922674_R8P)
call reference_root('nystrom-16', 4.03094628068_R8P)
call reference_root('milne-simpson-2', 1.03386962589_R8P)
call reference_root('milne-simpson-8', 1.18610550353_R8P)
call reference_root('milne-simpson-15', 1.89974335171_R8P)

if (failures > 0) error stop 'selah_test_lmm: failed'
print '(A)', 'selah_test_lmm: ok'

contains
   subroutine textbook(name, real_bound, imag_bound)
   !< The axis bounds of a scheme against their textbook values, within 1e-4.
   character(*), intent(in) :: name       !< Scheme.
   real(R_P),    intent(in) :: real_bound !< Real-axis bound.
   real(R_P),    intent(in) :: imag_bound !< Imaginary-axis bound.
   type(lmm_coefficients)   :: cc         !< Coefficients.

   cc = lmm(name)
   call check(abs(lmm_real_axis_bound(cc) - real_bound) <= 1.e-4_R_P, name//': real-axis bound (textbook)')
   call check(abs(lmm_imag_axis_bound(cc) - imag_bound) <= 1.e-4_R_P, name//': imaginary-axis bound (textbook)')
   endsubroutine textbook

   subroutine two_step_roots(cc, name)
   !< At z = 0 the roots of a Nystrom or Milne–Simpson scheme: 1 and -1, the others 0 (rho = zeta^{k-2} (zeta^2 - 1)).
   type(lmm_coefficients), intent(in) :: cc   !< Coefficients.
   character(*),           intent(in) :: name !< Scheme.
   complex(R8P)                       :: rr(cc%k)

   call lmm_roots(cc, (0._R8P, 0._R8P), rr)
   call check(minval(abs(rr - 1._R8P)) < 1.e-10_R8P .and. minval(abs(rr + 1._R8P)) < 1.e-10_R8P .and. &
              count(abs(rr) < 1.e-3_R8P) == cc%k - 2, name//': roots 1 and -1 on the unit circle at z = 0, the others 0')
   endsubroutine two_step_roots

   function parasite(cc) result(m)
   !< The largest |zeta| of the roots of rho - z sigma at z = -1/10 other than the principal one (nearest e^z).
   type(lmm_coefficients), intent(in) :: cc !< Coefficients.
   real(R8P)                          :: m  !< Modulus.
   complex(R8P)                       :: rr(cc%k)
   integer                            :: ip, ii

   call lmm_roots(cc, (-0.1_R8P, 0._R8P), rr)
   ip = minloc(abs(rr - exp(-0.1_R8P)), 1)
   m = maxval(abs(rr), mask=[(ip /= ii, ii=1, cc%k)])
   endfunction parasite

   subroutine parasitic_growth(cc, name)
   !< The growth per step of a perturbation of the history (alternating signs) through the recurrence on u' = -u,
   !< dt = 1/10: (1 - z b_0) d^{n+1} = sum_j (a_j + z b_j) d^{n+1-j}, z = -1/10; from max |d| over steps 181..200 to
   !< 381..400 (a complex pair beats), against the parasitic root.
   type(lmm_coefficients), intent(in) :: cc   !< Coefficients.
   character(*),           intent(in) :: name !< Scheme.
   real(R8P), parameter               :: Z = -0.1_R8P
   real(R8P)                          :: d(-cc%k+1:400), g1, g2, rate, root
   integer                            :: n, j

   d(-cc%k+1:0) = [((-1._R8P)**j, j=-cc%k+1, 0)]
   do n=1, 400
      d(n) = 0._R8P
      do j=1, cc%k
         d(n) = d(n) + (real(cc%a(j), R8P) + Z * real(cc%b(j), R8P)) * d(n-j)
      enddo
      d(n) = d(n) / (1._R8P - Z * real(cc%b(0), R8P))
   enddo
   g1 = maxval(abs(d(181:200))) ; g2 = maxval(abs(d(381:400)))
   rate = (g2 / g1)**(1._R8P / 200._R8P)
   root = parasite(cc)
   print '(A,2F12.7)', '        '//name//': growth per step on u'' = -u, dt = 1/10, observed and parasitic root', rate, root
   call check(abs(rate / root - 1._R8P) <= 0.05_R8P, name//': parasitic growth at the rate of its root, within 5 %')
   endsubroutine parasitic_growth

   subroutine reference_root(name, ref)
   !< The parasitic root at z = -1/10 against notes/multistep-check.py's (60 digits), within 1e-8.
   character(*), intent(in) :: name !< Scheme.
   real(R8P),    intent(in) :: ref  !< Its value.

   call check(abs(parasite(lmm(name)) - ref) <= merge(1.e-8_R8P, 1.e-4_R8P, R_P == R8P), &
              name//': parasitic root = notes/multistep-check.py''s (R4P: its rounded weights, 1e-4)')
   endsubroutine reference_root
endprogram selah_test_lmm
