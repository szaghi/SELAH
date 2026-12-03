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
use penf, only : I4P, R8P
use selah
use selah_test_tools, only : check, failures
implicit none
type(lmm_coefficients) :: c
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
endprogram selah_test_lmm
