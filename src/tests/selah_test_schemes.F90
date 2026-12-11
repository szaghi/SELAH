!< SELAH test: the Runge–Kutta catalogue, scheme by scheme.
program selah_test_schemes
!< SELAH test: the Runge–Kutta catalogue, scheme by scheme.
!<
!< For every scheme: the order conditions up to the declared order vanish (<= TOL_COEF, evaluated in QP) and some
!< condition of the next order does not (the order is exact); c = A·1; the tableau is explicit; the SSP coefficient,
!< computed from the Shu–Osher form, matches the literature; every other form converts to the same tableau. Then the
!< published facts a typo would break: the abscissas of Carpenter & Kennedy, the weights 1/10 of SSPRK(10,4). In R8P
!< builds, the observed order on y' = -y and y' = -y² (4 halvings from 8 steps) reaches the declared order, at the
!< finest pair of steps whose errors are both above 1e-13: below it the order-5 pairs read their rounding, which
!< depends on the machine (cash-karp-54 at 64 -> 128 steps, error 1.3e-15: 5.16 on one CPU, 4.58 on a CI runner).
use penf, only : I4P, R8P
use selah_kind_parameters, only : R_P
use selah_tableaux
use selah_schemes
use selah_test_tools
use selah_vv_cases
implicit none
integer               :: u_res, u_ord !< Report files (SELAH_VV_DIR): order-conditions.dat, scalar-orders.dat.
type(butcher_tableau) :: bt
integer(I4P)          :: s

if (vv_report()) then
   call vv_open('order-conditions.dat', u_res, 'scheme order largest_residual_up_to_p largest_residual_at_p+1 '// &
                '(every rooted tree, in QP)')
   call vv_open('scalar-orders.dat', u_ord, 'scheme problem(1: y''=-y, 2: y''=-y^2) steps error, 8..128 steps')
endif
do s=1, size(RK_SCHEMES)
   bt = butcher(RK_SCHEMES(s))
   print '(A)', trim(RK_SCHEMES(s))//':'
   call check(bt%stages > 0 .and. bt%order >= 1, trim(RK_SCHEMES(s))//': known, order declared')
   call check_scheme(trim(RK_SCHEMES(s)), bt)
enddo

print '(A)', 'published values:'
bt = butcher(SCHEME_SSP_54)
call check(abs(bt%ssp_coefficient - 1.508_R_P) < 5.e-4_R_P, 'ssp-54: SSP coefficient 1.508 (Spiteri & Ruuth)')
print '(A,F12.9)', '        ssp-54 SSP coefficient = ', bt%ssp_coefficient
bt = butcher(SCHEME_SSP_53)
call check(abs(bt%ssp_coefficient - 2.65062919143939_R_P) < max(1.e-10_R_P, 64._R_P * epsilon(1._R_P) * 2.7_R_P), &
           'ssp-53: SSP coefficient 2.65062919143939 (Ruuth 2006; within 1e-10, 64 eps in R4P)')
print '(A,F18.14)', '        ssp-53 SSP coefficient = ', bt%ssp_coefficient
bt = butcher(SCHEME_SSP_104)
call check(abs(bt%ssp_coefficient - 6._R_P) <= TOL_COEF * 6._R_P, 'ssp-104: SSP coefficient 6 (Ketcheson)')
call check(maxval(abs(bt%b - 0.1_R_P)) <= TOL_COEF, 'ssp-104: every weight 1/10 (Ketcheson)')
call check(maxval(abs(bt%c - [0._R_P, 1._R_P/6._R_P, 1._R_P/3._R_P, 0.5_R_P, 2._R_P/3._R_P, 1._R_P/3._R_P, 0.5_R_P, &
                              2._R_P/3._R_P, 5._R_P/6._R_P, 1._R_P])) <= TOL_COEF, 'ssp-104: abscissas (Ketcheson)')
bt = butcher(SCHEME_LSRK_54)
call check(maxval(abs(bt%c - [0._R_P, 1432997174477._R_P/9575080441755._R_P, 2526269341429._R_P/6820363962896._R_P, &
                              2006345519317._R_P/3224310063776._R_P, 2802321613138._R_P/2924317926251._R_P])) &
           <= TOL_COEF, 'lsrk-54: abscissas (Carpenter & Kennedy)')
bt = butcher('no-such-scheme')
call check(bt%stages == 0, 'unknown name: 0 stages')

if (vv_report()) then
   close(u_res) ; close(u_ord)
endif
if (failures > 0) error stop 'selah_test_schemes: failed'
print '(A)', 'selah_test_schemes: ok'

contains
   subroutine check_scheme(name, bt)
   !< The checks every scheme passes.
   character(*),          intent(in) :: name !< Scheme name.
   type(butcher_tableau), intent(in) :: bt   !< Its tableau.
   type(shu_osher_form)              :: so                           !< Shu-Osher form.
   type(butcher_tableau)             :: bh                           !< The tableau with b = b_hat.
   real(R8P)                         :: res(8)                       !< Residuals.
   integer(I4P)                      :: p                            !< Order.

   p = bt%order
   res = order_residuals(bt)
   if (vv_report()) then
      block
         real(R8P) :: rr(p+1)
         rr = tree_residuals(bt, bt%b, p + 1_I4P, .false.)
         write(u_res, '(A,I3,2ES12.3)') name, p, maxval(rr(1:p)), rr(p+1)
      endblock
   endif
   call order_check(name, bt, bt%b, p, 'b')
   if (allocated(bt%b_hat)) then
      ! a pair advances at its higher order (local extrapolation), or at its lower one as published (#11 D4: Fehlberg's)
      call check(bt%embedded_order > 0 .and. bt%embedded_order /= p, name//': an embedded order other than the order')
      call order_check(name, bt, bt%b_hat, bt%embedded_order, 'b_hat')
   else
      call check(bt%embedded_order == 0, name//': no embedded weights, no embedded order')
   endif
   call check(maxval(abs(bt%c - sum(bt%a, dim=2))) <= TOL_COEF * coef_scale(bt), name//': c = A.1 (64 eps times coef_scale)')
   so = shu_osher(name)
   if (so%stages > 0) call check(maxval(abs(sum(so%alpha(2:,:), dim=2) - 1._R_P)) <= TOL_COEF, &
                                 name//': Shu-Osher form consistent, rows 2..s+1 of alpha sum to 1')
   call check(is_explicit(bt), name//': explicit')
   select case(name)
   case(SCHEME_EULER, SCHEME_SSP_22, SCHEME_SSP_33)
      call check(abs(bt%ssp_coefficient - 1._R_P) <= TOL_COEF, name//': SSP coefficient 1')
      call check(same(bt, butcher_from_shu_osher(shu_osher(name))), name//': Shu-Osher form -> same tableau')
      call check(same(bt, butcher_from_shu_osher_2r(shu_osher_2r(name))), name//': two-register form -> same tableau')
   case(SCHEME_SSP_43) ! Kraaijevanger's SSP(4,3), from its two-register form
      call check(abs(bt%ssp_coefficient - 2._R_P) <= max(1.e-12_R_P, real(TOL_COEF, R_P)), &
                 name//': SSP coefficient 2 (within 1e-12)')
      call check(same(bt, butcher_from_shu_osher(shu_osher(name))), name//': Shu-Osher form -> same tableau')
      call check(same(bt, butcher_from_shu_osher_2r(shu_osher_2r(name))), name//': two-register form -> same tableau')
   case(SCHEME_SSP_53, SCHEME_SSP_54, SCHEME_SSP_104)
   case(SCHEME_SSPRK_32, SCHEME_SSPRK_42, SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, &
        SCHEME_SSPRK_92, SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132, SCHEME_SSPRK_142, &
        SCHEME_SSPRK_152, SCHEME_SSPRK_162) ! Ketcheson's SSPRK(s,2) (#14 2.2): C = s - 1, from its two-register form
      call check(abs(bt%ssp_coefficient - real(bt%stages - 1, R_P)) <= max(1.e-12_R_P, real(TOL_COEF, R_P)) * bt%stages, &
                 name//': SSP coefficient s - 1')
      call check(same(bt, butcher_from_shu_osher_2r(shu_osher_2r(name))), name//': two-register form -> same tableau')
   case(SCHEME_SSPRK_93, SCHEME_SSPRK_163) ! SSPRK(n^2,3) (#14 2.2): C = n^2 - n
      call check(abs(bt%ssp_coefficient - real(bt%stages - nint(sqrt(real(bt%stages))), R_P)) <= &
                 max(1.e-12_R_P, real(TOL_COEF, R_P)) * bt%stages, name//': SSP coefficient n^2 - n')
   case(SCHEME_SSP_63) ! Ruuth (2006), 15 printed digits: C = 3.51839230899685
      call check(abs(bt%ssp_coefficient - 3.51839230899685_R_P) <= max(1.e-12_R_P, 10._R_P * real(TOL_COEF, R_P)), &
                 name//': SSP coefficient 3.51839230899685 (the printed digits)')
   case(SCHEME_JIANG_SHU_4) ! published in a Shu-Osher form with a negative coefficient: rk4, not SSP
      call check(bt%ssp_coefficient == 0._R_P, name//': not SSP (alpha(5,1) = -1/3)')
      call check(same(bt, butcher(SCHEME_RK4)), name//': Shu-Osher form -> the tableau of rk4')
   case default ! every scheme without a Shu-Osher form
      call check(bt%ssp_coefficient == 0._R_P, name//': not SSP (coefficient 0)')
      so = shu_osher(name)
      call check(so%stages == 0, name//': no Shu-Osher form in the catalogue')
   endselect
   call observed_order(name, 'b', bt, p)
   if (allocated(bt%b_hat)) then ! the embedded weights' own order: the estimate's (b advances, b_hat estimates)
      bh = bt
      bh%b = bt%b_hat
      call observed_order(name, 'b_hat', bh, bt%embedded_order)
   endif
   endsubroutine check_scheme

   subroutine observed_order(name, label, bt, p)
   !< The observed order of the weights bt%b on y' = -y and y' = -y^2 (4 halvings), at the finest pair of steps whose
   !< errors are both above 1e-13; skipped above order 6 and in R4P builds.
   character(*),          intent(in) :: name, label !< Scheme name; the weights' name.
   type(butcher_tableau), intent(in) :: bt          !< Tableau whose b are the weights.
   integer(I4P),          intent(in) :: p           !< Their order.
   real(R8P)                         :: errors(5), orders(4) !< Errors, observed orders.
   integer(I4P)                      :: problem, k, n0       !< Problem, counter, coarsest steps.

#if defined _R_P_IS_R4P
   print '(A)', '  skip  '//name//' '//label//': observed order (R4P coefficients cannot show the order of the exact ones)'
#else
   if (p > 6) then ! order 10 on 8 to 128 steps sits below the R8P rounding of the coefficients (1e-16)
      print '(A)', '  skip  '//name//' '//label//': observed order (beyond what R8P coefficients show: the order '// &
                   'conditions above and the polynomial exactness of selah_test_nonautonomous check it)'
      return
   endif
   ! order 6 on 128 steps reaches the R8P rounding of the coefficients (calvo-65); so does order 5 with a small error
   ! constant (dopri-65's b_hat: 3e-14 at 64 steps; bs-54 on y' = -y^2: 1.5e-13 at 32 steps)
   n0 = merge(2_I4P, 8_I4P, p >= 5)
   do problem=1, 2
      do k=1, 5
         errors(k) = integrate_scalar(bt, problem, n0 * 2_I4P**(k-1))
      enddo
      orders = observed_orders(errors)
      if (vv_report() .and. label == 'b') write(u_ord, '(A,I3,5(I5,ES14.6))') name, problem, (n0 * 2**(k-1), errors(k), k=1, 5)
      print '(A,I1,A,4F7.3)', '        '//name//' '//label//' problem ', problem, ' observed orders:', orders
      k = 4 ! the finest pair whose errors are both above the R8P floor, 1e-13 (as check_high_order)
      do while (k > 1 .and. errors(k+1) <= 1.e-13_R8P)
         k = k - 1
      enddo
      ! the finest pair above the floor shows p - 0.2; or, for an optimised pair whose error constant changes sign on
      ! these grids (tsit-pap-64 on y' = -y^2: 8.2, 7.8, 4.6), some pair above it does and the finest at least p - 1.5
      call check(orders(k) >= real(p, R8P) - 0.2_R8P .or. &
                 (maxval(orders(1:k)) >= real(p, R8P) - 0.2_R8P .and. orders(k) >= real(p, R8P) - 1.5_R8P), &
                 name//' '//label//': observed order on problem '//merge('1','2',problem==1))
   enddo
#endif
   endsubroutine observed_order

   subroutine order_check(name, bt, w, p, label)
   !< The order conditions of the weights w over every rooted tree up to order p (tree_residuals), each within 64 eps
   !< times its absolute sum where that exceeds 1, and some condition of order p + 1 failing by more than 1e-6 of its
   !< target 1/gamma(t).
   character(*),          intent(in) :: name, label !< Scheme name; the weights' name.
   type(butcher_tableau), intent(in) :: bt          !< Tableau.
   real(R_P),             intent(in) :: w(:)        !< Weights.
   integer(I4P),          intent(in) :: p           !< Their order.
   real(R8P)                         :: res(p+1), sc(p+1), rel(p+1) !< Residuals, absolute sums, relative residuals.

   res = tree_residuals(bt, w, p + 1_I4P, .false.)
   sc  = tree_residuals(bt, w, p + 1_I4P, .true.)
   rel = tree_residuals(bt, w, p + 1_I4P, .false., relative=.true.)
   call check(all(res(1:p) <= TOL_COEF * max(1._R8P, sc(1:p))), &
              name//' '//label//': order conditions up to its order (64 eps, times the absolute sum where it exceeds 1)')
   print '(A,ES9.2,A,ES9.2)', '        '//name//' '//label//' largest residual up to its order:', maxval(res(1:p)), &
                              '; at the next order, relative:', rel(p+1)
   call check(rel(p+1) > 1.e-6_R8P, name//' '//label//': some condition of the next order fails by 1e-6 of its target '// &
              '(the order is exact)')
   endsubroutine order_check

   logical function same(x, y)
   !< Same stages and coefficients within TOL_COEF.
   type(butcher_tableau), intent(in) :: x, y !< Tableaux.

   same = x%stages == y%stages
   if (.not. same) return
   same = maxval(abs(x%a - y%a)) <= TOL_COEF .and. maxval(abs(x%b - y%b)) <= TOL_COEF .and. &
          maxval(abs(x%c - y%c)) <= TOL_COEF
   endfunction same
endprogram selah_test_schemes
