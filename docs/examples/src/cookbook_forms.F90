!run forms-own cookbook_forms own
!run forms-catalogue cookbook_forms catalogue
program cookbook_forms
!< Cookbook, coefficient forms: a scheme of your own written in the two-register form, converted to the Shu–Osher
!< and Butcher forms and checked; every form of the catalogue converted back to its Butcher tableau.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('own')       ; call own
case('catalogue') ; call catalogue_forms
case default      ; error stop 'usage: cookbook_forms own|catalogue'
endselect

contains
   subroutine own
   !< SSP(4,3), four stages of order 3 with C = 2, which the catalogue does not have: u1 = u + dt/2 F(u),
   !< u2 = u1 + dt/2 F(u1), u3 = 2/3 u + 1/3 u2 + dt/6 F(u2), u^{n+1} = u3 + dt/2 F(u3).
   !region own
   type(shu_osher_2r_form) :: r2
   type(shu_osher_form)    :: so
   type(butcher_tableau)   :: bt
   real(R_P), allocatable  :: c(:), ac(:)
   integer(I4P)            :: i

   ! stage i+1 = a(i) u^n + b(i) stage i + c(i) dt F(stage i)
   r2 = shu_osher_2r_form(stages=4, a=[0._R_P, 0._R_P, 2._R_P/3, 0._R_P], b=[1._R_P, 1._R_P, 1._R_P/3, 1._R_P], &
                          c=[0.5_R_P, 0.5_R_P, 1._R_P/6, 0.5_R_P])
   so = shu_osher_from_2r(r2)                                     ! alpha, beta of the Shu–Osher form
   bt = butcher_from_shu_osher(so, order=3)                       ! A, b, c; its SSP coefficient from so
   print '(A)', 'SSP(4,3), Butcher tableau (c | A, then b):'
   do i=1, bt%stages
      print '(F6.3,A,4F7.3)', bt%c(i), ' |', bt%a(i,:)
   enddo
   print '(A,4F7.3)', '       ', bt%b
   c = bt%c ; ac = matmul(bt%a, c)
   print '(A,L1)', 'explicit: ', is_explicit(bt)
   print '(A,4F8.4)', 'order 1-3: b.1 - 1, b.c - 1/2, b.c^2 - 1/3, b.Ac - 1/6 =', sum(bt%b) - 1, &
         dot_product(bt%b, c) - 0.5_R_P, dot_product(bt%b, c**2) - 1._R_P/3, dot_product(bt%b, ac) - 1._R_P/6
   print '(A,F8.4)', 'order 4:   b.A^2c - 1/24 =', dot_product(bt%b, matmul(bt%a, ac)) - 1._R_P/24
   print '(A,F6.3,A,F6.3)', 'SSP coefficient ', ssp_coefficient(so), ', C / stages ', ssp_coefficient(so) / bt%stages
   print '(A,4F6.3)', 'forward-Euler fractions f_k ', euler_step_fractions(so)
   print '(A,5F9.5)', 'stability polynomial g_k ', stability_polynomial(bt)
   print '(A,F7.4,A,F7.4)', 'imaginary-axis bound ', imag_axis_bound(bt), ', real-axis bound ', real_axis_bound(bt)
   !endregion own
   endsubroutine own

   subroutine catalogue_forms
   !< Every scheme's forms besides the Butcher one, converted to Butcher: the largest difference from butcher(scheme).
   !region catalogue
   type(butcher_tableau)    :: bt
   type(shu_osher_form)     :: so
   type(shu_osher_2r_form)  :: r2
   type(williamson_2n_form) :: w
   character(15)            :: col(3)
   integer(I4P)             :: s

   print '(A)', 'scheme               Shu-Osher   two-register  Williamson 2N   (max |A, b - butcher(scheme)|)'
   do s=1, size(RK_SCHEMES)
      bt = butcher(trim(RK_SCHEMES(s)))
      so = shu_osher(trim(RK_SCHEMES(s)))                          ! 0 stages: the scheme has no such form
      r2 = shu_osher_2r(trim(RK_SCHEMES(s)))
      w = williamson_2n(trim(RK_SCHEMES(s)))
      col = '              -'
      if (so%stages > 0) col(1) = diff(bt, butcher_from_shu_osher(so))
      if (r2%stages > 0) col(2) = diff(bt, butcher_from_shu_osher(shu_osher_from_2r(r2)))
      if (w%stages > 0)  col(3) = diff(bt, butcher_from_williamson_2n(w))
      print '(A16,3A15)', RK_SCHEMES(s), col
   enddo
   !endregion catalogue
   endsubroutine catalogue_forms

   function diff(bt, other) result(s)
   !< max |A - A'|, |b - b'| as text: 0, or "round-off" below 1e-15 (its digits are the compiler's and the machine's).
   type(butcher_tableau), intent(in) :: bt, other
   character(15)                     :: s
   real(R_P)                         :: d

   d = max(maxval(abs(other%a - bt%a)), maxval(abs(other%b - bt%b)))
   s = '              0'
   if (d > 0._R_P) s = '      round-off'
   if (d >= 1.e-15_R_P) write(s, '(ES15.2)') d
   endfunction diff
endprogram cookbook_forms
