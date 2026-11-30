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
