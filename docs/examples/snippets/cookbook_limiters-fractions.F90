type(shu_osher_form) :: so
integer(I4P)         :: s

print '(A)', 'scheme       C   1/C   f_k'
do s=1, size(RK_SCHEMES)
   so = shu_osher(trim(RK_SCHEMES(s)))
   if (so%stages == 0) cycle                                    ! no Shu–Osher form, no guarantee
   if (ssp_coefficient(so) <= 0._R_P) cycle                    ! a form with a negative coefficient (jiang-shu-4)
   print '(A8,2F6.3,2X,*(F6.3))', RK_SCHEMES(s), ssp_coefficient(so), 1 / ssp_coefficient(so), &
         euler_step_fractions(so)
enddo
