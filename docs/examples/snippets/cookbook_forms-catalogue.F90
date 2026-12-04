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
