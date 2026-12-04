type(butcher_tableau) :: bt
real(R_P)             :: dt_axes, dt_true
integer(I4P)          :: s

print '(A)', 'scheme          dt from the axis bounds   largest stable dt   ratio'
do s=1, size(RK_SCHEMES)
   bt = butcher(trim(RK_SCHEMES(s)))
   dt_axes = min(imag_axis_bound(bt) * DX / A, real_axis_bound(bt) * DX**2 / (4 * NU)) ! each axis on its own
   dt_true = largest_stable_dt(stability_polynomial(bt))                              ! the whole ellipse
   print '(A16,ES20.4,ES20.4,F8.3)', RK_SCHEMES(s), dt_axes, dt_true, dt_axes / dt_true
enddo
