allocate(u(0:NC+1), psi(0:NC+1), lam(0:NC+1), sig(0:NC+1))     ! a scalar field, one ghost cell each side
bx = box_interior(lb=[0], ub=[NC+1], ngc=1, components=.false.)
lo = bx%lo(box_dim(bx, 1_I4P)) ; hi = bx%hi(box_dim(bx, 1_I4P))   ! the interior of the field's dimension 1
lam = 0._R_P ; sig = 0._R_P                                      ! outside the layer: no decay, no source
do i=3*NC/4+1, NC                                                 ! the layer, x in (3/4, 1)
   lam(i) = LAMBDA_DT / DT                                        ! lambda dt = 50
   sig(i) = KAPPA * ((i - 0.5_R_P - 3*NC/4) / (NC/4))**2 * lam(i) ! psi relaxes to kappa(x) u: a graded damping
enddo
call st%initialize(SCHEME_SSP_33, FORM_BUTCHER, lb=[0], ub=[NC+1], components=.false.)
call sp%initialize_companion(st, lb=[0], ub=[NC+1], components=.false.)
print '(A,F7.4,A,F5.1)', 'ssp-33: real-axis bound', st%real_axis_bound(), ', lambda dt in the layer', LAMBDA_DT
print '(A,ES9.2,A,ES9.2)', 'explicit stages of the decay need dt <= ', st%real_axis_bound() / maxval(lam), &
      '; dt = ', DT
