lam = 0._R_P ; sig = 0._R_P                                       ! outside the layer psi stays 0
do i=1, NI                                                        ! the layer: block 4, x in (3/4, 1)
   lam(1,i,1,1,4) = LAMBDA_DT / dt                                ! the decay rate of psi: lambda dt = 50
   sig(1,i,1,1,4) = KAPPA * ((i - 0.5_R_P) / NI)**2 * lam(1,i,1,1,4) ! psi -> kappa(x) u: a graded damping
enddo
call st%initialize(SCHEME, FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
call sp%initialize_companion(st, lb=lbound(psi), ub=ubound(psi))
