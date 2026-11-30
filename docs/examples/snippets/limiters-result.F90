print '(A,ES9.3)', 'floor RHO_MIN = ', RHO_MIN
print '(A)', 'step   lowest density of the step''s stage states and result'
print '(A)', '       tau_k = f_k dt   tau_k = f_k dt / 2'
do step=1, NSTEPS
   print '(I4,2ES17.3)', step, lo(step,:)
enddo
print '(A,2I17)', 'cells limited', limited
print '(A,L1)', 'tau_k = f_k dt:     every stage state >= RHO_MIN: ', minval(lo(:,1)) >= RHO_MIN * (1._R_P - 1.e-12_R_P)
print '(A,L1)', 'tau_k = f_k dt / 2: a stage state < 0:          ', minval(lo(:,2)) < 0._R_P
if (minval(lo(:,1)) < RHO_MIN * (1._R_P - 1.e-12_R_P)) error stop 'limiters: below the floor at tau_k = f_k dt'
if (minval(lo(:,2)) >= 0._R_P) error stop 'limiters: no negative density at tau_k = f_k dt / 2'
