print '(A,ES8.1,A)', 'the pairs under CONTROL_PI, tol =', TOL, ':'
do s=1, size(PAIRS)
   e1 = adaptive(trim(PAIRS(s)), nacc, nrej, nres)
   print '(2X,A16,A,I4,A,I3,A,I5,A,ES9.2)', PAIRS(s), ' accepted', nacc, ', rejected', nrej, &
         ', residuals', nres, ', error', e1
   if (e1 > 100._R_P * TOL) error stop 'extrapolation: the controlled error is far above the tolerance'
enddo
