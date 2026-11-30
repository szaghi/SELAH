print '(A)', 'steps        dt   error, lie  error, strang'
do l=1, NLEVELS
   print '(I5,ES10.2,2ES13.3)', 8 * 2**(l-1), T_END / (8 * 2**(l-1)), err(l,:)
enddo
print '(A,4F6.2)', 'observed orders, lie:   ', p(:,1)
print '(A,4F6.2)', 'observed orders, strang:', p(:,2)
do s=1, 2
   if (any(abs(p(:,s) - ORDERS(s)) > 0.15_R_P)) error stop 'additive: '//trim(SCHEMES(s))//' off its order'
enddo
print '(A)', 'lie order 1, strang order 2: ok'
