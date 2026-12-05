type(magnus_scheme)    :: ms
real(R_P)              :: yref(4), y(4)
integer(I4P)           :: s, n

yref = run('cf4-3opt', 5120_I4P, 10._R_P)
print '(A)', ' scheme     order  exponentials  nodes   steps   error at t = 10'
do s=1, size(MAGNUS_SCHEMES)
   ms = magnus(trim(MAGNUS_SCHEMES(s)))
   do n=40, 80, 40
      y = run(trim(MAGNUS_SCHEMES(s)), n, 10._R_P)
      print '(1X,A9,I5,I10,I10,I9,ES16.2)', trim(MAGNUS_SCHEMES(s)), ms%order, ms%j, ms%k, n, norm2(y - yref)
   enddo
enddo
print '(A,F10.6)', ' upper-level population at t = 10: ', yref(2)**2 + yref(4)**2
