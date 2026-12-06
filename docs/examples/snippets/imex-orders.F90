print '(A)', 'pair     steps: 32          64          128      order'
do p=1, size(PAIRS)
   do l=1, 3
      call run(PAIRS(p), 32_I4P * 2**(l-1), err(l))       ! to t = 0.1: Courant 0.8, 0.4, 0.2
   enddo
   print '(A8,3ES12.3,F8.2)', PAIRS(p), err, log(err(2) / err(3)) / log(2._R_P)
enddo
