do s=1, 2
   call st%initialize(trim(SCHEMES(s)), FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
   print '(A,A12,A,F7.4,A,F7.4)', 'scheme ', SCHEMES(s), ' imaginary-axis bound', st%imag_axis_bound(), &
         ', real-axis bound', st%real_axis_bound()
   call initial(q, smooth=.true.)
   print '(A,I0,A,L1)', '   before step 1: stages() = ', st%stages(), ', history_is_ready() = ', st%history_is_ready()
   call advance(st, q, dt, 1_I4P)                                  ! the start-up: one ssp-22 step
   print '(A,I0,A,L1)', '   after step 1:  stages() = ', st%stages(), ', history_is_ready() = ', st%history_is_ready()
   call st%destroy
enddo
