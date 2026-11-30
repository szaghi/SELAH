call st%initialize(trim(SCHEMES(s)), FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
call initial(q, smooth=.true.)
h => st%history()
h = q                                                           ! U^{-1} = U^0: a step of 2 dt from U^0 next
call st%resume_history(dt)                                      ! no start-up
call advance(st, q, dt, NMODE, cold(:,:,s))
call st%destroy
