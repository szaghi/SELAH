call sa%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
call initial(qa, smooth=.true.)
call advance(sa, qa, dt, 12_I4P)
h => sa%history()
qb = qa ; hc = h                                                   ! the checkpoint: q and the history
call advance(sa, qa, dt, 12_I4P)                                   ! the uninterrupted run, 24 steps
call sb%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
h => sb%history()
h = hc                                                             ! the restart: the history written back
call sb%resume_history(dt)
call advance(sb, qb, dt, 12_I4P)                                   ! 12 + 12 steps
same = all(qa == qb)
print '(A,L1)', 'checkpoint at step 12, resumed to step 24: bitwise the uninterrupted run: ', same
