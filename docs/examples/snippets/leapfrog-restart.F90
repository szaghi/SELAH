call sa%restart_history                                            ! a new step: the next step is a start-up
print '(A,I0)', 'restart_history, then dt / 2: stages() = ', sa%stages()
call advance(sa, qa, dt / 2, 4_I4P)
print '(A,I0,A,L1)', '   after 4 steps of dt / 2: stages() = ', sa%stages(), ', history_is_ready() = ', &
      sa%history_is_ready()
