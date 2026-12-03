call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[0], ub=[NC+1], components=.false.)
call initial(q, t)
call advance(st, q, t, NSTEPS/2)
call st%history_view(h)                                          ! the filtered U^{n-1}, with the field's bounds
open(newunit=unit, file='leapfrog.chk', access='stream', form='unformatted', status='replace')
write(unit) t, DT, q, h                                          ! the state of a leapfrog run is q AND its history
close(unit)
call st%destroy
