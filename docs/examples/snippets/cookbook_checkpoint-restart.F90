call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[0], ub=[NC+1], components=.false.)  ! a new run
call st%history_view(h)
open(newunit=unit, file='leapfrog.chk', access='stream', form='unformatted', status='old')
read(unit) t, dts, q, h                                          ! the history written back into the stepper
close(unit)
call st%resume_history(dts)                                      ! valid for steps of dts: no start-up
call advance(st, q, t, NSTEPS/2)
