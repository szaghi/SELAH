call st%initialize('ab-3', FORM_MULTISTEP, lb=[0], ub=[NC+1], components=.false.)
call initial(q, t)
call start_up(q, t)                                              ! two ssp-33 steps; the history written by hand
call advance(st, q, t, NSTEPS/2 - 2)
open(newunit=unit, file='ab3.chk', access='stream', form='unformatted', status='replace')
write(unit) t, DT, q
do j=1, st%history_levels()                                      ! ab-3: R^{n-1} and R^{n-2}
   call st%history_view(h, j)
   write(unit) h
enddo
close(unit)
call st%destroy
