call st%initialize('ab-3', FORM_MULTISTEP, lb=[0], ub=[NC+1], components=.false.)
open(newunit=unit, file='ab3.chk', access='stream', form='unformatted', status='old')
read(unit) t, dts, q
do j=1, st%history_levels()
   call st%history_view(h, j)
   read(unit) h
enddo
close(unit)
call st%resume_history(dts)
call advance(st, q, t, NSTEPS/2)
