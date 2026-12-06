call st%initialize('ssp-33', FORM_BUTCHER, lb=[0_I4P], ub=[NX+1], components=.false.)
call initial(q)
do n=1, 10
   call st%begin_step(bx, q)
   do p=1, st%stages()
      call st%begin_stage(p, bx, dt, q)
      call explicit_stage(st, p)
      call st%end_stage(p, bx, dt, q)
   enddo
   call st%finish_step(bx, dt, q)
enddo
print '(A,F6.3,A,ES10.2)', 'ssp-33, both terms explicit, real-axis bound', st%real_axis_bound(), &
      ': max |u| after 10 steps', maxval(abs(q(1:NX)))
call st%destroy
