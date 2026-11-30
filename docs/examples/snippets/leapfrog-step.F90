call st%begin_step(bx, q)
do k=1, st%stages()                                         ! the stage state is q itself in this form
   call st%begin_stage(k, bx, dt, q)
   r => st%rhs_register()
   call fill_ghosts(q)
   call residual(q, r)
   call st%end_stage(k, bx, dt, q)
enddo
call st%finish_step(bx, dt, q)                               ! the filter, and the history for the next step
