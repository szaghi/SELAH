call st%begin_step(bx, q)
do k=1, st%stages()                                        ! 2 at the start-up (ssp-22), 1 after
   call st%begin_stage(k, bx, DT, q)                       ! the stage state is q in this form
   call st%rhs_register_view(r)
   call residual(q, t + st%stage_time(k) * DT, r)
   call st%end_stage(k, bx, DT, q)
enddo
call st%finish_step(bx, DT, q)
t = t + DT
