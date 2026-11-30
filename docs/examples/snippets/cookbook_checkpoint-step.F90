call st%begin_step(bx, q)
do k=1, st%stages()                                        ! 2 at the start-up (ssp-22), 1 after
   call st%begin_stage(k, bx, DT, q)                       ! the stage state is q in this form
   call st%rhs_register_view(r)
   q(lo-1) = q(hi) ; q(hi+1) = q(lo)
   do i=lo, hi
      call gideon_fd_d1_c2([q(i-1), q(i), q(i+1)], DX, d)
      r(i) = -d + 0.1_R_P * cos(2 * PI * (t + st%stage_time(k) * DT))
   enddo
   call st%end_stage(k, bx, DT, q)
enddo
call st%finish_step(bx, DT, q)
t = t + DT
