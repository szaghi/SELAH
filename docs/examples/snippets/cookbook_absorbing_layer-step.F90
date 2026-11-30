call st%begin_step(bx, u) ; call sp%begin_step(bx, psi)
do k=1, st%stages()
   call st%begin_stage(k, bx, DT, u) ; call sp%begin_stage(k, bx, DT, psi, decay=lam)  ! psi's decay: exact
   call st%stage_state_view(us) ; call sp%stage_state_view(ps)
   call st%rhs_register_view(ru) ; call sp%rhs_register_view(rp)
   us(lo-1) = us(hi) ; us(hi+1) = us(lo)                           ! periodic ghost cells of the stage state
   do i=lo, hi
      call gideon_fd_d1_c2([us(i-1), us(i), us(i+1)], DX, d)
      ru(i) = -d - ps(i)                                            ! central advection, damped by psi
      rp(i) = sig(i) * us(i)                                        ! psi's source alone: no -lambda psi
   enddo
   call st%end_stage(k, bx, DT, u) ; call sp%end_stage(k, bx, DT, psi)
enddo
call st%finish_step(bx, DT, u) ; call sp%finish_step(bx, DT, psi, decay=lam)
