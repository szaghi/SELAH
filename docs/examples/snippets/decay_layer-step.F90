call st%begin_step(bx, q) ; call sp%begin_step(bx, psi)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q)
   if (exact) then
      call sp%begin_stage(k, bx, dt, psi, decay=lam)          ! the stage state of psi, its decay exact
   else
      call sp%begin_stage(k, bx, dt, psi)
   endif
   u => st%stage_state() ; p => sp%stage_state()
   ru => st%rhs_register() ; rp => sp%rhs_register()
   call fill_ghosts(u)
   call residual(u, p, ru, rp, merge(0._R_P, 1._R_P, exact)) ! with decay=, the source of psi alone
   call st%end_stage(k, bx, dt, q) ; call sp%end_stage(k, bx, dt, psi)
enddo
call st%finish_step(bx, dt, q)
if (exact) then
   call sp%finish_step(bx, dt, psi, decay=lam)
else
   call sp%finish_step(bx, dt, psi)
endif
