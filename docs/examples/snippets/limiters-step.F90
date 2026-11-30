call st%begin_step(bx, q, mask=mask)
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, q, mask=mask)
   if (st%stage_state_is_q(k)) then
      u => q
   else
      u => st%stage_state()
   endif
   r => st%rhs_register()
   lo(step) = min(lo(step), minval(u(1,1:NI,1,1,:)))          ! every cell: the solid ones hold q^n (masked_q)
   call fill_ghosts(u)
   call residual(u, r, dx)
   tau = st%stage_euler_fraction(k) * dt / share              ! the forward-Euler step of stage k
   call limit(u, r, tau, limited)                             ! u + tau r >= RHO_MIN in every fluid cell
   call st%end_stage(k, bx, dt, q, mask=mask)
enddo
call st%finish_step(bx, dt, q, mask=mask)
