call st%begin_step(bx, e) ; call sp%begin_step(bp, p)
do k=1, ns
   call st%begin_stage(k, bx, DT, e) ; call sp%begin_stage(k, bp, DT, p)
   ue => st%stage_state() ; call sp%stage_state_view(up)        ! Butcher form: registers, not e and p
   g(k,step,merge(1, 2, conserving)) = gauss(ue, up(1,:), p(7,:)) ! the stage state: field and particles
   call sp%rhs_register_view(rp)
   call lorentz(ue, up, p(7,:) / p(8,:), rp)                      ! the particles' residual; q, m from p
   re => st%rhs_register()
   if (conserving) then
      call sp%lookahead(k, bp, DT, p, pt)                        ! the particles at stage k+1
      call deposit(p(1,:), pt(1,:), p(7,:), h)                   ! H: the current that moves p to pt in DT
      call st%stage_current(k, bx, h, jall, jk)                  ! J_k: sum_{r<=k} a_{k+1,r} J_r = H
      jall(:,:,:,:,:,k) = jk
      re = -jk                                                   ! Ampere: E' = -J
   else
      call deposit_direct(up, p(7,:), re)
      re = -re
   endif
   call st%end_stage(k, bx, DT, e) ; call sp%end_stage(k, bp, DT, p)
enddo
call st%finish_step(bx, DT, e) ; call sp%finish_step(bp, DT, p)
