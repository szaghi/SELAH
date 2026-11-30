subroutine field_step(h)
!< One step of the stepper on the advection alone, of length h.
real(R_P), intent(in) :: h
real(R_P), pointer    :: u(:,:,:,:,:), r(:,:,:,:,:)
integer(I4P)          :: k

call st%begin_step(bx, q)
do k=1, st%stages()
   call st%begin_stage(k, bx, h, q)
   u => st%stage_state()
   r => st%rhs_register()
   call fill_ghosts(u)
   call residual(u, r, cooling=.false.)
   call st%end_stage(k, bx, h, q)
enddo
call st%finish_step(bx, h, q)
endsubroutine field_step
