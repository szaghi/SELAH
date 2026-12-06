call st%initialize(scheme, FORM_BUTCHER, lb=[0_I4P], ub=[NX+1], components=.false., iterations=0_I4P)
call initial(q)
h = TEND / nsteps
do s=1, nsteps
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, h, q)
      call st%stage_state_view(y)
      call st%rhs_register_view(re)
      call st%rhs_implicit_register_view(ri)
      if (st%stage_needs_residual(k)) then             ! an explicit row: the diffusion at E_i
         call diffusion(y, ri)
      else                                             ! your solve: (I - gamma mu D2) Y = E, gamma = h a_ii
         call st%explicit_part_view(ex)
         call periodic_solve(h * st%stage_gamma(k) * MU / DX**2, ex, y)
      endif
      if (st%stage_needs_explicit_residual(k)) call transport(y, re) ! the transport at the solved stage
      call st%end_stage(k, bx, h, q)
   enddo
   call st%finish_step(bx, h, q)
enddo
