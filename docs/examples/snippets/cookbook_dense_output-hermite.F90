do while (t < 1._R_P)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, u)
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = -us**2
      call st%end_stage(k, bx, DT, u)
   enddo
   call st%finish_step(bx, DT, u)
   r_end = -u**2                                          ! F(t^{n+1}, q^{n+1}): the next step's first residual
   do while (i <= size(T_OUT))
      if (T_OUT(i) > t + DT) exit
      call st%hermite_output((T_OUT(i) - t) / DT, bx, DT, u, out, r_end=r_end)
      print '(F6.2,ES16.2)', T_OUT(i), maxval(abs(out - u0 / (1._R_P + u0 * T_OUT(i))))
      i = i + 1
   enddo
   t = t + DT
enddo
