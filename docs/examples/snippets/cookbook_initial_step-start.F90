call st%begin_step(bx, u)                                    ! stage 1 of the first step: its residual F^0
call st%begin_stage(1_I4P, bx, 0._R_P, u)
call st%stage_state_view(us) ; call st%rhs_register_view(r)
r = us * (1._R_P - us)
call st%end_stage(1_I4P, bx, 0._R_P, u)
call st%initial_step_norms(bx, u, TOL, TOL, parts, ncells)  ! reduce parts and ncells over boxes and ranks here
d0 = sqrt(parts(2) / ncells) ; d1 = sqrt(parts(4) / ncells) ! ||q^0||, ||F^0|| (RMS)
h0 = ctl%initial_probe(d0, d1)
call st%initial_step_probe(bx, h0, u)                        ! the probe q^0 + h0 F^0: its residual F^1
call st%stage_state_view(us) ; call st%rhs_register_view(r)
r = us * (1._R_P - us)
call st%initial_step_difference(bx, h0, u, TOL, TOL, dmax, dsum, ncells)
d2 = sqrt(dsum / ncells)                                     ! ||F^1 - F^0|| / h0
dt = ctl%initial_step(h0, d1, d2)
