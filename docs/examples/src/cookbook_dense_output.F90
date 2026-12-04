!run dense-output cookbook_dense_output
!run dense-output-hermite cookbook_dense_output hermite
program cookbook_dense_output
!< Cookbook, dense output: the solution at given times inside the steps, from the step's own residuals.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells of u' = -u^2, u(0) = 0.5, ..., 2
real(R_P),    parameter :: DT=0.25_R_P                       ! the step: the output times fall inside it
real(R_P),    parameter :: T_OUT(5) = [0.1_R_P, 0.3_R_P, 0.35_R_P, 0.6_R_P, 0.9_R_P] ! output times
type(stepper)           :: st
type(butcher_tableau)   :: bt
type(box)               :: bx
real(R_P), allocatable, target :: u(:)
real(R_P), pointer      :: us(:), r(:)
real(R_P)               :: u0(M), out(M), r_end(M), t, theta
integer(I4P)            :: k, j, i
character(16)           :: what

u0 = [(0.5_R_P * j, j=1, M)] ; u = u0 ; out = 0._R_P
bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
call get_command_argument(1, what)
if (trim(what) == 'hermite') then
   call hermite
   stop
endif
call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
bt = butcher(SCHEME_DOPRI_54)
print '(A,I2,A)', 'dopri-54: a continuous extension of order', bt%dense_order, '; its weights at theta = 1/2:'
print '(7F9.5)', dense_weights(bt, 0.5_R_P)
print '(A)', '   t      largest error of the output'
t = 0._R_P ; i = 1
!region loop
do while (t < 1._R_P)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, u)
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = -us**2                                             ! the caller's residual
      call st%end_stage(k, bx, DT, u)
   enddo
   call st%finish_step(bx, DT, u)                            ! u is u^{n+1}; the residuals are kept until begin_step
   do while (i <= size(T_OUT))                               ! every output time inside this step
      if (T_OUT(i) > t + DT) exit
      theta = (T_OUT(i) - t) / DT
      call st%dense_output(theta, bx, DT, u, out)            ! out = the solution at t + theta DT
      print '(F6.2,ES16.2)', T_OUT(i), maxval(abs(out - u0 / (1._R_P + u0 * T_OUT(i))))
      i = i + 1
   enddo
   t = t + DT
enddo
!endregion loop
call st%destroy

contains
   subroutine hermite
   !< rk4 has no continuous extension: Hermite's cubic from q^n, q^{n+1} and the residuals at both ends.
   call st%initialize(SCHEME_RK4, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
   print '(A)', '   t      largest error of rk4''s Hermite output'
   t = 0._R_P ; i = 1
   !region hermite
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
   !endregion hermite
   call st%destroy
   endsubroutine hermite
endprogram cookbook_dense_output
