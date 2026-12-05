real(R_P), parameter    :: H = 0.05_R_P
integer(I4P), parameter :: NSTEPS = 10000_I4P
type(stepper)           :: st
type(box)               :: bx
real(R_P), allocatable, target :: u(:,:,:,:,:)
real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:)
real(R_P)               :: t, a(4,4), f
integer(I4P)            :: n, k

print '(A,ES10.2)', ' cf4-2: | |psi|^2 - 1 | after 10^4 steps:', abs(sum(run('cf4-2', NSTEPS, NSTEPS * H)**2) - 1._R_P)
bx = box_interior(LAYOUT_V_FIRST, 4_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
allocate(u(4,1,1,1,1)) ; u(:,1,1,1,1) = [1._R_P, 0._R_P, 0._R_P, 0._R_P]
call st%initialize(SCHEME_RK4, FORM_BUTCHER, lb=bx%lb, ub=bx%hi)
do n=0, NSTEPS - 1
   t = n * H
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, H, u)
      y => st%stage_state() ; if (st%stage_state_is_q(k)) y => u
      r => st%rhs_register()
      f = F0 * cos(W0 * (t + st%stage_time(k) * H))
      a = 0._R_P ; a(1,3) = 0.5_R_P * W0 ; a(1,4) = f ; a(2,3) = f ; a(2,4) = -0.5_R_P * W0
      a(3:4,1:2) = -a(1:2,3:4)
      r(:,1,1,1,1) = matmul(a, y(:,1,1,1,1))
      call st%end_stage(k, bx, H, u)
   enddo
   call st%finish_step(bx, H, u)
enddo
print '(A,ES10.2)', ' rk4:   | |psi|^2 - 1 | after 10^4 steps:', abs(sum(u(:,1,1,1,1)**2) - 1._R_P)
call st%destroy
