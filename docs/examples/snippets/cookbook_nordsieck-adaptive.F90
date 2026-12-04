type(nordsieck_stepper) :: ns
type(box)               :: bx
real(R_P), allocatable, target :: q(:,:,:,:,:), hf(:,:,:,:,:)
real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:)
real(R_P)               :: t, tol, sums(5), h_next, err
integer(I4P)            :: k, it, q_next, qhi
logical                 :: accept

bx = box_interior(LAYOUT_V_FIRST, 2_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P) ! (y, v) on one cell
allocate(q(2,1,1,1,1), hf(2,1,1,1,1))
print '(A)', '   tol      error at t = 10   steps  rejected  highest order'
do it=1, 3
   tol = 10._R_P**(-2 * it - 2)
   q(:,1,1,1,1) = [1._R_P, 0._R_P] ; hf(:,1,1,1,1) = 1.e-4_R_P * [0._R_P, -1._R_P] ! h (v, -y)
   call ns%initialize(NORDSIECK_ADAMS, lb=bx%lb, ub=bx%hi)
   call ns%start(bx, 1.e-4_R_P, hf)
   t = 0._R_P ; qhi = 1
   do while (t < 10._R_P - 1.e-12_R_P)
      if (t + ns%h > 10._R_P) call ns%set_step(bx, 10._R_P - t)
      call ns%begin_step(bx, q)
      do k=1, ns%stages()
         call ns%begin_stage(k, bx)
         y => ns%stage_state() ; r => ns%rhs_register()
         r(1,:,:,:,:) = y(2,:,:,:,:) ; r(2,:,:,:,:) = -y(1,:,:,:,:)
         call ns%end_stage(k)
      enddo
      call ns%error_sums(bx, q, tol, tol, sums)     ! with MPI: sums reduced (summed) over the ranks first
      call ns%select(sums, accept, h_next, q_next)  ! accept? and the next step and order
      if (accept) then
         t = t + ns%h
         call ns%finish_step(bx, q)
         qhi = max(qhi, ns%q)
      else
         call ns%reject_step(bx)
      endif
      if (q_next /= ns%q) call ns%set_order(bx, q_next)
      call ns%set_step(bx, h_next)
   enddo
   err = max(abs(q(1,1,1,1,1) - cos(t)), abs(q(2,1,1,1,1) + sin(t)))
   print '(ES8.1,ES14.2,I11,I9,I12)', tol, err, ns%accepted, ns%rejected, qhi
   call ns%destroy
enddo
