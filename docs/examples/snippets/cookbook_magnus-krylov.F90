integer(I4P), parameter :: NX = 64_I4P, NSTEPS = 20_I4P
real(R_P),    parameter :: DX = 1._R_P / NX, PI2 = 2._R_P * acos(-1._R_P)
character(8), parameter :: SCHEMES(3) = [character(8) :: 'cf4-2', 'cf6-5opt', 'cf8-11']
type(magnus_stepper)    :: mg
type(box)               :: bx
real(R_P), pointer      :: q(:,:,:,:,:), x(:,:,:,:,:), y(:,:,:,:,:)
real(R_P)               :: h, t, w, d, th, err, ex
integer(I4P)            :: s, n, i, k, iters, reductions

allocate(q(1,0:NX+1,1,1,1))                  ! one ghost cell each side of the 64 cells
bx%lb = lbound(q) ; bx%lo = [1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P] ; bx%hi = [1_I4P, NX, 1_I4P, 1_I4P, 1_I4P]
h = 1._R_P / NSTEPS
print '(A)', ' scheme     error at t = 1   | |u| - |u0| |   Krylov iterations per exponential   reductions per step'
do s=1, size(SCHEMES)
   q(1,1:NX,1,1,1) = [(sin(PI2 * (i - 0.5_R_P) * DX), i=1, NX)]
   call mg%initialize(trim(SCHEMES(s)), lbound(q), ubound(q), MAGNUS_KRYLOV, skew=.true.)
   iters = 0_I4P ; reductions = 0_I4P
   do n=0, NSTEPS - 1
      t = n * h
      call mg%begin_step(bx, h, q)
      do while (mg%request() /= MAGNUS_DONE)
         select case(mg%request())
         case(MAGNUS_APPLY)                 ! apply_out = -(sum_k a_jk c(t_k)) D apply_in
            w = 0._R_P
            do k=1, mg%nodes()
               w = w + mg%weight(mg%exponential(), k) * (1._R_P + 0.5_R_P * cos(PI2 * (t + mg%node_time(k) * h)))
            enddo
            x => mg%apply_in() ; y => mg%apply_out()
            x(1,0,1,1,1) = x(1,NX,1,1,1) ; x(1,NX+1,1,1,1) = x(1,1,1,1,1) ! the halo: periodic here
            do i=1, NX
               call gideon_fd_d1_c2(x(1,i-1:i+1,1,1,1), DX, d)
               y(1,i,1,1,1) = -w * d
            enddo
         case(MAGNUS_REDUCE)                ! mpi_allreduce(mg%sums(1:mg%nsums)) over the boxes and ranks: one here
         endselect
         call mg%advance(bx)
      enddo
      iters = iters + mg%krylov ; reductions = reductions + mg%reductions
   enddo
   th = sin(PI2 * DX) / (PI2 * DX)              ! the semi-discrete speed factor; int_0^1 c = 1
   err = 0._R_P
   do i=1, NX
      ex = sin(PI2 * ((i - 0.5_R_P) * DX - th)) ; err = max(err, abs(q(1,i,1,1,1) - ex))
   enddo
   print '(1X,A9,ES14.2,ES18.2,F22.1,F26.1)', trim(SCHEMES(s)), err, &
         abs(norm2(q(1,1:NX,1,1,1)) - sqrt(0.5_R_P * NX)), real(iters, R_P) / (NSTEPS * mg%exponentials()), &
         real(reductions, R_P) / NSTEPS
   call mg%destroy
enddo
print '(A,I3)', ' the Krylov space holds at most MAGNUS_MAX_KRYLOV =', MAGNUS_MAX_KRYLOV
