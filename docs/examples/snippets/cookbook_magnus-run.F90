character(*), intent(in) :: scheme
integer(I4P), intent(in) :: nsteps
real(R_P),    intent(in) :: tend
real(R_P)                :: y(4)
type(magnus_stepper)     :: mg
type(box)                :: bx
real(R_P), pointer       :: q(:,:,:,:,:), blk(:,:,:,:,:,:)
real(R_P)                :: h, t, f
integer(I4P)             :: n

bx = box_interior(LAYOUT_V_FIRST, 4_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P) ! 4 components, one cell
allocate(q(4,1,1,1,1)) ; q(:,1,1,1,1) = [1._R_P, 0._R_P, 0._R_P, 0._R_P]
call mg%initialize(scheme, bx%lb, bx%hi, MAGNUS_DENSE, ncomp=4_I4P)
h = tend / nsteps
do n=0, nsteps - 1
   t = n * h
   call mg%begin_step(bx, h, q)
   do while (mg%request() /= MAGNUS_DONE)
      if (mg%request() == MAGNUS_NODE) then          ! A(t + c_k h) = [[0, H], [-H, 0]] in the cell's block
         f = F0 * cos(W0 * (t + mg%node_time(mg%node()) * h))
         blk => mg%block_register() ; blk = 0._R_P
         blk(1,1,1,1,1,3) = 0.5_R_P * W0 ; blk(1,1,1,1,1,4) = f
         blk(2,1,1,1,1,3) = f            ; blk(2,1,1,1,1,4) = -0.5_R_P * W0
         blk(3:4,1,1,1,1,1:2) = -blk(1:2,1,1,1,1,3:4)
      endif
      call mg%advance(bx)                           ! after the last node: every exponential, per cell
   enddo
enddo
y = q(:,1,1,1,1)
call mg%destroy ; deallocate(q)
