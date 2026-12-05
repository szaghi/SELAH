type(magnus_stepper)    :: mg
type(box)               :: bx
real(R_P), pointer      :: q(:,:,:,:,:)
real(R_P)               :: h, t, th, y(2)
integer(I4P)            :: s, n, k

bx = box_interior(LAYOUT_V_FIRST, 2_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
allocate(q(2,1,1,1,1))
h = 0.1_R_P
print '(A,I3)', ' the dense action takes blocks of up to MAGNUS_MAX_BLOCK =', MAGNUS_MAX_BLOCK
do s=1, size(MAGNUS_SCHEMES)
   q(:,1,1,1,1) = [1._R_P, 0._R_P]
   call mg%initialize(trim(MAGNUS_SCHEMES(s)), bx%lb, bx%hi, MAGNUS_CALLER)
   do n=0, 9
      t = n * h
      call mg%begin_step(bx, h, q)
      do while (mg%request() /= MAGNUS_DONE)
         if (mg%request() == MAGNUS_ACTION) then    ! q <- exp(h sum_k a_jk A(t_k)) q: a rotation by th
            th = 0._R_P
            do k=1, mg%nodes()
               th = th + h * mg%weight(mg%exponential(), k) * (1._R_P + (t + mg%node_time(k) * h)**2)
            enddo
            y = q(:,1,1,1,1)
            q(:,1,1,1,1) = [cos(th) * y(1) - sin(th) * y(2), sin(th) * y(1) + cos(th) * y(2)]
         endif                                      ! MAGNUS_NODE: nothing to prepare
         call mg%advance(bx)
      enddo
   enddo
   th = 1._R_P + 1._R_P / 3._R_P
   print '(1X,A9,A,ES10.2)', trim(MAGNUS_SCHEMES(s)), ': error at t = 1', norm2(q(:,1,1,1,1) - [cos(th), sin(th)])
   call mg%destroy
enddo
