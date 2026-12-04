real(R_P), parameter    :: E = 0.5_R_P, T = 2._R_P * acos(-1._R_P)
type(nystrom_stepper)   :: ns
type(nystrom_tableau)   :: nt
type(box)               :: bx
real(R_P), allocatable, target :: q(:,:,:,:,:), p(:,:,:,:,:)
real(R_P), pointer      :: y(:,:,:,:,:), f(:,:,:,:,:)
real(R_P)               :: h, err
integer(I4P)            :: s, n, istep, k

bx = box_interior(LAYOUT_V_FIRST, 2_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P) ! (x, y) on one cell
allocate(q(2,1,1,1,1), p(2,1,1,1,1))
print '(A)', ' scheme     stages  order   steps   error after a period   evaluations'
do s=1, size(NYSTROM_SCHEMES)
   nt = nystrom(trim(NYSTROM_SCHEMES(s)))
   call ns%initialize(trim(NYSTROM_SCHEMES(s)), lb=bx%lb, ub=bx%hi)
   do n=50, 100, 50
      q(:,1,1,1,1) = [1._R_P - E, 0._R_P] ; p(:,1,1,1,1) = [0._R_P, sqrt((1._R_P + E) / (1._R_P - E))]
      h = T / n
      do istep=1, n
         call ns%begin_step
         do k=1, ns%stages()
            call ns%begin_stage(k, bx, h, q, p)         ! Y_k = q + c_k h p + h^2 sum abar_kj F_j
            y => ns%stage_state() ; f => ns%rhs_register()
            f(:,1,1,1,1) = -y(:,1,1,1,1) / norm2(y(:,1,1,1,1))**3
            call ns%end_stage(k)
         enddo
         call ns%finish_step(bx, h, q, p)            ! q and p together
      enddo
      err = max(maxval(abs(q(:,1,1,1,1) - [1._R_P - E, 0._R_P])), &
                maxval(abs(p(:,1,1,1,1) - [0._R_P, sqrt((1._R_P + E) / (1._R_P - E))])))
      call print_row(trim(NYSTROM_SCHEMES(s)), nt%s, nt%order, n, err)
   enddo
   call ns%destroy
enddo
do n=50, 100, 50
   call print_row('butcher-6', 7_I4P, 6_I4P, n, first_order_kepler(n))
enddo
