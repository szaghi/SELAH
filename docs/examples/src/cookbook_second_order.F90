!run second-order-kepler cookbook_second_order kepler
!run second-order-wave cookbook_second_order wave
!run second-order-stormer cookbook_second_order stormer
program cookbook_second_order
!< Cookbook: second-order systems y'' = f(t, y) in the Nystrom form, against their first-order form.
use selah
use gideon, only : gideon_fd_d2_c2
implicit none
integer(I4P), parameter :: NX = 64                                 ! the wave's cells
real(R_P),    parameter :: DX = 1._R_P / NX, PI2 = 2._R_P * acos(-1._R_P)
character(16)           :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('kepler') ; call kepler
case('wave')   ; call wave
case('stormer'); call stormer
case default   ; error stop 'usage: cookbook_second_order kepler|wave|stormer'
endselect

contains
   subroutine kepler
   !< Kepler's orbit (eccentricity 1/2) over one period: each scheme of NYSTROM_SCHEMES, then butcher-6 on the
   !< first-order system (q, p)' = (p, -q/|q|^3), at the same step counts: the error, and the force evaluations.
   !region kepler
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
   !endregion kepler
   endsubroutine kepler

   subroutine print_row(name, stages, order, n, err)
   !< A row of the table (an error at round-off printed so, the same on every machine).
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: stages, order, n
   real(R_P),    intent(in) :: err

   if (err < 1.e-12_R_P) then
      print '(A10,I7,I7,I8,A23,I14)', name, stages, order, n, 'below 1e-12', stages * n
   else
      print '(A10,I7,I7,I8,ES23.2,I14)', name, stages, order, n, err, stages * n
   endif
   endsubroutine print_row

   function first_order_kepler(n) result(err)
   !< butcher-6 on (q, p)' = (p, -q/|q|^3) through the stepper, n steps over one period.
   integer(I4P), intent(in) :: n
   real(R_P)                :: err
   real(R_P), parameter     :: E = 0.5_R_P, T = 2._R_P * acos(-1._R_P)
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), allocatable, target :: u(:,:,:,:,:)
   real(R_P), pointer       :: y(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                :: u0(4), h
   integer(I4P)             :: istep, k

   bx = box_interior(LAYOUT_V_FIRST, 4_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   allocate(u(4,1,1,1,1))
   u0 = [1._R_P - E, 0._R_P, 0._R_P, sqrt((1._R_P + E) / (1._R_P - E))] ; u(:,1,1,1,1) = u0
   call st%initialize('butcher-6', FORM_BUTCHER, lb=bx%lb, ub=bx%hi)
   h = T / n
   do istep=1, n
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, h, u)
         y => st%stage_state() ; r => st%rhs_register()
         r(1:2,1,1,1,1) = y(3:4,1,1,1,1)
         r(3:4,1,1,1,1) = -y(1:2,1,1,1,1) / norm2(y(1:2,1,1,1,1))**3
         call st%end_stage(k, bx, h, u)
      enddo
      call st%finish_step(bx, h, u)
   enddo
   err = maxval(abs(u(:,1,1,1,1) - u0))
   call st%destroy
   endfunction first_order_kepler

   subroutine wave
   !< u_tt = u_xx on 64 periodic cells, GIDEON's second derivative, u = sin(2 pi x), u_t = 0, to t = 1: rkn-64
   !< against butcher-6 on the first-order system (u, v)' = (v, u_xx), the error against the semi-discrete
   !< solution cos(w t) sin(2 pi x), w^2 = (4/dx^2) sin^2(pi dx), the largest over the run (at t = 1 alone, about a
   !< period, u_t = 0 and a phase error shows squared), from 32 to 96 steps (h w_max = 128 h).
   !region wave
   real(R_P)               :: w
   integer(I4P)            :: n

   w = 2._R_P / DX * sin(PI2 / 2._R_P * DX)
   print '(A)', ' form            steps   evaluations   error to t = 1'
   do n=32, 96, 16
      call wave_row(' Nystrom rkn-64 ', n, 6 * n, wave_nystrom(n, w))
   enddo
   do n=32, 96, 16
      call wave_row(' first order b6 ', n, 7 * n, wave_first_order(n, w))
   enddo
   !endregion wave
   endsubroutine wave

   subroutine wave_row(form, n, evals, err)
   !< A row of the wave's table: beyond the step's stability, or at round-off, printed so (the same on every machine).
   character(*), intent(in) :: form
   integer(I4P), intent(in) :: n, evals
   real(R_P),    intent(in) :: err

   if (.not. err < 1._R_P) then
      print '(A,I8,I12,A)', form, n, evals, '         unstable'
   elseif (err < 1.e-12_R_P) then
      print '(A,I8,I12,A)', form, n, evals, '      below 1e-12'
   else
      print '(A,I8,I12,ES17.2)', form, n, evals, err
   endif
   endsubroutine wave_row

   function wave_nystrom(n, w) result(err)
   !< rkn-64, n steps to t = 1: the largest error against the semi-discrete solution.
   integer(I4P), intent(in) :: n
   real(R_P),    intent(in) :: w
   real(R_P)                :: err
   type(nystrom_stepper)    :: ns
   type(box)                :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), p(:,:,:,:,:)
   real(R_P), pointer       :: y(:,:,:,:,:), f(:,:,:,:,:)
   real(R_P)                :: h
   integer(I4P)             :: istep, k, i

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NX, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   allocate(q(1,0:NX+1,0:2,0:2,1), p(1,0:NX+1,0:2,0:2,1)) ; q = 0._R_P ; p = 0._R_P
   q(1,1:NX,1,1,1) = [(sin(PI2 * (i - 0.5_R_P) * DX), i=1, NX)]
   call ns%initialize('rkn-64', lb=lbound(q), ub=ubound(q))
   h = 1._R_P / n ; err = 0._R_P
   do istep=1, n
      call ns%begin_step
      do k=1, ns%stages()
         call ns%begin_stage(k, bx, h, q, p)
         y => ns%stage_state() ; f => ns%rhs_register()
         call laplacian(y(1,:,1,1,1), f(1,:,1,1,1))
         call ns%end_stage(k)
      enddo
      call ns%finish_step(bx, h, q, p)
      err = max(err, maxval(abs(q(1,1:NX,1,1,1) - cos(w * istep * h) * [(sin(PI2 * (i - 0.5_R_P) * DX), i=1, NX)])))
   enddo
   call ns%destroy
   endfunction wave_nystrom

   function wave_first_order(n, w) result(err)
   !< butcher-6 on (u, v)' = (v, u_xx), n steps to t = 1: the same largest error.
   integer(I4P), intent(in) :: n
   real(R_P),    intent(in) :: w
   real(R_P)                :: err
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P), allocatable, target :: u(:,:,:,:,:)
   real(R_P), pointer       :: y(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                :: h
   integer(I4P)             :: istep, k, i

   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, NX, 1_I4P, 1_I4P, 1_I4P, 1_I4P)  ! (u, v)
   allocate(u(2,0:NX+1,0:2,0:2,1)) ; u = 0._R_P
   u(1,1:NX,1,1,1) = [(sin(PI2 * (i - 0.5_R_P) * DX), i=1, NX)]
   call st%initialize('butcher-6', FORM_BUTCHER, lb=lbound(u), ub=ubound(u))
   h = 1._R_P / n ; err = 0._R_P
   do istep=1, n
      call st%begin_step(bx, u)
      do k=1, st%stages()
         call st%begin_stage(k, bx, h, u)
         y => st%stage_state() ; r => st%rhs_register()
         r(1,:,:,:,:) = y(2,:,:,:,:)
         call laplacian(y(1,:,1,1,1), r(2,:,1,1,1))
         call st%end_stage(k, bx, h, u)
      enddo
      call st%finish_step(bx, h, u)
      err = max(err, maxval(abs(u(1,1:NX,1,1,1) - cos(w * istep * h) * [(sin(PI2 * (i - 0.5_R_P) * DX), i=1, NX)])))
   enddo
   call st%destroy
   endfunction wave_first_order

   subroutine stormer
   !< The wave of the previous recipe by Stormer's (explicit) and Cowell's (implicit, 3 stages: the force at q and two
   !< fixed-point stages) multistep schemes, from the exact history: the largest error to t = 1, and the force
   !< evaluations.
   !region stormer
   character(9), parameter :: NAMES(6) = [character(9) :: 'stormer-2', 'stormer-4', 'stormer-8', &
                                                          'cowell-2', 'cowell-4', 'cowell-8']
   real(R_P), allocatable  :: wt(:)
   real(R_P)               :: w
   integer(I4P)            :: s, n, order

   w = 2._R_P / DX * sin(PI2 / 2._R_P * DX)
   print '(A,I3)', ' k-step schemes available: k = 1 ..', STORMER_MAX_STEPS
   print '(A)', ' scheme     order   steps   evaluations   error to t = 1'
   do s=1, size(NAMES)
      call stormer_weights(trim(NAMES(s)), wt, order)               ! the weights and the order
      do n=64, 256, 64
         call stormer_row(NAMES(s), order, n, wave_stormer(trim(NAMES(s)), n, w))
      enddo
   enddo
   !endregion stormer
   endsubroutine stormer

   subroutine stormer_row(name, order, n, err)
   !< A row of the multistep table (beyond the step's stability, or at round-off, printed so).
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: order, n
   real(R_P),    intent(in) :: err
   integer(I4P)             :: evals

   evals = merge(3_I4P, 1_I4P, name(1:6) == 'cowell') * n
   if (.not. err < 1._R_P) then
      print '(A10,I6,I8,I14,A)', name, order, n, evals, '         unstable'
   elseif (err < 1.e-12_R_P) then
      print '(A10,I6,I8,I14,A)', name, order, n, evals, '      below 1e-12'
   else
      print '(A10,I6,I8,I14,ES17.2)', name, order, n, evals, err
   endif
   endsubroutine stormer_row

   function wave_stormer(name, n, w) result(err)
   !< stormer-<k> or cowell-<k>, n steps to t = 1 from the exact history y_{-1}, f_{-j}: the largest error.
   character(*), intent(in) :: name
   integer(I4P), intent(in) :: n
   real(R_P),    intent(in) :: w
   real(R_P)                :: err
   type(stormer_stepper)    :: ss
   type(box)                :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:)
   real(R_P), pointer       :: y(:,:,:,:,:), f(:,:,:,:,:), lev(:,:,:,:,:)
   real(R_P)                :: h, mode(NX)
   integer(I4P)             :: istep, k, i, j

   mode = [(sin(PI2 * (i - 0.5_R_P) * DX), i=1, NX)]
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NX, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   allocate(q(1,0:NX+1,0:2,0:2,1)) ; q = 0._R_P
   call ss%initialize(name, lb=lbound(q), ub=ubound(q), stages=3_I4P)
   h = 1._R_P / n ; err = 0._R_P
   lev => ss%history(0_I4P) ; lev = 0._R_P ; lev(1,1:NX,1,1,1) = cos(w * h) * mode           ! y_{-1}
   do j=1, ss%k - 1                                                                         ! f_{-j} = -w^2 y_{-j}
      lev => ss%history(j) ; lev = 0._R_P ; lev(1,1:NX,1,1,1) = -w**2 * cos(w * j * h) * mode
   enddo
   call ss%resume
   q(1,1:NX,1,1,1) = mode
   do istep=1, n
      call ss%begin_step
      do k=1, ss%stages()
         call ss%begin_stage(k, bx, h, q)
         if (ss%stage_state_is_q(k)) then ; y => q ; else ; y => ss%stage_state() ; endif
         f => ss%rhs_register()
         call laplacian(y(1,:,1,1,1), f(1,:,1,1,1))
         call ss%end_stage(k)
      enddo
      call ss%finish_step(bx, h, q)
      err = max(err, maxval(abs(q(1,1:NX,1,1,1) - cos(w * istep * h) * mode)))
   enddo
   call ss%destroy
   endfunction wave_stormer

   subroutine laplacian(y, f)
   !< f = y_xx, periodic (the ghost cells filled here), GIDEON's centred second derivative.
   real(R_P), intent(inout) :: y(0:)
   real(R_P), intent(inout) :: f(0:)
   integer(I4P)             :: i

   y(0) = y(NX) ; y(NX+1) = y(1)
   do i=1, NX
      call gideon_fd_d2_c2([y(i-1), y(i), y(i+1)], DX, f(i))
   enddo
   endsubroutine laplacian
endprogram cookbook_second_order
