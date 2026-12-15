!run stiff-newton cookbook_stiff newton
!run stiff-newton-diagonal cookbook_stiff diagonal
!run stiff-anderson cookbook_stiff anderson
!run stiff-krylov cookbook_stiff krylov
!run stiff-dirk cookbook_stiff dirk
!run stiff-firk cookbook_stiff firk
!run stiff-firk-selah cookbook_stiff firk-selah
program cookbook_stiff
!< Cookbook: stiff pointwise terms solved in the implicit stage, by Newton's method cell by cell.
use selah
use gideon, only : gideon_fd_d2_c2
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('newton')   ; call newton
case('diagonal') ; call diagonal
case('anderson') ; call anderson
case('krylov')   ; call krylov
case('dirk')     ; call dirk
case('firk')     ; call firk
case('firk-selah') ; call firk_selah
case default     ; error stop 'usage: cookbook_stiff newton|diagonal|anderson|krylov|dirk|firk|firk-selah'
endselect

contains
   subroutine newton
   !< Robertson's kinetics (1966) in every cell: y1' = -0.04 y1 + 1e4 y2 y3, y2' = 0.04 y1 - 1e4 y2 y3 - 3e7 y2^2,
   !< y3' = 3e7 y2^2, from (1, 0, 0). bdf-1 (backward Euler, one step: no history to write) with iterations=2: stage 2
   !< is the implicit stage, solved by the block-diagonal Newton with the caller's 3 x 3 Jacobian per cell; the step
   !< grows by 1.5 from 1e-5 to t = 40, far beyond the explicit bound (2/|lambda| about 1e-4 at t = 40).
   !region newton
   integer(I4P), parameter :: NV = 3, NCELL = 4
   type(stepper)           :: st
   type(newton_solver)     :: nw
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
   real(R_P)               :: t, dt, dmax
   integer(I4P)            :: k, n, itmax

   if (NV > NEWTON_MAX_BLOCK) error stop 'newton: a block of at most NEWTON_MAX_BLOCK components'
   bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P) ! (v, i, j, k, b), no ghost cells
   allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))                        ! jac(v, cell, w) = dR_v/dy_w
   q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
   call st%initialize('bdf-1', FORM_MULTISTEP, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=2_I4P)
   call nw%initialize(NEWTON_BLOCK, atol=1.e-14_R_P, rtol=1.e-10_R_P)
   t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
   print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
   do n=1, 40
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(k)) then
            y => q
         else                                              ! U = E + gamma R(U), Newton from U^n
            call st%stage_state_view(y)
            call st%explicit_part_view(e)
            y = q
            call nw%start
            do
               call robertson(y, r)
               call robertson_jacobian(y, jac)
               dmax = nw%update(bx, dt * st%stage_gamma(k), e, r, y, jac=jac)
               if (nw%converged(dmax)) exit                 ! with MPI: dmax reduced (max) over the ranks first
            enddo
            itmax = max(itmax, nw%iterations)
         endif
         call robertson(y, r)                              ! the stage's residual, at the solution
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
      t = t + dt
      if (mod(n, 6) == 0 .or. t >= 40._R_P) print '(ES9.2,3ES13.5,A12,I8)', t, q(:,1,1,1,1), &
         merge('below 1e-14', 'ABOVE 1e-14', abs(sum(q(:,1,1,1,1)) - 1._R_P) < 1.e-14_R_P), itmax
      dt = min(1.5_R_P * dt, 40._R_P - t)
      if (dt <= 0._R_P) exit
   enddo
   call st%destroy
   !endregion newton
   endsubroutine newton

   subroutine diagonal
   !< Radiative cooling in every cell, u' = -s (u^4 - 1), u from 2 to 16 over the cells, s = 100: each cell's term
   !< depends on its own u only, the diagonal form (dR/du by one more residual, no Jacobian to write). bdf-1, dt = 0.1:
   !< s dt 4 u^3 = 1.6e5 where u = 16, far beyond any explicit step.
   !region diagonal
   integer(I4P), parameter :: NCELL = 4
   real(R_P),    parameter :: S = 100._R_P, DT = 0.1_R_P
   type(stepper)           :: st
   type(newton_solver)     :: nw
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), yp(:,:,:,:,:), rp(:,:,:,:,:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
   integer(I4P)            :: k, n, it(NCELL), i

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   allocate(q(1,NCELL,1,1,1), yp(1,NCELL,1,1,1), rp(1,NCELL,1,1,1))
   q(1,:,1,1,1) = [(2._R_P**i, i=1, NCELL)]                ! 2, 4, 8, 16
   call st%initialize('bdf-1', FORM_MULTISTEP, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=2_I4P)
   call nw%initialize(NEWTON_DIAGONAL, atol=1.e-14_R_P, rtol=1.e-12_R_P, max_iterations=30_I4P)
   print '(A)', ' step       u (four cells)                              Newton iterations'
   do n=1, 5
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(k)) then
            y => q
         else
            call st%stage_state_view(y)
            call st%explicit_part_view(e)
            y = q
            call nw%start
            do
               r = -S * (y**4 - 1._R_P)                    ! R(y)
               call nw%perturb(bx, y, yp)
               rp = -S * (yp**4 - 1._R_P)                  ! R(y + h): the difference quotient's
               if (nw%converged(nw%update(bx, dt * st%stage_gamma(k), e, r, y, rp=rp, yp=yp))) exit
            enddo
            it(1) = nw%iterations
         endif
         r = -S * (y**4 - 1._R_P)
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      print '(I5,4F12.7,I10)', n, q(1,:,1,1,1), it(1)
   enddo
   call st%destroy
   !endregion diagonal
   endsubroutine diagonal

   subroutine anderson
   !< The 1-D heat equation u_t = u_xx on 32 cells, u = 0 at both ends, bdf-1 at 10 times forward Euler's bound: the
   !< plain iteration U <- E + gamma R(U) diverges (gamma times the largest eigenvalue is 20); Anderson's acceleration
   !< of depth m converges with no Jacobian, each iteration one residual and one reduction (sums_size() partial sums).
   !region anderson
   integer(I4P), parameter :: NX = 32
   real(R_P),    parameter :: H = 1._R_P / (NX + 1), DT = 10._R_P * 0.5_R_P * H**2
   type(stepper)           :: st
   type(anderson_mixing)   :: aa
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:)
   real(R_P), pointer      :: y(:), r(:)
   real(R_P), allocatable  :: sums(:)
   integer(I4P)            :: k, istep, m, i, its

   bx = box_interior(lb=[0_I4P], ub=[NX+1], ngc=1_I4P, components=.false.)
   print '(A)', ' depth  residuals per step (5 steps)   u(1/2) at t = 5 dt'
   do m=8, ANDERSON_MAX_DEPTH, 4                            ! depth 8, 12, 16 (4 diverges here)
      allocate(q(0:NX+1))
      q = [(sin(acos(-1._R_P) * i * H) + 0.5_R_P * sin(7._R_P * acos(-1._R_P) * i * H), i=0, NX+1)]
      q(0) = 0._R_P ; q(NX+1) = 0._R_P
      call st%initialize('bdf-1', FORM_MULTISTEP, lb=[0_I4P], ub=[NX+1], components=.false., iterations=2_I4P)
      call aa%initialize(m, rtol=1.e-12_R_P, max_iterations=200_I4P)
      allocate(sums(aa%sums_size()))
      write(*, '(I6,A)', advance='no') m, '  '
      do istep=1, 5
         call st%begin_step(bx, q)
         do k=1, st%stages()
            call st%begin_stage(k, bx, DT, q)
            call st%rhs_register_view(r)
            if (st%stage_state_is_q(k)) then
               call heat(q, r, H)
            else                                           ! Anderson from E + gamma R(U^n), the stepper's iterate
               call st%stage_state_view(y)
               call aa%start
               do
                  call heat(y, r, H)
                  call aa%residual(bx, DT * st%stage_gamma(k), st%explicit_part(), st%rhs_register(), &
                                   st%stage_state(), sums)
                  if (aa%converged(sums)) exit             ! with MPI: sums reduced (summed) over the ranks first
                  call aa%mix(bx, st%stage_state(), sums)
               enddo
               its = aa%iterations
            endif
            call st%end_stage(k, bx, DT, q)
         enddo
         call st%finish_step(bx, DT, q)
         write(*, '(I5)', advance='no') its
      enddo
      print '(F17.10)', q(NX/2 + 1) / 2._R_P + q(NX/2) / 2._R_P
      call st%destroy ; call aa%destroy
      deallocate(q, sums)
   enddo
   !endregion anderson
   endsubroutine anderson

   subroutine krylov
   !< The same heat equation at 100 times forward Euler's bound (gamma lambda up to 200): Newton-GMRES, its
   !< Jacobian-vector products by difference quotient, one residual and one reduction per Krylov iteration; the
   !< caller answers the solver's requests.
   !region krylov
   integer(I4P), parameter :: NX = 32
   real(R_P),    parameter :: H = 1._R_P / (NX + 1), DT = 100._R_P * 0.5_R_P * H**2
   type(stepper)           :: st
   type(newton_krylov)     :: nk
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:)
   integer(I4P)            :: k, istep, i

   bx = box_interior(lb=[0_I4P], ub=[NX+1], ngc=1_I4P, components=.false.)
   allocate(q(0:NX+1))
   q = [(sin(acos(-1._R_P) * i * H) + 0.5_R_P * sin(7._R_P * acos(-1._R_P) * i * H), i=0, NX+1)]
   call st%initialize('bdf-1', FORM_MULTISTEP, lb=[0_I4P], ub=[NX+1], components=.false., iterations=2_I4P)
   call nk%initialize(m=NK_MAX_RESTART, rtol=1.e-12_R_P)    ! GMRES(16), no preconditioner
   print '(A)', ' step  Newton steps  Krylov iterations  reductions  residuals      u(1/2)'
   do istep=1, 5
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, q)
         if (st%stage_state_is_q(k)) then
            r => st%rhs_register()
            call heat(q, r(1,:,1,1,1), H)
         else                                              ! Newton-GMRES from E + gamma R(U^n)
            call nk%start(DT * st%stage_gamma(k), st%explicit_part(), st%stage_state(), st%rhs_register())
            do while (nk%request() /= NK_DONE)
               select case(nk%request())
               case(NK_RESIDUAL)                           ! R at the state it names, into the register it names
                  y => nk%state_view() ; r => nk%residual_view()
                  call heat(y(1,:,1,1,1), r(1,:,1,1,1), H)
               case(NK_REDUCE)                             ! with MPI: nk%sums(1:nk%nsums) summed over the ranks
               case(NK_PRECONDITION)                       ! not asked: initialize(preconditioned=.false.)
               endselect
               call nk%advance(bx)
            enddo
         endif
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      print '(I5,I10,I17,I15,I11,F17.10)', istep, nk%newton, nk%krylov, nk%reductions, nk%residuals, &
            q(NX/2 + 1) / 2._R_P + q(NX/2) / 2._R_P
   enddo
   call st%destroy ; call nk%destroy
   !endregion krylov
   endsubroutine krylov

   subroutine dirk
   !< Robertson's kinetics as in `newton`, by alexander-3 (Alexander's three-stage L-stable SDIRK, third order) with
   !< iterations=0: every stage is implicit and solved in place by the same Newton; no residual is written, the stepper
   !< recovers each stage's derivative from the solve (#13, D2). The same steps as `newton`.
   !region dirk
   integer(I4P), parameter :: NV = 3, NCELL = 4
   type(stepper)           :: st
   type(newton_solver)     :: nw
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
   real(R_P)               :: t, dt, dmax
   integer(I4P)            :: k, n, itmax

   bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))
   q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
   call st%initialize('alexander-3', FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=0_I4P)
   call nw%initialize(NEWTON_BLOCK, atol=1.e-14_R_P, rtol=1.e-10_R_P)
   t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
   print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
   do n=1, 40
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         call st%rhs_register_view(r)
         call st%stage_state_view(y)                    ! E_i: Newton's first guess
         if (st%stage_needs_residual(k)) then           ! an explicit row (none in alexander-3)
            call robertson(y, r)
         else                                           ! U = E_i + dt a_ii R(U), in place
            call st%explicit_part_view(e)
            call nw%start
            do
               call robertson(y, r)                     ! r is scratch here: the stepper recovers K_i at end_stage
               call robertson_jacobian(y, jac)
               dmax = nw%update(bx, dt * st%stage_gamma(k), e, r, y, jac=jac)
               if (nw%converged(dmax)) exit
            enddo
            itmax = max(itmax, nw%iterations)
         endif
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
      t = t + dt
      if (mod(n, 6) == 0 .or. t >= 40._R_P) print '(ES9.2,3ES13.5,A12,I8)', t, q(:,1,1,1,1), &
         merge('below 1e-14', 'ABOVE 1e-14', abs(sum(q(:,1,1,1,1)) - 1._R_P) < 1.e-14_R_P), itmax
      dt = min(1.5_R_P * dt, 40._R_P - t)
      if (dt <= 0._R_P) exit
   enddo
   call st%destroy
   !endregion dirk
   endsubroutine dirk

   subroutine firk
   !< Robertson's kinetics as in `newton`, by radau-iia-3 (the three-stage Radau IIA, order 5, #17) in
   !< FORM_FULLY_IMPLICIT: the three stages are one coupled system, iterated in windows by the caller's simplified
   !< Newton: per cell the 9 x 9 block I - dt A x J, J frozen at q^n, built once per step; each window the
   !< stepper builds Y_i = q + Z_i, the caller writes R(Y_i) and updates every Z_i. The same steps as `newton`.
   !region firk
   integer(I4P), parameter :: NV = 3, NCELL = 4, S = 3
   type(stepper)           :: st
   type(box)               :: bx
   type(butcher_tableau)   :: bt
   real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), z(:,:,:,:,:)
   real(R_P)               :: m(S*NV,S*NV,NCELL), mc(S*NV,S*NV), g(S*NV), t, dt, dmax
   integer(I4P)            :: it, n, c, ii, jj, v, w, itmax

   bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))
   q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
   call st%initialize('radau-iia-3', FORM_FULLY_IMPLICIT, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, &
                      iterations=0_I4P)
   bt = butcher('radau-iia-3')
   t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
   print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
   do n=1, 40
      call st%begin_step(bx, q)                         ! Z_i = 0
      call robertson_jacobian(q, jac)                   ! J frozen at q^n: the block I - dt A x J per cell
      do c=1, NCELL
         do jj=1, S ; do ii=1, S ; do w=1, NV ; do v=1, NV
            m((ii-1)*NV+v,(jj-1)*NV+w,c) = merge(1._R_P, 0._R_P, ii == jj .and. v == w) - dt * bt%a(ii,jj) * jac(v,c,1,1,1,w)
         enddo ; enddo ; enddo ; enddo
      enddo
      do it=1, 20
         call st%begin_iteration(it, bx, q)             ! Y_i = q + Z_i
         do ii=1, S
            y => st%stage_state(ii) ; r => st%rhs_register(ii)
            call robertson(y, r)
         enddo
         dmax = 0._R_P
         do c=1, NCELL                                  ! (I - dt A x J) dZ = -Z + dt (A x I) R, then Z = Z + dZ
            do ii=1, S
               z => st%stage_increment(ii)
               g((ii-1)*NV+1:ii*NV) = -z(:,c,1,1,1)
               do jj=1, S
                  r => st%rhs_register(jj)
                  g((ii-1)*NV+1:ii*NV) = g((ii-1)*NV+1:ii*NV) + dt * bt%a(ii,jj) * r(:,c,1,1,1)
               enddo
            enddo
            mc = m(:,:,c)
            call dense_solve(mc, g)
            do ii=1, S
               z => st%stage_increment(ii)
               z(:,c,1,1,1) = z(:,c,1,1,1) + g((ii-1)*NV+1:ii*NV)
               dmax = max(dmax, maxval(abs(g((ii-1)*NV+1:ii*NV)) / (1.e-14_R_P + 1.e-10_R_P * abs(q(:,c,1,1,1)))))
            enddo
         enddo
         call st%end_iteration(it)
         if (dmax <= 1._R_P) exit                       ! with MPI: dmax reduced (max) over the ranks first
      enddo
      itmax = max(itmax, it)
      call st%finish_step(bx, dt, q)                    ! q + Z_3: radau-iia-3 is stiffly accurate
      t = t + dt
      if (mod(n, 6) == 0 .or. t >= 40._R_P) print '(ES9.2,3ES13.5,A12,I8)', t, q(:,1,1,1,1), &
         merge('below 1e-14', 'ABOVE 1e-14', abs(sum(q(:,1,1,1,1)) - 1._R_P) < 1.e-14_R_P), itmax
      dt = min(1.5_R_P * dt, 40._R_P - t)
      if (dt <= 0._R_P) exit
   enddo
   call st%destroy
   !endregion firk
   endsubroutine firk

   subroutine firk_selah
   !< `firk` with SELAH's solve (#17, 2.2): iterations=20, the caller writes the block J once per step and the residuals
   !< each window; solve_iteration makes the simplified Newton step per cell, one real and one complex 3 x 3 solve through
   !< radau-iia-3's typed transformation, in place of the 9 x 9 block. The same steps and stopping test as `firk`.
   !region firk-selah
   integer(I4P), parameter :: NV = 3, NCELL = 4
   type(stepper)           :: st
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), jac(:,:,:,:,:,:)
   real(R_P)               :: t, dt, dmax
   integer(I4P)            :: it, n, ii, itmax

   bx = box_interior(LAYOUT_V_FIRST, NV, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   allocate(q(NV,NCELL,1,1,1), jac(NV,NCELL,1,1,1,NV))
   q = 0._R_P ; q(1,:,:,:,:) = 1._R_P
   call st%initialize('radau-iia-3', FORM_FULLY_IMPLICIT, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, &
                      iterations=20_I4P)
   t = 0._R_P ; dt = 1.e-5_R_P ; itmax = 0
   print '(A)', '     t          y1           y2           y3      |y1+y2+y3-1|  Newton iterations'
   do n=1, 40
      call st%begin_step(bx, q)                         ! Z_i = 0
      call robertson_jacobian(q, jac)                   ! J frozen at q^n, per cell
      do it=1, 20
         call st%begin_iteration(it, bx, q)             ! Y_i = q + Z_i
         do ii=1, st%stages()
            call robertson(st%stage_state(ii), st%rhs_register(ii))
         enddo
         call st%solve_iteration(bx, dt, jac, dmax, atol=1.e-14_R_P, rtol=1.e-10_R_P) ! SELAH: every Z_i, per cell
         call st%end_iteration(it)
         if (dmax <= 1._R_P) exit                       ! with MPI: dmax reduced (max) over the ranks first
      enddo
      itmax = max(itmax, it)
      call st%finish_step(bx, dt, q)
      t = t + dt
      if (mod(n, 6) == 0 .or. t >= 40._R_P) print '(ES9.2,3ES13.5,A12,I8)', t, q(:,1,1,1,1), &
         merge('below 1e-14', 'ABOVE 1e-14', abs(sum(q(:,1,1,1,1)) - 1._R_P) < 1.e-14_R_P), itmax
      dt = min(1.5_R_P * dt, 40._R_P - t)
      if (dt <= 0._R_P) exit
   enddo
   call st%destroy
   !endregion firk-selah
   endsubroutine firk_selah

   pure subroutine dense_solve(a, b)
   !< b = a^-1 b by Gaussian elimination with partial pivoting (a is overwritten).
   real(R_P), intent(inout) :: a(:,:) !< Matrix.
   real(R_P), intent(inout) :: b(:)   !< Right-hand side, then solution.
   real(R_P)                :: f
   integer(I4P)             :: n, ii, jj, p

   n = size(b)
   do jj=1, n
      p = jj - 1_I4P + maxloc(abs(a(jj:n,jj)), dim=1)
      if (p /= jj) then
         a([jj,p],:) = a([p,jj],:)
         b([jj,p]) = b([p,jj])
      endif
      do ii=jj+1, n
         f = a(ii,jj) / a(jj,jj)
         a(ii,jj:) = a(ii,jj:) - f * a(jj,jj:)
         b(ii) = b(ii) - f * b(jj)
      enddo
   enddo
   do jj=n, 1, -1
      b(jj) = (b(jj) - sum(a(jj,jj+1:) * b(jj+1:))) / a(jj,jj)
   enddo
   endsubroutine dense_solve

   subroutine heat(u, r, h)
   !< R = u_xx, GIDEON's second derivative; u = 0 at both ends (the ghost cells 0 and size(u) - 1).
   real(R_P), intent(inout) :: u(0:)        !< State.
   real(R_P), intent(inout) :: r(0:)        !< Residual.
   real(R_P), intent(in)    :: h            !< Grid step.
   integer(I4P)             :: j, nx        !< Cell, interior cells.

   nx = size(u) - 2
   u(0) = 0._R_P ; u(nx+1) = 0._R_P
   do j=1, nx
      call gideon_fd_d2_c2([u(j-1), u(j), u(j+1)], h, r(j))
   enddo
   endsubroutine heat

   subroutine robertson(y, r)
   !< Robertson's residual, every cell.
   real(R_P), intent(in)    :: y(:,:,:,:,:) !< State.
   real(R_P), intent(inout) :: r(:,:,:,:,:) !< Residual.

   r(1,:,:,:,:) = -0.04_R_P * y(1,:,:,:,:) + 1.e4_R_P * y(2,:,:,:,:) * y(3,:,:,:,:)
   r(3,:,:,:,:) = 3.e7_R_P * y(2,:,:,:,:)**2
   r(2,:,:,:,:) = -r(1,:,:,:,:) - r(3,:,:,:,:)
   endsubroutine robertson

   subroutine robertson_jacobian(y, jac)
   !< Its Jacobian, jac(v, cell, w) = dR_v/dy_w.
   real(R_P), intent(in)    :: y(:,:,:,:,:)     !< State.
   real(R_P), intent(inout) :: jac(:,:,:,:,:,:) !< Blocks.

   jac(1,:,:,:,:,1) = -0.04_R_P
   jac(1,:,:,:,:,2) = 1.e4_R_P * y(3,:,:,:,:)
   jac(1,:,:,:,:,3) = 1.e4_R_P * y(2,:,:,:,:)
   jac(3,:,:,:,:,1) = 0._R_P
   jac(3,:,:,:,:,2) = 6.e7_R_P * y(2,:,:,:,:)
   jac(3,:,:,:,:,3) = 0._R_P
   jac(2,:,:,:,:,:) = -jac(1,:,:,:,:,:) - jac(3,:,:,:,:,:)
   endsubroutine robertson_jacobian
endprogram cookbook_stiff
