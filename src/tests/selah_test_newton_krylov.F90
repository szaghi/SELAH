!< SELAH test: matrix-free Newton–GMRES in the implicit stage (selah_newton_krylov), on the host or the device.

#include "fundal.H"
program selah_test_newton_krylov
!< SELAH test: matrix-free Newton–GMRES in the implicit stage (selah_newton_krylov), on the host or the device.
!<
!< The 2-D heat equation u_t = u_xx + u_yy + 1 on the unit square, 64 x 64 interior cells, u = 0 on the boundary
!< (the ghost cells), the Laplacian GIDEON's (gideon_fd_d2_c2: the space operator comes from GIDEON); bdf-2 at dt =
!< 25 h^2, 100 times forward Euler's bound, from u^0 = 16 x(1 - x) y(1 - y) e^(x - y) + sin(5 pi x) sin(3 pi y)/10
!< and the history U^{-1} = u^0, 5 steps, `iterations=2`: stage 2 solved by newton_krylov (GMRES(16), rtol 1e-12):
!<+ **The dense direct solve.** U^5 at 16 points and its 2-norm match notes/heat-bdf2-reference.py (numpy, each
!<  step by a dense LU of I - 2/3 dt A) within 1e-8, unpreconditioned and with a Jacobi preconditioner of the
!<  caller's (M = 1 + 4 gamma / h^2).
!<+ **The Nordsieck form** (#11, 5.2): the same 5 steps by `nordsieck_stepper`'s BDF of order 2 (its array from the
!<  same history), newton_krylov in its implicit stage: the same reference within 1e-8.
!<+ **One reduction per Krylov iteration.** Unpreconditioned, the reductions asked in the Krylov iterations equal the
!<  iterations plus the reorthogonalisations, and these are at most 1 in 10 iterations (printed).
!<+ **CGS2 near breakdown (#15 5.3, host builds).** R(U) = -lambda U with lambda taking k = 3, 5, 8 distinct values
!<  over 64 cells, GMRES(16) with an unreachable forcing: the Krylov space is invariant at j = k. At every iteration
!<  the new basis vector's norm by Pythagoras (the solver's, after the second pass when it reorthogonalises) is
!<  compared with the direct dot(v, v) (the stored v_{j+1} = v / ||v||_Pythagoras: its norm is their ratio); the
!<  largest relative difference before and at j = k, and whether either norm is 0 at j = k, are printed (the
!<  measurement behind #15 D4).
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use gideon, only : gideon_fd_d2_c2
implicit none
integer(I4P), parameter :: N = 64_I4P, NS = 5_I4P            !< Cells per direction, steps.
real(R_P),    parameter :: H = 1._R_P / (N + 1), DT = 25._R_P * H**2, PI = acos(-1._R_P)
integer(I4P), parameter :: PTS(4) = [8_I4P, 24_I4P, 40_I4P, 56_I4P] !< The reference's points.
real(R_P),    parameter :: REF(16) = [ &                     !< notes/heat-bdf2-reference.txt: U^5 at the points.
   1.03831056348826709e-01_R_P, 2.63987602414988531e-01_R_P, 3.04030846368294805e-01_R_P, 1.54370002121798550e-01_R_P, &
   2.22825150983913145e-01_R_P, 5.70357156975591306e-01_R_P, 6.59353395934069719e-01_R_P, 3.34283827531196898e-01_R_P, &
   2.01046804059149098e-01_R_P, 5.12456475167849201e-01_R_P, 5.92024268943831200e-01_R_P, 3.00928157569895549e-01_R_P, &
   8.70021393375994961e-02_R_P, 2.19004606346107966e-01_R_P, 2.51665377527607814e-01_R_P, 1.28706943296196114e-01_R_P]
real(R_P),    parameter :: REF_NORM = 2.25589212776394810e+01_R_P !< ||U^5||_2.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
#if !defined _R_P_IS_R4P
call heat(.false.)
call heat(.true.)
call heat_nordsieck
#if !defined DEV_OAC && !defined DEV_OMP
call cgs2_breakdown(3_I4P)
call cgs2_breakdown(5_I4P)
call cgs2_breakdown(8_I4P)
#endif
#else
print '(A)', '  skip  newton-krylov: the dense solve matched to 1e-8, beyond R4P'
#endif

if (failures > 0) error stop 'selah_test_newton_krylov: failed'
print '(A)', 'selah_test_newton_krylov: ok'

contains
   subroutine heat(prec)
   !< bdf-2, 5 steps, Newton–GMRES in stage 2: against the dense direct solve.
   logical, intent(in)     :: prec                          !< The Jacobi preconditioner.
   type(stepper)           :: st                            !< Stepper.
   type(newton_krylov)     :: nk                            !< Newton–GMRES.
   type(box)               :: bx                            !< Box.
   real(R_P), pointer      :: q(:,:,:,:,:) => null(), us(:,:,:,:,:), r(:,:,:,:,:), lev(:,:,:,:,:)
   real(R_P), allocatable  :: hq(:,:,:,:,:)                 !< Host copy.
   real(R_P)               :: gam, err, nrm, x, y
   integer(I4P)            :: istep, k, i, j, l, ierr, nkry, nred, nreo, nnew, nres
   character(16)           :: label

   label = merge('Jacobi          ', 'unpreconditioned', prec)
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, N, 1_I4P, 1_I4P, 1_I4P)   ! (1, 0:N+1, 0:N+1, 0:2, 1)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, N+1, N+1, 2_I4P, 1_I4P], lbounds=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], &
                  ierr=ierr)
   allocate(hq(1:1,0:N+1,0:N+1,0:2,1:1))
   hq = 0._R_P
   do j=1, N
      do i=1, N
         x = i * H ; y = j * H
         hq(1,i,j,1,1) = 16._R_P * x * (1._R_P - x) * y * (1._R_P - y) * exp(x - y) + &
                         sin(5._R_P * PI * x) * sin(3._R_P * PI * y) / 10._R_P
      enddo
   enddo
   call st%initialize('bdf-2', FORM_MULTISTEP, lb=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], ub=[1_I4P, N+1, N+1, 2_I4P, 1_I4P], &
                      iterations=2_I4P)
   call st%history_view(lev, 1_I4P)                          ! U^{-1} = u^0
   call dev_memcpy_to_device(dst=lev, src=hq)
   call st%resume_history(DT)
   call dev_memcpy_to_device(dst=q, src=hq)
   call nk%initialize(m=16_I4P, rtol=1.e-12_R_P, preconditioned=prec)
   nkry = 0 ; nred = 0 ; nreo = 0 ; nnew = 0 ; nres = 0
   do istep=1, NS
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, q)
         if (st%stage_state_is_q(k)) then
            r => st%rhs_register()
            call fill_ghosts(q)
            call residual(q, r)
         else                                                ! the implicit stage: Newton–GMRES from U^n
            us => st%stage_state()
            call selah_copy(bx, q, us)
            gam = DT * st%stage_gamma(k)
            call nk%start(gam, st%explicit_part(), st%stage_state(), st%rhs_register())
            do while (nk%request() /= NK_DONE)
               select case(nk%request())
               case(NK_RESIDUAL)
                  us => nk%state_view() ; r => nk%residual_view()
                  call fill_ghosts(us)
                  call residual(us, r)
               case(NK_REDUCE)                               ! one box, one rank: the sums are the totals
               case(NK_PRECONDITION)
                  us => nk%precondition_in() ; r => nk%precondition_out()
                  call jacobi(1._R_P / (1._R_P + 4._R_P * gam / H**2), us, r)
               endselect
               call nk%advance(bx)
            enddo
            nkry = nkry + nk%krylov ; nred = nred + nk%reductions ; nreo = nreo + nk%reorthogonalisations
            nnew = nnew + nk%newton ; nres = nres + nk%residuals
         endif
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
   enddo
   call dev_memcpy_from_device(dst=hq, src=q)
   err = 0._R_P ; l = 0
   do j=1, 4
      do i=1, 4
         l = l + 1
         err = max(err, abs(hq(1,PTS(i),PTS(j),1,1) - REF(l)))
      enddo
   enddo
   nrm = sqrt(sum(hq(1,1:N,1:N,1,1)**2))
   print '(A,ES10.2,A,ES10.2)', '        heat, bdf-2, dt = 100 dt_FE, '//label//': largest point error', err, &
         ', norm error', abs(nrm - REF_NORM)
   print '(A,I5,A,I4,A,I5,A,I4,A,I3,A)', '        ', nkry, ' Krylov iterations,', nnew, ' Newton steps,', nres, &
         ' residuals,', nred, ' reductions in the Krylov iterations (', nreo, ' reorthogonalisations)'
   call check(err <= 1.e-8_R_P .and. abs(nrm - REF_NORM) <= 1.e-8_R_P * REF_NORM, &
              'heat ('//trim(label)//'): the dense direct solve within 1e-8')
   if (.not. prec) then
      call check(nred == nkry + nreo .and. 10 * nreo <= nkry, &
                 'heat: one reduction per Krylov iteration (a second one at most once in 10, to reorthogonalise)')
   endif
   call nk%destroy
   call st%destroy
   call dev_free(q)
   endsubroutine heat

   subroutine heat_nordsieck
   !< The same 5 steps by the Nordsieck form's BDF of order 2 (its array from the history U^{-1} = u^0: z_1 = z_2 = 0),
   !< newton_krylov in its implicit stage: the same discrete solution as the stepper's bdf-2.
   type(nordsieck_stepper) :: nord                           !< Nordsieck form.
   type(newton_krylov)     :: nk                            !< Newton–GMRES.
   type(box)               :: bx                            !< Box.
   real(R_P), pointer      :: q(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null(), us(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P), allocatable  :: hq(:,:,:,:,:)                 !< Host copy.
   real(R_P)               :: err, nrm, x, y
   integer(I4P)            :: istep, k, i, j, l, ierr, nkry

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, N, 1_I4P, 1_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, N+1, N+1, 2_I4P, 1_I4P], lbounds=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], &
                  ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=[1_I4P, N+1, N+1, 2_I4P, 1_I4P], lbounds=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], &
                  init_value=0._R_P, ierr=ierr)
   allocate(hq(1:1,0:N+1,0:N+1,0:2,1:1))
   hq = 0._R_P
   do j=1, N
      do i=1, N
         x = i * H ; y = j * H
         hq(1,i,j,1,1) = 16._R_P * x * (1._R_P - x) * y * (1._R_P - y) * exp(x - y) + &
                         sin(5._R_P * PI * x) * sin(3._R_P * PI * y) / 10._R_P
      enddo
   enddo
   call dev_memcpy_to_device(dst=q, src=hq)
   call nord%initialize(NORDSIECK_BDF, lb=[1_I4P, 0_I4P, 0_I4P, 0_I4P, 1_I4P], ub=[1_I4P, N+1, N+1, 2_I4P, 1_I4P], qmax=2_I4P)
   call nord%start(bx, DT, hf, order=2_I4P)                    ! z_1 = 0, z_2 = 0: the history U^{-1} = U^0
   call nk%initialize(m=16_I4P, rtol=1.e-12_R_P)
   nkry = 0
   do istep=1, NS
      call nord%begin_step(bx, q)
      do k=1, nord%stages()
         call nord%begin_stage(k, bx)
         if (nord%stage_gamma(k) > 0._R_P) then                ! the implicit stage: Newton–GMRES from E + gamma R(y_p)
            call nk%start(DT * nord%stage_gamma(k), nord%explicit_part(), nord%stage_state(), nord%rhs_register())
            do while (nk%request() /= NK_DONE)
               if (nk%request() == NK_RESIDUAL) then
                  us => nk%state_view() ; r => nk%residual_view()
                  call fill_ghosts(us)
                  call residual(us, r)
               endif
               call nk%advance(bx)
            enddo
            nkry = nkry + nk%krylov
         else
            us => nord%stage_state() ; r => nord%rhs_register()
            call fill_ghosts(us)
            call residual(us, r)
         endif
         call nord%end_stage(k)
      enddo
      call nord%finish_step(bx, q)
   enddo
   call dev_memcpy_from_device(dst=hq, src=q)
   err = 0._R_P ; l = 0
   do j=1, 4
      do i=1, 4
         l = l + 1
         err = max(err, abs(hq(1,PTS(i),PTS(j),1,1) - REF(l)))
      enddo
   enddo
   nrm = sqrt(sum(hq(1,1:N,1:N,1,1)**2))
   print '(A,ES10.2,A,ES10.2,A,I5,A)', '        heat, Nordsieck BDF-2 + Newton-GMRES: largest point error', err, &
         ', norm error', abs(nrm - REF_NORM), ' (', nkry, ' Krylov iterations)'
   call check(err <= 1.e-8_R_P .and. abs(nrm - REF_NORM) <= 1.e-8_R_P * REF_NORM, &
              'heat, the Nordsieck form''s BDF-2: the dense direct solve within 1e-8')
   call nk%destroy ; call nord%destroy
   call dev_free(q) ; call dev_free(hf)
   endsubroutine heat_nordsieck

#if !defined DEV_OAC && !defined DEV_OMP
   subroutine cgs2_breakdown(k)
   !< The CGS2 norm near breakdown (#15 5.3): k distinct rates, the norms by Pythagoras and by the direct dot printed.
   integer(I4P), intent(in) :: k
   integer(I4P), parameter  :: NCL = 64_I4P
   type(newton_krylov)      :: nk
   type(box)                :: bx
   real(R_P), pointer       :: e(:,:,:,:,:)=>null(), y(:,:,:,:,:)=>null(), r(:,:,:,:,:)=>null(), us(:,:,:,:,:), rr(:,:,:,:,:)
   real(R_P)                :: lam(NCL), ratio, dpre, dk, direct
   integer(I4P)             :: c, j, jlast, ierr, nreo
   logical                  :: zero_p

   do c=1, NCL
      lam(c) = real(1_I4P + mod(c - 1_I4P, k), R_P)
   enddo
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NCL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=e, ubounds=[1_I4P, NCL, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  init_value=0._R_P, ierr=ierr)
   call dev_alloc(fptr_dev=y, ubounds=[1_I4P, NCL, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  init_value=1._R_P, ierr=ierr)
   call dev_alloc(fptr_dev=r, ubounds=[1_I4P, NCL, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  init_value=0._R_P, ierr=ierr)
   do c=1, NCL ! a start the operator mixes: y = 1 + c/64, r = -lambda y
      y(1,c,1,1,1) = 1._R_P + real(c, R_P) / NCL ; r(1,c,1,1,1) = -lam(c) * y(1,c,1,1,1)
   enddo
   call nk%initialize(m=16_I4P, rtol=1.e-30_R_P, forcing=1.e-30_R_P, max_newton=huge(1_I4P))
   call nk%start(1._R_P, e, y, r)
   jlast = 0_I4P ; dpre = 0._R_P ; dk = 0._R_P ; zero_p = .false. ; nreo = 0_I4P
   do while (nk%request() /= NK_DONE .and. nk%krylov < 16_I4P)
      if (nk%request() == NK_RESIDUAL) then
         us => nk%state_view() ; rr => nk%residual_view()
         do c=1, NCL
            rr(1,c,1,1,1) = -lam(c) * us(1,c,1,1,1)
         enddo
      endif
      call nk%advance(bx)
      if (nk%krylov > jlast) then ! an iteration ended: v_{j+1} = v / h_{j+1,j} (or v itself when h = 0)
         jlast = nk%krylov ; j = jlast
         direct = sqrt(sum(nk%regs(1,1:NCL,1,1,1,j + 1)**2))
         if (direct > 0._R_P .and. j <= k) then
            ratio = abs(direct - 1._R_P) ! ||v|| / h - 1: the relative difference of the two norms (h > 0)
            if (j < k) dpre = max(dpre, ratio)
            if (j == k) dk = ratio
         endif
         if (j == k) zero_p = direct == 0._R_P
      endif
   enddo
   nreo = nk%reorthogonalisations
   print '(A,I0,A,ES10.2,A,ES10.2,A,L1,A,I0)', '        CGS2, k = ', k, ': |direct/Pythagoras - 1| before j = k ', &
         dpre, ', at j = k ', dk, '; a zero norm at j = k ', zero_p, '; second passes ', nreo
   call check(jlast >= k, 'CGS2 near breakdown, k = '//achar(48 + k)//': measured through j = k (#15 5.3)')
   call dev_free(e) ; call dev_free(y) ; call dev_free(r)
   endsubroutine cgs2_breakdown
#endif

   subroutine fill_ghosts(u)
   !< u = 0 on the boundary: the ghost cells around the plane k = 1.
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:) !< State.
   integer(I4P)             :: i                 !< Counter.

   !$acc parallel loop independent DEVICEVAR(u)
   !$omp OMPLOOP DEVICEPTR(u)
   do i=0, N + 1
      u(1,i,0,1,1) = 0._R_P ; u(1,i,N+1,1,1) = 0._R_P
      u(1,0,i,1,1) = 0._R_P ; u(1,N+1,i,1,1) = 0._R_P
   enddo
   endsubroutine fill_ghosts

   subroutine residual(u, r)
   !< R = u_xx + u_yy + 1, the second derivatives GIDEON's.
   real(R_P), intent(in)    :: u(1:,0:,0:,0:,1:) !< State.
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:) !< Residual.
   real(R_P)                :: w(-1:1), dxx, dyy !< Window, derivatives.
   integer(I4P)             :: i, j              !< Counters.

   !$acc parallel loop independent collapse(2) DEVICEVAR(u, r) private(w, dxx, dyy)
   !$omp OMPLOOP collapse(2) DEVICEPTR(u, r) private(w, dxx, dyy)
   do j=1, N
      do i=1, N
         w = [u(1,i-1,j,1,1), u(1,i,j,1,1), u(1,i+1,j,1,1)] ; call gideon_fd_d2_c2(w, H, dxx)
         w = [u(1,i,j-1,1,1), u(1,i,j,1,1), u(1,i,j+1,1,1)] ; call gideon_fd_d2_c2(w, H, dyy)
         r(1,i,j,1,1) = dxx + dyy + 1._R_P
      enddo
   enddo
   endsubroutine residual

   subroutine jacobi(c, v, z)
   !< z = c v: the inverse diagonal of I - gamma A, a constant here.
   real(R_P), intent(in)    :: c                 !< 1 / (1 + 4 gamma / h^2).
   real(R_P), intent(in)    :: v(1:,0:,0:,0:,1:) !< Argument.
   real(R_P), intent(inout) :: z(1:,0:,0:,0:,1:) !< Result.
   integer(I4P)             :: i, j              !< Counters.

   !$acc parallel loop independent collapse(2) DEVICEVAR(v, z)
   !$omp OMPLOOP collapse(2) DEVICEPTR(v, z)
   do j=1, N
      do i=1, N
         z(1,i,j,1,1) = c * v(1,i,j,1,1)
      enddo
   enddo
   endsubroutine jacobi
endprogram selah_test_newton_krylov
