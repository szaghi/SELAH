!< SELAH verification: the Runge-Kutta-Chebyshev schemes on diffusion (#14 3.4), on the host or the device.

#include "fundal.H"
program selah_vv_rkc
!< SELAH verification: the Runge-Kutta-Chebyshev schemes on diffusion (#14 3.4), on the host or the device.
!<
!< The heat equation, its Laplacian GIDEON's centred second derivative (gideon_fd_d2_c2), u = 0 on the boundary (the
!< ghost cells), stepped in FORM_RKC:
!<+ **Observed orders.** u_t = u_xx + 2 on (0, 1), 63 cells, from x (1 - x) + sin(pi x) / 2 + sin(3 pi x) / 4 to
!<  t = 0.05: the exact solution of the semi-discrete system is x (1 - x) plus the two modes decaying at their discrete
!<  eigenvalues. rkc1-<s> and rkc2-<s> for s = 4, 8, 16, six step counts doubling from the first stable one: the last
!<  halving whose finer error is above the floor (1e-12; R4P 1e-4, and the error still falling) within 0.1 of the
!<  order (R4P 0.4; none when no halving qualifies, rkc2-4 and rkc2-8 in R4P, whose errors meet its rounding).
!<+ **The stability limit.** u_t = u_xx + u_yy + u_zz on the unit cube, 16^3 cells, from the highest mode (amplitude
!<  1e-3), whose eigenvalue lambda_max = 12/h^2 sin^2(16 pi h / 2) is the spectral radius: the largest dt keeping the
!<  mode below twice its amplitude over 100 steps, bisected (14 halvings of [0.9, 1.1] beta(s)/lambda_max), within 1 %
!<  of beta(s)/lambda_max for s = 2, 5, 9, 16 of both kinds.
!<+ **Cost at equal accuracy** (recorded, no bound). The 1-D problem on 255 cells to t = 0.01: rkc2 with s from
!<  rkc_stages at the fewest steps meeting an error of 1e-5 (R4P 1e-3), against lsrk-144 at 0.99 of its stable step:
!<  residual evaluations and host time.
!< Report mode (SELAH_VV_DIR): rkc-orders.dat, rkc-stability.dat, rkc-cost.dat.
use penf, only : I4P, I8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use selah_vv_cases, only : vv_report, vv_open
use gideon, only : gideon_fd_d2_c2      ! the space operator: GIDEON's centred second derivative
implicit none
real(R_P), parameter :: PI = acos(-1._R_P)
integer(I4P), parameter :: SS(3) = [4_I4P, 8_I4P, 16_I4P]          !< Stages of the order study.
integer(I4P), parameter :: SB(4) = [2_I4P, 5_I4P, 9_I4P, 16_I4P]   !< Stages of the stability study.
real(R_P) :: floor_e, slack
integer   :: uo, us, uc
integer(I4P) :: kind, i

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
floor_e = merge(1.e-12_R_P, 1.e-4_R_P, R_P == R8P)
slack = merge(0.1_R_P, 0.4_R_P, R_P == R8P)
uo = -1 ; us = -1 ; uc = -1
if (vv_report()) then
   call vv_open('rkc-orders.dat', uo, 'scheme order stages then (steps error) x 6, u_t = u_xx + 2 on 63 cells to t = 0.05')
   call vv_open('rkc-stability.dat', us, 'scheme stages beta lambda_max dt_bisected ratio(dt_bisected lambda_max/beta)')
   call vv_open('rkc-cost.dat', uc, 'scheme steps residuals error seconds, 255 cells to t = 0.01')
endif
do kind=1, 2
   do i=1, size(SS)
      call orders(rkc_name(kind, SS(i)))
   enddo
enddo
do kind=1, 2
   do i=1, size(SB)
      call limit(rkc_name(kind, SB(i)))
   enddo
enddo
call cost
if (vv_report()) then
   close(uo) ; close(us) ; close(uc)
endif

if (failures > 0) error stop 'selah_vv_rkc: failed'
print '(A)', 'selah_vv_rkc: ok'

contains
   subroutine orders(name)
   !< Six step counts doubling from the first stable one; the observed order of the last halving above the floor.
   character(*), intent(in) :: name
   integer(I4P), parameter  :: M = 63
   real(R_P),    parameter  :: TEND = 0.05_R_P
   type(stepper)            :: st
   type(rkc_form)           :: f
   real(R_P), pointer       :: u(:)=>null()
   real(R_P)                :: h, rho, hu(0:M+1), he(0:M+1), err(6), p
   integer(I4P)             :: n(6), k, j, ierr, last

   f = rkc(name)
   h = 1._R_P / real(M + 1, R_P) ; rho = 4._R_P / (h * h)
   j = ceiling(1.05_R_P * TEND * rho / f%beta)              ! the first stable step count, then doubling
   do k=1, 6
      n(k) = j
      j = 2_I4P * j
   enddo
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   do k=1, 6
      call exact1(M, 0._R_P, hu)
      call dev_memcpy_to_device(dst=u, src=hu)
      call st%initialize(name, FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false.)
      do j=1, n(k)
         call step1(st, M, TEND / real(n(k), R_P), u)
      enddo
      call st%destroy
      call dev_memcpy_from_device(dst=hu, src=u)
      call exact1(M, TEND, he)
      err(k) = maxval(abs(hu(1:M) - he(1:M)))
   enddo
   last = 0
   do k=1, 5 ! R4P: a halving whose error still falls (its rounding grows with the steps: nvfortran's past 1e-4)
      if (err(k+1) > floor_e .and. (R_P == R8P .or. err(k+1) < err(k))) last = k
   enddo
   p = 0._R_P
   if (last > 0) p = log(err(last) / err(last+1)) / log(2._R_P)
   print '(A,A10,6ES10.2,A,F6.3)', '  ', name, err, '  order', p
   if (last == 0 .and. R_P /= R8P) return ! R4P: every error below its floor (rkc2's at 4 and 8 stages)
   call check(last > 0 .and. abs(p - real(f%kind, R_P)) <= slack, &
              name//': observed order within the slack of its order (the last halving above the floor)')
   if (vv_report()) write(uo, '(A,2I4,6(I8,ES14.6))') name, f%kind, f%stages, (n(k), err(k), k=1, 6)
   call dev_free(u)
   endsubroutine orders

   subroutine limit(name)
   !< The largest stable dt on the 3-D heat equation, bisected, against beta(s) / lambda_max.
   character(*), intent(in) :: name
   integer(I4P), parameter  :: N = 16
   type(stepper)            :: st
   type(rkc_form)           :: f
   real(R_P), pointer       :: u(:,:,:)=>null()
   real(R_P)                :: h, lmax, lo, hi, mid, h0(0:N+1,0:N+1,0:N+1), hu(0:N+1,0:N+1,0:N+1), ratio
   integer(I4P)             :: it, j, ierr, a, b, c

   f = rkc(name)
   h = 1._R_P / real(N + 1, R_P)
   lmax = 12._R_P / (h * h) * sin(real(N, R_P) * PI * h / 2._R_P)**2
   h0 = 0._R_P
   do c=1, N
      do b=1, N
         do a=1, N
            h0(a,b,c) = 1.e-3_R_P * sin(real(N * a, R_P) * PI * h) * sin(real(N * b, R_P) * PI * h) * &
                        sin(real(N * c, R_P) * PI * h)
         enddo
      enddo
   enddo
   call dev_alloc(fptr_dev=u, ubounds=[N+1,N+1,N+1], lbounds=[0_I4P,0_I4P,0_I4P], ierr=ierr)
   lo = 0.9_R_P ; hi = 1.1_R_P
   do it=1, 14
      mid = 0.5_R_P * (lo + hi)
      call dev_memcpy_to_device(dst=u, src=h0)
      call st%initialize(name, FORM_RKC, lb=[0_I4P,0_I4P,0_I4P], ub=[N+1,N+1,N+1], components=.false.)
      do j=1, 100
         call step3(st, N, h, mid * f%beta / lmax, u)
      enddo
      call st%destroy
      call dev_memcpy_from_device(dst=hu, src=u)
      if (all(abs(hu) <= 2._R_P * maxval(abs(h0)))) then ! false for a NaN too (R4P overflows within 100 steps)
         lo = mid
      else
         hi = mid
      endif
   enddo
   ratio = lo
   print '(A,A10,A,F10.4,A,F9.6)', '  ', name, ': beta', f%beta, ', bisected dt lambda_max / beta', ratio
   call check(abs(ratio - 1._R_P) <= 0.01_R_P, name//': the largest stable dt within 1 % of beta(s) / lambda_max')
   if (vv_report()) write(us, '(A,I4,4ES16.8)') name, f%stages, f%beta, lmax, lo * f%beta / lmax, ratio
   call dev_free(u)
   endsubroutine limit

   subroutine cost
   !< rkc2 (s from rkc_stages) at the fewest steps meeting the error target, against lsrk-144 at its stable step.
   integer(I4P), parameter  :: M = 255
   real(R_P),    parameter  :: TEND = 0.01_R_P
   type(stepper)            :: st
   real(R_P), pointer       :: u(:)=>null()
   real(R_P)                :: h, rho, hu(0:M+1), he(0:M+1), err, target, dt, t0, t1, beta144
   integer(I4P)             :: nsteps, s, j, ierr, nres

   h = 1._R_P / real(M + 1, R_P) ; rho = 4._R_P / (h * h)
   target = merge(1.e-5_R_P, 1.e-3_R_P, R_P == R8P)
   call dev_alloc(fptr_dev=u, ubounds=[M+1], lbounds=[0_I4P], ierr=ierr)
   call exact1(M, TEND, he)
   nsteps = 1
   do
      dt = TEND / real(nsteps, R_P)
      s = rkc_stages(2_I4P, rho * dt, safety=1.05_R_P)
      if (s > 0) then
         call exact1(M, 0._R_P, hu) ; call dev_memcpy_to_device(dst=u, src=hu)
         call st%initialize(rkc_name(2_I4P, s), FORM_RKC, lb=[0_I4P], ub=[M+1], components=.false.)
         call cpu_time(t0)
         do j=1, nsteps
            call step1(st, M, dt, u)
         enddo
         call cpu_time(t1)
         call st%destroy
         call dev_memcpy_from_device(dst=hu, src=u)
         err = maxval(abs(hu(1:M) - he(1:M)))
         if (err <= target) exit
      endif
      nsteps = 2_I4P * nsteps
   enddo
   nres = nsteps * s
   print '(A,I0,A,I0,A,I0,A,ES9.2,A,ES9.2,A)', '  rkc2-', s, ': ', nsteps, ' steps, ', nres, ' residuals, error ', err, &
         ', ', t1 - t0, ' s'
   if (vv_report()) write(uc, '(A,2I8,2ES14.6)') rkc_name(2_I4P, s), nsteps, nres, err, t1 - t0
   beta144 = real_axis_bound(butcher(SCHEME_LSRK_144))
   nsteps = ceiling(TEND * rho / (0.99_R_P * beta144))
   dt = TEND / real(nsteps, R_P)
   call exact1(M, 0._R_P, hu) ; call dev_memcpy_to_device(dst=u, src=hu)
   call st%initialize(SCHEME_LSRK_144, FORM_WILLIAMSON_2N, lb=[0_I4P], ub=[M+1], components=.false.)
   call cpu_time(t0)
   do j=1, nsteps
      call step1(st, M, dt, u)
   enddo
   call cpu_time(t1)
   call st%destroy
   call dev_memcpy_from_device(dst=hu, src=u)
   err = maxval(abs(hu(1:M) - he(1:M)))
   print '(A,I0,A,I0,A,ES9.2,A,ES9.2,A)', '  lsrk-144: ', nsteps, ' steps, ', 14 * nsteps, ' residuals, error ', err, &
         ', ', t1 - t0, ' s'
   call check(err <= target, 'lsrk-144 at its stable step meets the error target (its step is stability-bound)')
   if (vv_report()) write(uc, '(A,2I8,2ES14.6)') SCHEME_LSRK_144, nsteps, 14 * nsteps, err, t1 - t0
   call dev_free(u)
   endsubroutine cost

   subroutine exact1(m, t, v)
   !< x (1 - x) + sin(pi x) e^{l_1 t} / 2 + sin(3 pi x) e^{l_3 t} / 4, l_k = -4/h^2 sin^2(k pi h / 2): the semi-discrete
   !< system's solution (central differences are exact on x (1 - x)); 0 in the ghost cells.
   integer(I4P), intent(in)  :: m
   real(R_P),    intent(in)  :: t
   real(R_P),    intent(out) :: v(0:)
   real(R_P)                 :: h, x, l1, l3
   integer(I4P)              :: j

   h = 1._R_P / real(m + 1, R_P)
   l1 = -4._R_P / (h * h) * sin(PI * h / 2._R_P)**2 ; l3 = -4._R_P / (h * h) * sin(3._R_P * PI * h / 2._R_P)**2
   v = 0._R_P
   do j=1, m
      x = real(j, R_P) * h
      v(j) = x * (1._R_P - x) + 0.5_R_P * sin(PI * x) * exp(l1 * t) + 0.25_R_P * sin(3._R_P * PI * x) * exp(l3 * t)
   enddo
   endsubroutine exact1

   subroutine step1(st, m, dt, u)
   !< One step of u_t = u_xx + 2 on m cells.
   type(stepper),      intent(inout) :: st
   integer(I4P),       intent(in)    :: m
   real(R_P),          intent(in)    :: dt
   real(R_P), pointer, intent(inout) :: u(:)
   type(box)                         :: bx
   real(R_P), pointer                :: us(:), r(:)
   integer(I4P)                      :: k

   bx = box_interior(lb=[0_I4P], ub=[m+1], ngc=1_I4P, components=.false.)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      call heat1(m, us, r)
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%finish_step(bx, dt, u)
   endsubroutine step1

   subroutine heat1(m, us, r)
   !< r = u_xx + 2 (GIDEON), u = 0 in the ghost cells.
   integer(I4P), intent(in)    :: m
   real(R_P),    intent(in)    :: us(0:)
   real(R_P),    intent(inout) :: r(0:)
   real(R_P)                   :: w(3), d, h
   integer(I4P)                :: j

   h = 1._R_P / real(m + 1, R_P)
   !$acc parallel loop independent DEVICEVAR(us, r) private(w, d)
   !$omp OMPLOOP DEVICEPTR(us, r) private(w, d)
   do j=1, m
      w(1) = us(j-1) ; w(2) = us(j) ; w(3) = us(j+1) ; call gideon_fd_d2_c2(w, h, d)
      r(j) = d + 2._R_P
   enddo
   endsubroutine heat1

   subroutine step3(st, n, h, dt, u)
   !< One step of u_t = u_xx + u_yy + u_zz on n^3 cells.
   type(stepper),      intent(inout) :: st
   integer(I4P),       intent(in)    :: n
   real(R_P),          intent(in)    :: h, dt
   real(R_P), pointer, intent(inout) :: u(:,:,:)
   type(box)                         :: bx
   real(R_P), pointer                :: us(:,:,:), r(:,:,:)
   integer(I4P)                      :: k

   bx = box_interior(lb=[0_I4P,0_I4P,0_I4P], ub=[n+1,n+1,n+1], ngc=1_I4P, components=.false.)
   call st%begin_step(bx, u)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, u)
      if (st%stage_state_is_q(k)) then
         us => u
      else
         call st%stage_state_view(us)
      endif
      call st%rhs_register_view(r)
      call heat3(n, h, us, r)
      call st%end_stage(k, bx, dt, u)
   enddo
   call st%finish_step(bx, dt, u)
   endsubroutine step3

   subroutine heat3(n, h, us, r)
   !< r = u_xx + u_yy + u_zz (GIDEON), u = 0 in the ghost cells. The windows are filled element by element: nvfortran
   !< 26.9's multicore OpenACC loses w(1) of an array constructor into a private array (B4, compiler-bug tracker #1).
   integer(I4P), intent(in)    :: n
   real(R_P),    intent(in)    :: h
   real(R_P),    intent(in)    :: us(0:,0:,0:)
   real(R_P),    intent(inout) :: r(0:,0:,0:)
   real(R_P)                   :: w(3), dx, dy, dz
   integer(I4P)                :: a, b, c

   !$acc parallel loop independent collapse(3) DEVICEVAR(us, r) private(w, dx, dy, dz)
   !$omp OMPLOOP collapse(3) DEVICEPTR(us, r) private(w, dx, dy, dz)
   do c=1, n
      do b=1, n
         do a=1, n
            w(1) = us(a-1,b,c) ; w(2) = us(a,b,c) ; w(3) = us(a+1,b,c) ; call gideon_fd_d2_c2(w, h, dx)
            w(1) = us(a,b-1,c) ; w(2) = us(a,b,c) ; w(3) = us(a,b+1,c) ; call gideon_fd_d2_c2(w, h, dy)
            w(1) = us(a,b,c-1) ; w(2) = us(a,b,c) ; w(3) = us(a,b,c+1) ; call gideon_fd_d2_c2(w, h, dz)
            r(a,b,c) = dx + dy + dz
         enddo
      enddo
   enddo
   endsubroutine heat3
endprogram selah_vv_rkc
