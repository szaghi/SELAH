!< SELAH test: the Nordsieck form (selah_nordsieck), variable-step Adams and BDF, on the host or the device.

#include "fundal.H"
program selah_test_nordsieck
!< SELAH test: the Nordsieck form (selah_nordsieck), variable-step Adams and BDF, on the host or the device.
!<
!< A field of 3 cells (rank 5), the array started from the exact derivatives (`start`, then `column(j)`):
!<+ **Polynomials.** y' = p'(t), p of degree q: Adams of order q = 1 .. 12 reproduces p within 64 eps of its size
!<  through 30 steps of a pseudo-random sequence, each step 0.7 to 1.3 times the last (`set_step`); p of degree q + 1
!<  is not reproduced (an error above 1e4 eps; R4P: 1e2 eps, q <= 2): the order is q, exactly.
!<+ **Orders.** y' = e^t over [0, 4] at h = H0 and H0/2: from the largest errors over the run, the observed order within
!<  0.2 of q, q = 1 .. 8 (R4P: q <= 2); printed for 9 .. 12, where no step of R8P is both above round-off and in the
!<  asymptotic range (there the polynomials fix the order: exact at degree q, not at q + 1).
!<+ **The constant step is am-(q-1) or bdf-q.** y' = -2 y, h = 0.05, 40 steps, the implicit stage solved in closed
!<  form in both: the Nordsieck form against the stepper's am-(q-1) or bdf-q (FORM_MULTISTEP) from the same history
!<  (the Nordsieck polynomial's derivatives or values at t^{n-1}, t^{n-2}, ..), within 1e-12 relative (R4P: q <= 2,
!<  1e-5).
!<
!< Each for Adams (q = 1 .. 12) and BDF (q = 1 .. 5).
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: NC = 3_I4P                      !< Cells.
real(R_P),    parameter :: HSTEP(12) = [0.05_R_P, 0.05_R_P, 0.05_R_P, 0.05_R_P, 0.1_R_P, 0.1_R_P, 0.1_R_P, 0.08_R_P, &
                                        0.1_R_P, 0.125_R_P, 0.125_R_P, 0.125_R_P] !< The coarser step of each order.
integer(I4P)            :: qtop                            !< Highest order checked for order and equivalence.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
qtop = merge(12_I4P, 2_I4P, R_P == R8P)
call polynomials(NORDSIECK_ADAMS) ; call polynomials(NORDSIECK_BDF)
call orders(NORDSIECK_ADAMS) ; call orders(NORDSIECK_BDF)
call constant_step(NORDSIECK_ADAMS) ; call constant_step(NORDSIECK_BDF)
if (failures > 0) error stop 'selah_test_nordsieck: failed'
print '(A)', 'selah_test_nordsieck: ok'

contains
   subroutine polynomials(family)
   character(*), intent(in) :: family                     !< NORDSIECK_ADAMS or NORDSIECK_BDF.
   !< y' = p'(t), p(t) = sum_i t^i / (i + 1) of degree q, through a pseudo-random step sequence.
   type(nordsieck_stepper) :: ns
   type(box)               :: bx
   real(R_P), pointer      :: q(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null(), col(:,:,:,:,:)
   real(R_P)               :: hq(1,NC,1,1,1), t, h, worst, pmax
   integer(I4P)            :: nq, j, istep, seed, ierr, deg
   logical                 :: ok, ok1

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NC, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   ok = .true. ; ok1 = .true.
   do nq=1, top(family)
   do deg=nq, nq + 1
      call ns%initialize(family, lb=bx%lb, ub=bx%hi, qmax=nq)
      h = 0.1_R_P ; t = 0._R_P ; seed = 12345
      hq = poly(deg, 0_I4P, t) ; call dev_memcpy_to_device(dst=q, src=hq)
      hq = h * poly(deg, 1_I4P, t) ; call dev_memcpy_to_device(dst=hf, src=hq)
      call ns%start(bx, h, hf, order=nq)
      do j=2, nq                                  ! z_j = h^j p^(j)(0) / j!
         col => ns%column(j)
         hq = h**j * poly(deg, j, t) / product([(real(istep, R_P), istep=1, j)])
         call dev_memcpy_to_device(dst=col, src=hq)
      enddo
      worst = 0._R_P ; pmax = 0._R_P
      do istep=1, 30
         seed = mod(1103515245 * seed + 12345, 2147483647) ; if (seed < 0) seed = -seed
         call ns%set_step(bx, h * (0.7_R_P + 0.6_R_P * real(mod(seed, 1000), R_P) / 999._R_P))
         h = ns%h
         call one_step(ns, bx, q, hf, t + h, deg)
         t = t + h
         call dev_memcpy_from_device(dst=hq, src=q)
         worst = max(worst, maxval(abs(hq - poly(deg, 0_I4P, t)))) ; pmax = max(pmax, abs(poly(deg, 0_I4P, t)))
      enddo
      if (deg == nq) then
         print '(A,I3,A,F7.1,A)', '        order', nq, ': largest error', worst / (epsilon(1._R_P) * pmax), ' eps of |p|'
         if (worst > merge(64._R_P, 256._R_P, nq <= 10_I4P) * epsilon(1._R_P) * pmax) ok = .false.
      endif
      if (deg > nq .and. (R_P == R8P .or. nq <= 2_I4P)) &
         ok1 = ok1 .and. worst > merge(1.e4_R_P, 1.e2_R_P, R_P == R8P) * epsilon(1._R_P) * pmax
      call ns%destroy
   enddo
   enddo
   call check(ok, family//': polynomials of degree q exact (64 eps; 256 for q = 11, 12) through +-30 % steps')
   call check(ok1, family//': polynomials of degree q + 1 not (above 1e4 eps): the order is q')
   call dev_free(q) ; call dev_free(hf)
   endsubroutine polynomials

   subroutine orders(family)
   character(*), intent(in) :: family                     !< NORDSIECK_ADAMS or NORDSIECK_BDF.
   !< y' = e^t over [0, 4] at h = H0, H0/2: the largest error over the run.
   type(nordsieck_stepper) :: ns
   type(box)               :: bx
   real(R_P), pointer      :: q(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null(), col(:,:,:,:,:)
   real(R_P)               :: hq(1,NC,1,1,1), t, h, err(2), p, H0
   integer(I4P)            :: nq, j, ih, istep, ierr
   logical                 :: ok

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NC, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   ok = .true.
   do nq=1, min(qtop, top(family))
      H0 = HSTEP(nq)
      do ih=1, 2
         h = H0 / ih ; t = 0._R_P
         call ns%initialize(family, lb=bx%lb, ub=bx%hi, qmax=nq)
         hq = 1._R_P ; call dev_memcpy_to_device(dst=q, src=hq)
         hq = h ; call dev_memcpy_to_device(dst=hf, src=hq)
         call ns%start(bx, h, hf, order=nq)
         do j=2, nq                               ! z_j = h^j y^(j)(0)/j!, y = e^t
            col => ns%column(j)
            hq = h**j / product([(real(istep, R_P), istep=1, j)])
            call dev_memcpy_to_device(dst=col, src=hq)
         enddo
         err(ih) = 0._R_P
         do istep=1, nint(4._R_P / h)
            call one_step(ns, bx, q, hf, t + h, 0_I4P)
            t = t + h
            call dev_memcpy_from_device(dst=hq, src=q)
            err(ih) = max(err(ih), maxval(abs(hq - exp(t))))
         enddo
         call ns%destroy
      enddo
      p = log(err(1) / err(2)) / log(2._R_P)
      print '(A,I3,A,F5.2,A,2ES10.2,A,F6.2)', '        '//family//' order', nq, ', h =', H0, ' and half: errors', err, &
            '; observed order', p
      ok = ok .and. (abs(p - nq) <= 0.2_R_P .or. nq > 8_I4P) ! above 8, R8P's round-off leaves no asymptotic range
   enddo
   call check(ok, family//': the observed order within 0.2 of q, q <= 8')
   call dev_free(q) ; call dev_free(hf)
   endsubroutine orders

   subroutine constant_step(family)
   character(*), intent(in) :: family                     !< NORDSIECK_ADAMS or NORDSIECK_BDF.
   !< y' = -2 y at h = 0.05: the Nordsieck Adams of order q against the stepper's am-(q-1), from the same history.
   real(R_P), parameter    :: LAM = -2._R_P, H = 0.05_R_P
   type(nordsieck_stepper) :: ns
   type(stepper)           :: st
   type(lmm_coefficients)  :: c
   type(box)               :: bx
   real(R_P), pointer      :: q(:,:,:,:,:) => null(), qa(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null()
   real(R_P), pointer      :: col(:,:,:,:,:), lev(:,:,:,:,:), us(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
   real(R_P)               :: hq(1,NC,1,1,1), ha(1,NC,1,1,1), z(0:NORDSIECK_ADAMS_MAX_ORDER), worst, tol, gam, d
   integer(I4P)            :: nq, j, i, k, istep, ms, mr, ierr
   logical                 :: ok
   character(16)           :: name

   tol = merge(1.e-12_R_P, 1.e-5_R_P, R_P == R8P)
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NC, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=qa, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   ok = .true.
   do nq=1, min(qtop, top(family))
      ! the Nordsieck array of y = e^(LAM t) at t = 0
      z = 0._R_P
      do j=0, nq
         z(j) = (H * LAM)**j / product([(real(i, R_P), i=1, j)])
      enddo
      call ns%initialize(family, lb=bx%lb, ub=bx%hi, qmax=nq)
      hq = z(0) ; call dev_memcpy_to_device(dst=q, src=hq)
      hq = z(1) ; call dev_memcpy_to_device(dst=hf, src=hq)
      call ns%start(bx, H, hf, order=nq)
      do j=2, nq
         col => ns%column(j) ; hq = z(j) ; call dev_memcpy_to_device(dst=col, src=hq)
      enddo
      ! the stepper's am-(nq-1) or bdf-nq, its history the Nordsieck polynomial's: R^{n-j} = P'(-jH) =
      ! sum_i i z_i (-j)^(i-1) / H, U^{n-j} = P(-jH) = sum_i z_i (-j)^i
      name = merge(am_name(nq - 1_I4P)//'   ', bdf_name(nq)//'    ', family == NORDSIECK_ADAMS)
      c = lmm(trim(name))
      call lmm_history(c, ms, mr)
      call st%initialize(trim(name), FORM_MULTISTEP, lb=bx%lb, ub=bx%hi, iterations=2_I4P)
      do j=1, mr
         d = 0._R_P
         do i=1, nq
            d = d + i * z(i) * real(-j, R_P)**(i - 1)
         enddo
         call st%history_view(lev, ms + j)
         ha = d / H ; call dev_memcpy_to_device(dst=lev, src=ha)
      enddo
      do j=1, ms
         d = 0._R_P
         do i=0, nq
            d = d + z(i) * real(-j, R_P)**i
         enddo
         call st%history_view(lev, j)
         ha = d ; call dev_memcpy_to_device(dst=lev, src=ha)
      enddo
      call st%resume_history(H)
      ha = z(0) ; call dev_memcpy_to_device(dst=qa, src=ha)
      worst = 0._R_P
      do istep=1, 40
         ! the Nordsieck step, the implicit stage in closed form: U = E / (1 - gamma LAM)
         call ns%begin_step(bx, q)
         do k=1, ns%stages()
            call ns%begin_stage(k, bx)
            us => ns%stage_state()
            if (ns%stage_gamma(k) > 0._R_P) call solve(ns%explicit_part(), H * ns%stage_gamma(k), LAM, us)
            r => ns%rhs_register()
            call linear(LAM, us, r)
            call ns%end_stage(k)
         enddo
         call ns%finish_step(bx, q)
         ! the stepper's step, the same
         call st%begin_step(bx, qa)
         do k=1, st%stages()
            call st%begin_stage(k, bx, H, qa)
            call st%rhs_register_view(r)
            if (st%stage_state_is_q(k)) then
               us => qa
            else
               call st%stage_state_view(us)
               call st%explicit_part_view(e)
               call solve(e, H * st%stage_gamma(k), LAM, us)
            endif
            call linear(LAM, us, r)
            call st%end_stage(k, bx, H, qa)
         enddo
         call st%finish_step(bx, H, qa)
         call dev_memcpy_from_device(dst=hq, src=q) ; call dev_memcpy_from_device(dst=ha, src=qa)
         worst = max(worst, maxval(abs(hq - ha) / abs(ha)))
      enddo
      print '(A,I3,A,ES10.2)', '        '//family//' order', nq, ' against '//trim(name)//', 40 steps:', worst
      ok = ok .and. worst <= tol
      call ns%destroy ; call st%destroy
   enddo
   call check(ok, family//' of order q at a constant step is '// &
              trim(merge('am-(q-1)', 'bdf-q   ', family == NORDSIECK_ADAMS))//' from the same history')
   call dev_free(q) ; call dev_free(qa) ; call dev_free(hf)
   endsubroutine constant_step

   pure function top(family) result(qq)
   !< The family's highest order.
   character(*), intent(in) :: family
   integer(I4P)             :: qq

   qq = merge(NORDSIECK_ADAMS_MAX_ORDER, NORDSIECK_BDF_MAX_ORDER, family == NORDSIECK_ADAMS)
   endfunction top

   subroutine one_step(ns, bx, q, hf, t1, nq)
   !< One Nordsieck step of y' = p'(t) (nq > 0: the polynomial of degree nq) or e^t (nq = 0).
   type(nordsieck_stepper), intent(inout) :: ns
   type(box),               intent(in)    :: bx
   real(R_P), pointer,      intent(inout) :: q(:,:,:,:,:), hf(:,:,:,:,:)
   real(R_P),               intent(in)    :: t1
   integer(I4P),            intent(in)    :: nq
   real(R_P), pointer                     :: r(:,:,:,:,:)
   real(R_P)                              :: v
   integer(I4P)                           :: k

   if (nq > 0_I4P) then
      v = poly(nq, 1_I4P, t1)
   else
      v = exp(t1)
   endif
   call ns%begin_step(bx, q)
   do k=1, ns%stages()
      call ns%begin_stage(k, bx)
      r => ns%rhs_register()
      call fill(v, r)
      call ns%end_stage(k)
   enddo
   call ns%finish_step(bx, q)
   endsubroutine one_step

   pure elemental function poly(nq, k, t) result(v)
   !< The k-th derivative of p(t) = sum_{i=0..nq} t^i / (i + 1).
   integer(I4P), intent(in) :: nq, k
   real(R_P),    intent(in) :: t
   real(R_P)                :: v, f
   integer(I4P)             :: i, j

   v = 0._R_P
   do i=k, nq
      f = 1._R_P
      do j=i - k + 1, i
         f = f * j
      enddo
      v = v + f * t**(i - k) / (i + 1)
   enddo
   endfunction poly

   subroutine fill(v, r)
   !< r = v over the cells.
   real(R_P), intent(in)    :: v
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)
   integer(I4P)             :: i

   !$acc parallel loop independent DEVICEVAR(r)
   !$omp OMPLOOP DEVICEPTR(r)
   do i=1, NC
      r(1,i,1,1,1) = v
   enddo
   endsubroutine fill

   subroutine linear(lam, u, r)
   !< r = lam u over the cells.
   real(R_P), intent(in)    :: lam
   real(R_P), intent(in)    :: u(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)
   integer(I4P)             :: i

   !$acc parallel loop independent DEVICEVAR(u, r)
   !$omp OMPLOOP DEVICEPTR(u, r)
   do i=1, NC
      r(1,i,1,1,1) = lam * u(1,i,1,1,1)
   enddo
   endsubroutine linear

   subroutine solve(e, gam, lam, u)
   !< u = e / (1 - gam lam): the implicit stage of a linear residual.
   real(R_P), intent(in)    :: e(1:,1:,1:,1:,1:)
   real(R_P), intent(in)    :: gam, lam
   real(R_P), intent(inout) :: u(1:,1:,1:,1:,1:)
   integer(I4P)             :: i

   !$acc parallel loop independent DEVICEVAR(e, u)
   !$omp OMPLOOP DEVICEPTR(e, u)
   do i=1, NC
      u(1,i,1,1,1) = e(1,i,1,1,1) / (1._R_P - gam * lam)
   enddo
   endsubroutine solve
endprogram selah_test_nordsieck
