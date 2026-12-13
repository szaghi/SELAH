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
!< Each for Adams (q = 1 .. 12) and BDF (q = 1 .. 5). With rho given and errors that allow any step, select's next
!< step is 0.9 beta(q) / rho (the advection's are accuracy-limited below it). After an order rise, the new column estimates the next scaled
!< derivative within 3 % (y' = e^t, h = 0.005, q = 1 .. 4: G5's mutation run found it unchecked).
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use gideon, only : gideon_fd_d1_c2
implicit none
integer(I4P), parameter :: NC = 3_I4P                      !< Cells.
integer(I4P), parameter :: MAX_ATTEMPTS = 200000_I4P         !< A time loop's attempts: a broken step control fails.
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
#if !defined _R_P_IS_R4P
call proportionality
call advection
call stability
call order_rise
#else
print '(A)', '  skip  the order and step selection: tolerances down to 1e-10, beyond R4P'
#endif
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

   subroutine proportionality
   !< Variable step and order, Adams: y'' = -y as (y, v) on 3 cells over [0, 10] at tolerances 1e-4 .. 1e-10.
   real(R_P)    :: tol(4), err(4), slope, mx, my, sxx, sxy
   integer(I4P) :: k, qused(4), nacc(4), nrej(4)

   tol = [1.e-4_R_P, 1.e-6_R_P, 1.e-8_R_P, 1.e-10_R_P]
   do k=1, 4
      call oscillator(tol(k), err(k), qused(k), nacc(k), nrej(k))
      print '(A,ES8.1,A,ES10.2,A,I3,A,I5,A,I4)', '        oscillator, tol', tol(k), ': error at t = 10', err(k), &
            ', highest order', qused(k), ', steps', nacc(k), ', rejected', nrej(k)
   enddo
   mx = sum(log10(tol)) / 4 ; my = sum(log10(err)) / 4
   sxx = sum((log10(tol) - mx)**2) ; sxy = sum((log10(tol) - mx) * (log10(err) - my))
   slope = sxy / sxx
   print '(A,F6.3)', '        tolerance proportionality: slope of log(error) on log(tol)', slope
   call check(abs(slope - 1._R_P) <= 0.15_R_P, 'variable order: the error proportional to the tolerance (slope 1 +- 0.15)')
   call check(qused(4) >= 8_I4P, 'variable order: the order reaches 8 or more at 1e-10')
   endsubroutine proportionality

   subroutine oscillator(tol, err, qused, nacc, nrej)
   !< One adaptive run of Adams on y' = v, v' = -y from (1, 0) to t = 10, starting at order 1, h = 1e-4.
   real(R_P),    intent(in)  :: tol
   real(R_P),    intent(out) :: err
   integer(I4P), intent(out) :: qused, nacc, nrej
   type(nordsieck_stepper)   :: ns
   type(box)                 :: bx
   real(R_P), pointer        :: q(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null(), us(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                 :: hq(2,NC,1,1,1), t, sums(5), hn
   integer(I4P)              :: k, qn, ierr
   logical                   :: accept

   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, NC, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   hq(1,:,:,:,:) = 1._R_P ; hq(2,:,:,:,:) = 0._R_P ; call dev_memcpy_to_device(dst=q, src=hq)
   hq(1,:,:,:,:) = 0._R_P ; hq(2,:,:,:,:) = -1.e-4_R_P ; call dev_memcpy_to_device(dst=hf, src=hq) ! h (v, -y)
   call ns%initialize(NORDSIECK_ADAMS, lb=bx%lb, ub=bx%hi)
   call ns%start(bx, 1.e-4_R_P, hf)
   t = 0._R_P ; qused = 1
   do while (t < 10._R_P - 1.e-12_R_P)
      if (ns%accepted + ns%rejected >= MAX_ATTEMPTS) exit    ! a broken step control fails, it does not hang
      if (t + ns%h > 10._R_P) call ns%set_step(bx, 10._R_P - t)
      call ns%begin_step(bx, q)
      do k=1, ns%stages()
         call ns%begin_stage(k, bx)
         us => ns%stage_state() ; r => ns%rhs_register()
         call swing(us, r)
         call ns%end_stage(k)
      enddo
      call ns%error_sums(bx, q, tol, tol, sums)              ! with MPI: sums reduced over the ranks first
      call ns%select(sums, accept, hn, qn)
      if (accept) then
         t = t + ns%h
         call ns%finish_step(bx, q)
         qused = max(qused, ns%q)
      else
         call ns%reject_step(bx)
      endif
      if (qn /= ns%q) call ns%set_order(bx, qn)
      call ns%set_step(bx, hn)
   enddo
   call dev_memcpy_from_device(dst=hq, src=q)
   err = max(maxval(abs(hq(1,:,:,:,:) - cos(t))), maxval(abs(hq(2,:,:,:,:) + sin(t))))
   if (t < 10._R_P - 1.e-12_R_P) err = huge(1._R_P)
   nacc = ns%accepted ; nrej = ns%rejected
   call ns%destroy
   call dev_free(q) ; call dev_free(hf)
   endsubroutine oscillator

   subroutine advection
   !< u_t + u_x = 0, periodic, 64 cells, GIDEON's centred first derivative (eigenvalues on the imaginary axis up to
   !< 1/dx), Adams at a loose tolerance (1e-3) for 1000 steps: with the spectral radius 1/dx given, the steps stay
   !< within the stability bounds; without it, they grow past them and the rejections come from instability.
   integer(I4P) :: nrej(2), nacc(2), qhi(2)
   real(R_P)    :: umax(2), hb(2)

   call cfl_run(.true., 1.e-3_R_P, nacc(1), nrej(1), qhi(1), umax(1), hb(1))
   call cfl_run(.false., 1.e-3_R_P, nacc(2), nrej(2), qhi(2), umax(2), hb(2))

   print '(A,I5,A,I4,A,I3,A,F8.4)', '        advection, the cap: steps', nacc(1), ', rejected', nrej(1), ', highest order', &
         qhi(1), ', max |u|', umax(1)
   print '(A,I5,A,I4,A,I3,A,F8.4)', '        advection, no cap:  steps', nacc(2), ', rejected', nrej(2), ', highest order', &
         qhi(2), ', max |u|', umax(2)
   call check(nrej(1) <= nacc(1) / 100, 'advection with the stability cap: rejections <= 1 % over 1000 steps')
   print '(A,F6.3,A,ES9.2)', '        advection: the largest h rho / beta(q) of an accepted step, capped', hb(1), &
         ', not', hb(2)
   call check(hb(1) <= 0.9_R_P + 1.e-12_R_P, 'advection with the stability cap: every step within 0.9 of its bound')
   call cap_binds
   endsubroutine advection

   subroutine cap_binds
   !< The cap itself: with rho = 10 and error sums that allow any step (1e-30), select's next step at an order with a
   !< stability interval is 0.9 beta(q) / rho (the advection's steps stay below it: accuracy limits them there).
   type(nordsieck_stepper) :: ns
   type(box)               :: bx
   real(R_P), pointer      :: hf(:,:,:,:,:) => null()
   real(R_P)               :: hn, err
   integer(I4P)            :: qn, k, ierr
   logical                 :: accept

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NC, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi, lbounds=bx%lb, init_value=0._R_P, ierr=ierr)
   call ns%initialize(NORDSIECK_ADAMS, lb=bx%lb, ub=bx%hi, qmax=2_I4P)
   call ns%start(bx, 1._R_P, hf, order=2_I4P)
   call ns%set_spectral_radius(10._R_P)
   err = 0._R_P
   do k=1, 4                                     ! past the window of q + 1 steps
      call ns%select([1.e-30_R_P, 1.e-30_R_P, 1.e-30_R_P, 1._R_P, 0._R_P], accept, hn, qn)
      err = max(err, abs(hn - 0.9_R_P * ns%stability_bound(qn) / 10._R_P))
   enddo
   print '(A,ES10.2)', '        the cap: |h_next - 0.9 beta(q) / rho| at most', err
   call check(err <= 1.e-14_R_P, 'the stability cap: the next step is 0.9 beta(q) / rho when accuracy allows more')
   call ns%destroy
   call dev_free(hf)
   endsubroutine cap_binds

   subroutine cfl_run(capped, tol, nacc, nrej, qhi, umax, hb)
   !< 1000 accepted steps (or 3000 attempts) of the advection; hb the largest h rho / beta(q) of an accepted step.
   logical,      intent(in)  :: capped
   real(R_P),    intent(in)  :: tol
   integer(I4P), intent(out) :: nacc, nrej, qhi
   real(R_P),    intent(out) :: umax, hb
   integer(I4P), parameter   :: NX = 64
   real(R_P),    parameter   :: DX = 1._R_P / NX
   type(nordsieck_stepper)   :: ns
   type(box)                 :: bx
   real(R_P), pointer        :: q(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null(), us(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P), allocatable    :: hq(:,:,:,:,:)
   real(R_P)                 :: sums(5), hn
   integer(I4P)              :: k, i, qn, ierr, tries
   logical                   :: accept

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NX, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi + [0_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P], lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi + [0_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P], lbounds=bx%lb, &
                  init_value=0._R_P, ierr=ierr)
   allocate(hq(1:1,0:NX+1,0:2,0:2,1:1)) ; hq = 0._R_P
   do i=1, NX
      hq(1,i,1,1,1) = sin(2._R_P * acos(-1._R_P) * (i - 0.5_R_P) * DX)
   enddo
   call dev_memcpy_to_device(dst=q, src=hq)
   call ns%initialize(NORDSIECK_ADAMS, lb=bx%lb, ub=bx%hi + [0_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P])
   if (capped) call ns%set_spectral_radius(1._R_P / DX)
   call fill_periodic(q, NX) ; r => hf ; call transport(q, r, NX, DX)
   hq = 0._R_P ; call dev_memcpy_from_device(dst=hq, src=hf) ; hq = 1.e-4_R_P * hq
   call dev_memcpy_to_device(dst=hf, src=hq)
   call ns%start(bx, 1.e-4_R_P, hf)
   qhi = 1 ; tries = 0 ; hb = 0._R_P
   do while (ns%accepted < 1000 .and. tries < 3000)
      tries = tries + 1
      call ns%begin_step(bx, q)
      do k=1, ns%stages()
         call ns%begin_stage(k, bx)
         us => ns%stage_state() ; r => ns%rhs_register()
         call fill_periodic(us, NX)
         call transport(us, r, NX, DX)
         call ns%end_stage(k)
      enddo
      call ns%error_sums(bx, q, tol, tol, sums)
      call ns%select(sums, accept, hn, qn)
      if (accept) then
         call ns%finish_step(bx, q)
         qhi = max(qhi, ns%q)
         if (ns%stability_bound(ns%q) > 0._R_P .and. ns%accepted > 50) &   ! past the start-up from h = 1e-4
            hb = max(hb, ns%h / DX / ns%stability_bound(ns%q))
      else
         call ns%reject_step(bx)
      endif
      if (qn /= ns%q) call ns%set_order(bx, qn)
      call ns%set_step(bx, hn)
   enddo
   call dev_memcpy_from_device(dst=hq, src=q)
   umax = maxval(abs(hq(1,1:NX,1,1,1)))
   nacc = ns%accepted ; nrej = ns%rejected
   call ns%destroy
   call dev_free(q) ; call dev_free(hf)
   endsubroutine cfl_run

   subroutine fill_periodic(u, nx)
   !< The periodic ghost cells of the advection's field.
   real(R_P),    intent(inout) :: u(1:,0:,0:,0:,1:)
   integer(I4P), intent(in)    :: nx

   !$acc serial DEVICEVAR(u)
#if defined DEV_OMP
   !$omp target DEVICEPTR(u)
#endif
   u(1,0,1,1,1) = u(1,nx,1,1,1) ; u(1,nx+1,1,1,1) = u(1,1,1,1,1)
#if defined DEV_OMP
   !$omp end target
#endif
   !$acc end serial
   endsubroutine fill_periodic

   subroutine transport(u, r, nx, dx)
   !< r = -u_x, GIDEON's centred first derivative.
   real(R_P),    intent(in)    :: u(1:,0:,0:,0:,1:)
   real(R_P),    intent(inout) :: r(1:,0:,0:,0:,1:)
   integer(I4P), intent(in)    :: nx
   real(R_P),    intent(in)    :: dx
   real(R_P)                   :: w(-1:1), d
   integer(I4P)                :: i

   !$acc parallel loop independent DEVICEVAR(u, r) private(w, d)
   !$omp OMPLOOP DEVICEPTR(u, r) private(w, d)
   do i=1, nx
      w = [u(1,i-1,1,1,1), u(1,i,1,1,1), u(1,i+1,1,1,1)] ; call gideon_fd_d1_c2(w, dx, d)
      r(1,i,1,1,1) = -d
   enddo
   endsubroutine transport

   subroutine swing(u, r)
   !< y' = v, v' = -y on every cell.
   real(R_P), intent(in)    :: u(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)
   integer(I4P)             :: i

   !$acc parallel loop independent DEVICEVAR(u, r)
   !$omp OMPLOOP DEVICEPTR(u, r)
   do i=1, NC
      r(1,i,1,1,1) = u(2,i,1,1,1) ; r(2,i,1,1,1) = -u(1,i,1,1,1)
   enddo
   endsubroutine swing

   subroutine order_rise
   !< After an order rise the new column z_{q+1} = l_q Delta / (q + 1) estimates h^{q+1} y^(q+1) / (q+1)!: on y' = e^t
   !< at h = 0.005 from the exact columns, 6 steps at order q then set_order(q + 1), within 3 % for q = 1 .. 4 (its
   !< lag is e^(-q h / 2), under 1 %; a smaller order would drown in round-off: Delta ~ h^(q+1) from O(h) terms).
   real(R_P), parameter    :: H = 0.005_R_P
   type(nordsieck_stepper) :: ns
   type(box)               :: bx
   real(R_P), pointer      :: q(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null(), z(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)               :: hq(1,NC,1,1,1), t, worst, ex
   integer(I4P)            :: nq, j, k, istep, ierr

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NC, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   worst = 0._R_P
   do nq=1, 4
      call ns%initialize(NORDSIECK_ADAMS, lb=bx%lb, ub=bx%hi)
      t = 0._R_P
      hq = 1._R_P ; call dev_memcpy_to_device(dst=q, src=hq)
      hq = H ; call dev_memcpy_to_device(dst=hf, src=hq)
      call ns%start(bx, H, hf, order=nq)
      do j=2, nq
         z => ns%column(j) ; hq = H**j / product([(real(k, R_P), k=1, j)]) ; call dev_memcpy_to_device(dst=z, src=hq)
      enddo
      do istep=1, 6
         call one_step(ns, bx, q, hf, t + H, 0_I4P)
         t = t + H
      enddo
      call ns%set_order(bx, nq + 1_I4P)
      z => ns%column(nq + 1_I4P)
      call dev_memcpy_from_device(dst=hq, src=z)
      ex = H**(nq + 1) * exp(t) / product([(real(k, R_P), k=1, nq + 1)])
      worst = max(worst, maxval(abs(hq / ex - 1._R_P)))
      call ns%destroy
   enddo
   print '(A,F7.4)', '        order rise: the new column against h^{q+1} y^(q+1) / (q+1)!, largest relative error', worst
   call check(worst <= 0.03_R_P, 'order rise: the new column estimates h^{q+1} y^(q+1) / (q+1)! within 3 % (q = 1 .. 4)')
   call dev_free(q) ; call dev_free(hf)
   endsubroutine order_rise

   subroutine stability
   !< BDF, variable order, on a weakly damped oscillator (y' = v, v' = -y - 2e-5 v) over 1e4 periods at a loose
   !< tolerance (1e-2): without the detection the steps stay at orders 3 to 5 where hw has no stability interval,
   !< and the energy grows without bound; with it the order drops and the energy stays bounded. On a real-axis
   !< problem (y' = -y, v' = -10 v), the detection never fires.
   real(R_P)    :: emax(3), t1(3)
   integer(I4P) :: ndet(3), qhi(3)

   call linear_run([0._R_P, 1._R_P, -1._R_P, -2.e-5_R_P], 1.e-2_R_P, 2._R_P * acos(-1._R_P) * 1.e4_R_P, .false., &
                   emax(1), t1(1), ndet(1), qhi(1))
   call linear_run([0._R_P, 1._R_P, -1._R_P, -2.e-5_R_P], 1.e-2_R_P, 2._R_P * acos(-1._R_P) * 1.e4_R_P, .true., &
                   emax(2), t1(2), ndet(2), qhi(2))
   call linear_run([-1._R_P, 0._R_P, 0._R_P, -10._R_P], 1.e-6_R_P, 100._R_P, .true., emax(3), t1(3), ndet(3), qhi(3))
   print '(A,ES10.2,A,F10.1,A,I2,A,I3)', '        oscillator, no detection: max energy / E0', emax(1), ' (up to t =', t1(1), &
         '), highest order', qhi(1), ', detections', ndet(1)
   print '(A,ES10.2,A,F10.1,A,I2,A,I3)', '        oscillator, detection:    max energy / E0', emax(2), ' (up to t =', t1(2), &
         '), highest order', qhi(2), ', detections', ndet(2)
   print '(A,I2,A,I3)', '        real-axis decay, detection: highest order', qhi(3), ', detections', ndet(3)
   call check(emax(1) > 10._R_P, 'stability: without the detection BDF at orders 3-5 lets the oscillator''s energy grow')
   call check(ndet(2) >= 1 .and. emax(2) <= 2._R_P, 'stability: the detection fires, the energy stays bounded')
   call check(ndet(3) == 0 .and. qhi(3) >= 3, 'stability: off on a real-axis problem (at orders 3 and above)')
   endsubroutine stability

   subroutine linear_run(a, tol, tend, detect, emax, t, ndet, qhi)
   !< BDF from order 1, h = 1e-4, on y' = a(1) y + a(2) v, v' = a(3) y + a(4) v from (1, 0), its implicit stage
   !< solved in closed form; stops at tend or when the energy passes 1e6.
   real(R_P),    intent(in)  :: a(4), tol, tend
   logical,      intent(in)  :: detect
   real(R_P),    intent(out) :: emax, t
   integer(I4P), intent(out) :: ndet, qhi
   type(nordsieck_stepper)   :: ns
   type(box)                 :: bx
   real(R_P), pointer        :: q(:,:,:,:,:) => null(), hf(:,:,:,:,:) => null(), us(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                 :: hq(2,NC,1,1,1), sums(5), hn, e
   integer(I4P)              :: k, qn, ierr
   logical                   :: accept

   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, NC, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=hf, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   hq(1,:,:,:,:) = 1._R_P ; hq(2,:,:,:,:) = 0._R_P ; call dev_memcpy_to_device(dst=q, src=hq)
   hq(1,:,:,:,:) = 1.e-4_R_P * a(1) ; hq(2,:,:,:,:) = 1.e-4_R_P * a(3) ; call dev_memcpy_to_device(dst=hf, src=hq)
   call ns%initialize(NORDSIECK_BDF, lb=bx%lb, ub=bx%hi)
   ns%stability_detection = detect
   call ns%start(bx, 1.e-4_R_P, hf)
   t = 0._R_P ; emax = 1._R_P ; qhi = 1
   do while (t < tend - 1.e-9_R_P * tend)
      if (ns%accepted + ns%rejected >= MAX_ATTEMPTS) then    ! a broken step control fails, it does not hang
         emax = huge(1._R_P) ; exit
      endif
      if (t + ns%h > tend) call ns%set_step(bx, tend - t)
      call ns%begin_step(bx, q)
      do k=1, ns%stages()
         call ns%begin_stage(k, bx)
         us => ns%stage_state() ; r => ns%rhs_register()
         if (ns%stage_gamma(k) > 0._R_P) call solve2(ns%explicit_part(), ns%h * ns%stage_gamma(k), a, us)
         call apply2(a, us, r)
         call ns%end_stage(k)
      enddo
      call ns%error_sums(bx, q, tol, tol, sums)
      call ns%select(sums, accept, hn, qn)
      if (accept) then
         t = t + ns%h
         call ns%finish_step(bx, q)
         qhi = max(qhi, ns%q)
         call dev_memcpy_from_device(dst=hq, src=q)
         e = maxval(hq(1,:,1,1,1)**2 + hq(2,:,1,1,1)**2)
         emax = max(emax, e)
         if (e > 1.e6_R_P) exit
      else
         call ns%reject_step(bx)
      endif
      if (qn /= ns%q) call ns%set_order(bx, qn)
      call ns%set_step(bx, hn)
   enddo
   ndet = ns%detections
   call ns%destroy
   call dev_free(q) ; call dev_free(hf)
   endsubroutine linear_run

   subroutine apply2(a, u, r)
   !< r = A u on every cell, A = [a(1) a(2); a(3) a(4)].
   real(R_P), intent(in)    :: a(4)
   real(R_P), intent(in)    :: u(1:,1:,1:,1:,1:)
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)
   real(R_P)                :: a1, a2, a3, a4
   integer(I4P)             :: i

   a1 = a(1) ; a2 = a(2) ; a3 = a(3) ; a4 = a(4)
   !$acc parallel loop independent DEVICEVAR(u, r)
   !$omp OMPLOOP DEVICEPTR(u, r)
   do i=1, NC
      r(1,i,1,1,1) = a1 * u(1,i,1,1,1) + a2 * u(2,i,1,1,1)
      r(2,i,1,1,1) = a3 * u(1,i,1,1,1) + a4 * u(2,i,1,1,1)
   enddo
   endsubroutine apply2

   subroutine solve2(e, g, a, u)
   !< u = (I - g A)^{-1} e on every cell (2 x 2, Cramer).
   real(R_P), intent(in)    :: e(1:,1:,1:,1:,1:)
   real(R_P), intent(in)    :: g, a(4)
   real(R_P), intent(inout) :: u(1:,1:,1:,1:,1:)
   real(R_P)                :: m11, m12, m21, m22, det
   integer(I4P)             :: i

   m11 = 1._R_P - g * a(1) ; m12 = -g * a(2) ; m21 = -g * a(3) ; m22 = 1._R_P - g * a(4)
   det = m11 * m22 - m12 * m21
   !$acc parallel loop independent DEVICEVAR(e, u)
   !$omp OMPLOOP DEVICEPTR(e, u)
   do i=1, NC
      u(1,i,1,1,1) = (m22 * e(1,i,1,1,1) - m12 * e(2,i,1,1,1)) / det
      u(2,i,1,1,1) = (m11 * e(2,i,1,1,1) - m21 * e(1,i,1,1,1)) / det
   enddo
   endsubroutine solve2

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
