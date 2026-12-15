!< SELAH verification: the fully implicit Runge–Kutta schemes with the caller's solve (#17, step 1.3).

#include "fundal.H"
program selah_vv_firk
!< SELAH verification: the fully implicit Runge–Kutta schemes with the caller's solve (#17, step 1.3).
!<
!< Every scheme of FIRK_SCHEMES in FORM_FULLY_IMPLICIT, the stages solved by the caller's simplified Newton iteration
!< (the coupled sm x sm block I - h A x J per cell, J frozen at u^n, until the increment is below 1e-14 relative, or
!< 16 eps, at most 30 windows), as the prototype notes/fully-implicit-proto.F90 does:
!<+ **Orders, non-stiff.** y' = y cos t (y = exp(sin t)) and y' = -y^3 (y = 1/sqrt(1 + 2t)) on [0, 1], 2 to 64 steps: the
!<  last halving whose finer error is above 1e-12 (R4P: 2e-5) and still falling within 0.1 of the order, 2s for Gauss,
!<  2s - 1 for Radau IIA, 2s - 2 for Lobatto IIIC (R4P: 0.5; a scheme whose errors meet single precision's rounding from
!<  the first halving has none, reported).
!<+ **Van der Pol, eps = 1e-6** (y1' = y2, y2' = ((1 - y1^2) y2 - y1)/eps, y(0) = (2, -2/3 + 10 eps/81)) on [0, 1/2]:
!<  radau-iia-3 at 2 to 64 steps against itself at 20480 steps: the differential variable y1 keeps order 2s - 1 = 5,
!<  its last halving above 1e-13 at least 4.8 (the prototype: 4.84 .. 5.03); y2, the algebraic variable, falls toward
!<  the stage order 3 (reported). R8P only.
!<+ **Robertson** to t = 40 by radau-iia-3, 1002 steps growing from 1e-6 by 1.05 to 0.05: y(40) within 1e-12
!<  relative of Hairer & Wanner's reference (Solving ODEs II, IV.10), the mass within 1e-14. R8P only.
!< Each case prints a checksum line (the final state, 17 digits), which the device runs are compared on. SELAH_VV_DIR
!< set: firk-orders.dat, firk-stiff.dat for the docs.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use selah_vv_cases, only : vv_report, vv_open
implicit none
integer(I4P), parameter :: P_COS = 1, P_SQ = 2, P_VDP = 3, P_ROB = 4
integer(I4P)            :: n, uo, us

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (vv_report()) then
   call vv_open('firk-orders.dat', uo, 'scheme problem order then (steps error) x 6, [0, 1]')
   call vv_open('firk-stiff.dat', us, 'case steps error_y1 error_y2 (van der Pol) or case steps max_relative mass')
endif
do n=1, size(FIRK_SCHEMES)
   call orders(trim(FIRK_SCHEMES(n)), P_COS)
   call orders(trim(FIRK_SCHEMES(n)), P_SQ)
enddo
if (R_P == R8P) then
   call vdp
   call robertson
endif
if (failures > 0) error stop 'selah_vv_firk: failed'
print '(A)', 'selah_vv_firk: ok'

contains
   subroutine orders(scheme, prob)
   !< 2 .. 64 steps on [0, 1]: the observed order of the last halving above the rounding.
   character(*), intent(in) :: scheme !< Scheme.
   integer(I4P), intent(in) :: prob   !< Problem.
   type(butcher_tableau)    :: bt
   real(R_P)                :: y(1), err(6), pobs, floor
   logical                  :: seen
   integer(I4P)             :: k, nsteps, p, jj

   bt = butcher(scheme)
   p = bt%order
   floor = merge(1.e-12_R_P, 2.e-5_R_P, R_P == R8P)
   do k=1, 6
      nsteps = 2_I4P**k
      y = 1._R_P
      call run(scheme, prob, 1_I4P, y, 0._R_P, 1._R_P / real(nsteps, R_P), nsteps)
      if (prob == P_COS) err(k) = abs(y(1) - exp(sin(1._R_P)))
      if (prob == P_SQ) err(k) = abs(y(1) - 1._R_P / sqrt(3._R_P))
   enddo
   pobs = 0._R_P ; seen = .false.
   do jj=2, 6
      if (err(jj) > floor .and. err(jj) < err(jj-1)) then
         pobs = log(err(jj-1) / err(jj)) / log(2._R_P) ; seen = .true.
      endif
   enddo
   print '(8X,A,A,I2,A,6ES10.2,A,F6.2)', scheme, merge(" y' = y cos t", " y' = -y^3   ", prob == P_COS), p, &
         ' errors', err, '; order', pobs
   print '(8X,A,A,ES25.17)', 'checksum '//scheme, merge(' cos  y(1) at 64 steps', ' cube y(1) at 64 steps', &
         prob == P_COS), y(1)
   if (vv_report()) write(uo, '(A,1X,A,I3,6(I6,ES14.6))') scheme, merge('cos ', 'cube', prob == P_COS), p, &
                                                          (2_I4P**jj, err(jj), jj=1, 6)
   if (.not. seen) then ! single precision: the errors at the rounding from the first halving on (reported)
      print '(8X,A)', scheme//': no halving above the rounding (single precision): the order is not observable'
      return
   endif
   call check(abs(pobs - real(p, R_P)) <= merge(0.1_R_P, 0.5_R_P, R_P == R8P), &
              scheme//': observed order within 0.1 of the order on '//merge("y' = y cos t", "y' = -y^3   ", prob == P_COS))
   endsubroutine orders

   subroutine vdp
   !< Van der Pol, eps = 1e-6, radau-iia-3: the differential variable's order.
   real(R_P)    :: y(2), ref(2), e1(6), e2(6), p1, p2
   integer(I4P) :: k, jj

   ref = [2._R_P, -2._R_P/3._R_P + 10._R_P/81._R_P * 1.e-6_R_P]
   call run('radau-iia-3', P_VDP, 2_I4P, ref, 0._R_P, 0.5_R_P / 20480._R_P, 20480_I4P)
   do k=1, 6
      y = [2._R_P, -2._R_P/3._R_P + 10._R_P/81._R_P * 1.e-6_R_P]
      call run('radau-iia-3', P_VDP, 2_I4P, y, 0._R_P, 0.5_R_P / real(2_I4P**k, R_P), 2_I4P**k)
      e1(k) = abs(y(1) - ref(1)) ; e2(k) = abs(y(2) - ref(2))
      if (vv_report()) write(us, '(A,I6,2ES14.6)') 'vdp', 2_I4P**k, e1(k), e2(k)
   enddo
   p1 = 0._R_P ; p2 = 0._R_P
   do jj=2, 6
      if (e1(jj) > 1.e-13_R_P) p1 = log(e1(jj-1) / e1(jj)) / log(2._R_P)
      if (e2(jj) > 1.e-13_R_P) p2 = log(e2(jj-1) / e2(jj)) / log(2._R_P)
   enddo
   print '(8X,A,2ES25.17)', 'checksum van der Pol, radau-iia-3, 64 steps:', y
   print '(8X,A,6ES10.2,A,F6.2)', 'van der Pol, radau-iia-3, |y1 - ref| at 2 .. 64 steps', e1, '; order', p1
   print '(8X,A,6ES10.2,A,F6.2)', 'van der Pol, radau-iia-3, |y2 - ref| at 2 .. 64 steps', e2, '; order', p2
   call check(p1 >= 4.8_R_P, 'van der Pol, eps = 1e-6: radau-iia-3 keeps order 5 on the differential variable (>= 4.8)')
   endsubroutine vdp

   subroutine robertson
   !< Robertson to t = 40 by radau-iia-3, the prototype's steps.
   real(R_P), parameter :: YREF(3) = [0.7158270687193587_R_P, 9.185534764557e-6_R_P, 0.2841637457458767_R_P]
   real(R_P)            :: y(3), t, h, rel
   integer(I4P)         :: nsteps

   y = [1._R_P, 0._R_P, 0._R_P] ; t = 0._R_P ; h = 1.e-6_R_P ; nsteps = 0
   do while (t < 40._R_P - 1.e-12_R_P)
      h = min(h, 40._R_P - t)
      call run('radau-iia-3', P_ROB, 3_I4P, y, t, h, 1_I4P)
      t = t + h ; nsteps = nsteps + 1
      h = min(1.05_R_P * h, 0.05_R_P)
   enddo
   rel = maxval(abs(y - YREF) / YREF)
   print '(8X,A,3ES25.17)', 'checksum Robertson, radau-iia-3, t = 40:', y
   print '(8X,A,I5,A,3ES22.13,A,ES9.2,A,ES9.2)', 'Robertson, t = 40, ', nsteps, ' steps:', y, '; relative error', &
         rel, '; |sum - 1|', abs(sum(y) - 1._R_P)
   if (vv_report()) write(us, '(A,I6,2ES14.6)') 'robertson', nsteps, rel, abs(sum(y) - 1._R_P)
   call check(rel <= 1.e-12_R_P, 'Robertson, t = 40: radau-iia-3 within 1e-12 relative of the reference')
   call check(abs(sum(y) - 1._R_P) <= 1.e-14_R_P, 'Robertson, t = 40: the mass conserved within 1e-14')
   endsubroutine robertson

   subroutine run(scheme, prob, m, y, t0, h, nsteps)
   !< nsteps steps of h from t0 on one cell of m components, through the stepper and the caller's Newton.
   character(*), intent(in)    :: scheme    !< Scheme.
   integer(I4P), intent(in)    :: prob, m   !< Problem, components.
   real(R_P),    intent(inout) :: y(m)      !< State.
   real(R_P),    intent(in)    :: t0, h     !< Start, step.
   integer(I4P), intent(in)    :: nsteps    !< Steps.
   type(stepper)               :: st
   type(box)                   :: bx
   type(butcher_tableau)       :: bt
   real(R_P), pointer          :: q(:,:,:,:,:) => null(), p(:,:,:,:,:)
   real(R_P)                   :: hq(m,1,1,1,1), yi(m), jac(m,m), big(3*m,3*m), mc(3*m,3*m), g(3*m)
   real(R_P)                   :: z(m,3), r(m,3), t, dmax
   integer(I4P)                :: s, k, it, ii, jj, v, ierr

   bt = butcher(scheme)
   s = bt%stages
   call dev_alloc(fptr_dev=q, ubounds=[m, 1_I4P, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  ierr=ierr)
   bx = box_range([1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], [1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], [m, 1_I4P, 1_I4P, 1_I4P, &
                  1_I4P], .true.)
   call st%initialize(scheme, FORM_FULLY_IMPLICIT, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                      ub=[m, 1_I4P, 1_I4P, 1_I4P, 1_I4P], iterations=0_I4P)
   hq(:,1,1,1,1) = y
   call dev_memcpy_to_device(dst=q, src=hq)
   t = t0
   do k=1, nsteps
      call st%begin_step(bx, q)
      call jacobian(prob, m, t, y, jac)             ! J frozen at (t^n, u^n): I - h A x J
      do ii=1, s
         do jj=1, s
            big((ii-1)*m+1:ii*m,(jj-1)*m+1:jj*m) = -h * bt%a(ii,jj) * jac
         enddo
      enddo
      do v=1, s*m
         big(v,v) = big(v,v) + 1._R_P
      enddo
      z = 0._R_P
      do it=1, 30
         call st%begin_iteration(it, bx, q)         ! Y_i = q + Z_i
         do ii=1, s
            p => st%stage_state(ii)
            call dev_memcpy_from_device(dst=hq, src=p)
            yi = hq(:,1,1,1,1)
            call rhs(prob, m, t + bt%c(ii) * h, yi, r(:,ii))
            hq(:,1,1,1,1) = r(:,ii)
            p => st%rhs_register(ii)
            call dev_memcpy_to_device(dst=p, src=hq)
         enddo
         do ii=1, s                                  ! -Z + h (A x I) R
            g((ii-1)*m+1:ii*m) = -z(:,ii)
            do jj=1, s
               g((ii-1)*m+1:ii*m) = g((ii-1)*m+1:ii*m) + h * bt%a(ii,jj) * r(:,jj)
            enddo
         enddo
         mc(1:s*m,1:s*m) = big(1:s*m,1:s*m)
         call solve(s*m, mc, g)
         dmax = 0._R_P
         do ii=1, s
            z(:,ii) = z(:,ii) + g((ii-1)*m+1:ii*m)
            dmax = max(dmax, maxval(abs(g((ii-1)*m+1:ii*m))))
            hq(:,1,1,1,1) = z(:,ii)
            p => st%stage_increment(ii)
            call dev_memcpy_to_device(dst=p, src=hq)
         enddo
         call st%end_iteration(it)
         if (dmax <= max(1.e-14_R_P, 16._R_P * epsilon(1._R_P)) * max(1._R_P, maxval(abs(y)))) exit
      enddo
      call st%finish_step(bx, h, q)
      call dev_memcpy_from_device(dst=hq, src=q)
      y = hq(:,1,1,1,1)
      t = t + h
   enddo
   call st%destroy
   call dev_free(q)
   endsubroutine run

   subroutine rhs(prob, m, t, y, f)
   !< The problems' right-hand sides.
   integer(I4P), intent(in)  :: prob, m
   real(R_P),    intent(in)  :: t, y(m)
   real(R_P),    intent(out) :: f(m)

   select case(prob)
   case(P_COS) ; f = y * cos(t)
   case(P_SQ)  ; f = -y**3
   case(P_VDP) ; f = [y(2), ((1._R_P - y(1)**2) * y(2) - y(1)) / 1.e-6_R_P]
   case(P_ROB) ; f = [-0.04_R_P*y(1) + 1.e4_R_P*y(2)*y(3), 0.04_R_P*y(1) - 1.e4_R_P*y(2)*y(3) - 3.e7_R_P*y(2)**2, &
                      3.e7_R_P*y(2)**2]
   endselect
   endsubroutine rhs

   subroutine jacobian(prob, m, t, y, jac)
   !< Their Jacobians at (t, y).
   integer(I4P), intent(in)  :: prob, m
   real(R_P),    intent(in)  :: t, y(m)
   real(R_P),    intent(out) :: jac(m,m)

   select case(prob)
   case(P_COS) ; jac = cos(t)
   case(P_SQ)  ; jac = -3._R_P * y(1)**2
   case(P_VDP)
      jac(1,:) = [0._R_P, 1._R_P]
      jac(2,:) = [(-2._R_P*y(1)*y(2) - 1._R_P) / 1.e-6_R_P, (1._R_P - y(1)**2) / 1.e-6_R_P]
   case(P_ROB)
      jac(1,:) = [-0.04_R_P, 1.e4_R_P*y(3), 1.e4_R_P*y(2)]
      jac(2,:) = [0.04_R_P, -1.e4_R_P*y(3) - 6.e7_R_P*y(2), -1.e4_R_P*y(2)]
      jac(3,:) = [0._R_P, 6.e7_R_P*y(2), 0._R_P]
   endselect
   endsubroutine jacobian

   pure subroutine solve(n, a, b)
   !< b = a^-1 b by Gaussian elimination with partial pivoting (a overwritten).
   integer(I4P), intent(in)    :: n
   real(R_P),    intent(inout) :: a(:,:)
   real(R_P),    intent(inout) :: b(:)
   real(R_P)                   :: f
   integer(I4P)                :: ii, jj, pv

   do jj=1, n
      pv = jj - 1_I4P + maxloc(abs(a(jj:n,jj)), dim=1)
      if (pv /= jj) then
         a([jj,pv],1:n) = a([pv,jj],1:n)
         b([jj,pv]) = b([pv,jj])
      endif
      do ii=jj+1, n
         f = a(ii,jj) / a(jj,jj)
         a(ii,jj:n) = a(ii,jj:n) - f * a(jj,jj:n)
         b(ii) = b(ii) - f * b(jj)
      enddo
   enddo
   do jj=n, 1, -1
      b(jj) = (b(jj) - sum(a(jj,jj+1:n) * b(jj+1:n))) / a(jj,jj)
   enddo
   endsubroutine solve
endprogram selah_vv_firk
