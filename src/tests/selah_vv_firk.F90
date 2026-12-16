!< SELAH verification: the fully implicit Runge–Kutta schemes, the caller's solve and SELAH's (#17, steps 1.3, 2.3).

#include "fundal.H"
program selah_vv_firk
!< SELAH verification: the fully implicit Runge–Kutta schemes, the caller's solve and SELAH's (#17, steps 1.3, 2.3).
!<
!< Every scheme of FIRK_SCHEMES in FORM_FULLY_IMPLICIT, the stages solved by the caller's simplified Newton iteration
!< (the coupled sm x sm block I - h A x J per cell, J frozen at u^n, until the increment is below 1e-14 relative, or
!< 16 eps, at most 30 windows), as the prototype notes/fully-implicit-proto.F90 does:
!<+ **Orders, non-stiff.** y' = y cos t (y = exp(sin t)) and y' = -y^3 (y = 1/sqrt(1 + 2t)) on [0, 1], 2 to 64 steps: the
!<  last halving whose finer error is above 1e-12 (R4P: 2e-5) and still falling within 0.1 of the order, 2s for Gauss,
!<  2s - 1 for Radau IIA, 2s - 2 for Lobatto IIIC (R4P: 0.5; a scheme whose errors meet single precision's rounding from
!<  the first halving has none, reported). The four-stage schemes (orders 8, 7, 6; #19): the floor 1e-13 (R8P), one
!<  halving further, and on y' = -y^3, whose orders still rise within the ladder (gauss-4 7.15, 7.66, 7.86), within 0.4.
!<+ **Van der Pol, eps = 1e-6** (y1' = y2, y2' = ((1 - y1^2) y2 - y1)/eps, y(0) = (2, -2/3 + 10 eps/81)) on [0, 1/2]:
!<  radau-iia-3 at 2 to 64 steps against itself at 20480 steps: the differential variable y1 keeps order 2s - 1 = 5,
!<  its last halving above 1e-13 at least 4.8 (the prototype: 4.84 .. 5.03); y2, the algebraic variable, falls toward
!<  the stage order 3 (reported). R8P only.
!<+ **Robertson** to t = 40 by radau-iia-3, 1002 steps growing from 1e-6 by 1.05 to 0.05 on one stepper (every step a
!<  new dt, which SELAH's solve takes per step): y(40) within 1e-12
!<  relative of Hairer & Wanner's reference (Solving ODEs II, IV.10), the mass within 1e-14. R8P only.
!<+ **SELAH's solve** (#17, 2.3: `iterations=30`, `solve_iteration` with the caller's frozen block, the same stopping
!<  test through atol = the caller's tolerance, rtol = 0). Every case above again with it, the same checks; and the two
!<  solves in lockstep (two steppers, the same windows) on van der Pol (radau-iia-3, 64 steps) and Robertson (the 1002
!<  steps): every window's Z of SELAH's transformed solve against the caller's coupled sm x sm solve within 1e-14 of
!<  max(1, |y|) (the prototype: 6.7e-16, 3.7e-16), and every scheme of FIRK_SCHEMES likewise on y' = -y^3 (8 steps).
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
type :: firk_run
   !< One fully implicit integration of one cell: the stepper, the state, and the solve's work arrays.
   type(stepper)             :: st                         !< Stepper.
   type(box)                 :: bx                         !< Box.
   type(butcher_tableau)     :: bt                         !< Tableau.
   integer(I4P)              :: s = 0_I4P, m = 0_I4P, prob = 0_I4P !< Stages, components, problem.
   logical                   :: selah = .false.            !< SELAH's solve, else the caller's coupled block.
   real(R_P), pointer        :: q(:,:,:,:,:) => null()     !< Solution (device in a device build).
   real(R_P), pointer        :: djac(:,:,:,:,:,:) => null() !< The block for SELAH's solve (device).
   real(R_P), allocatable    :: y(:), z(:,:), r(:,:), jac(:,:), big(:,:) !< State, Z, R, J, I - h A x J.
   real(R_P)                 :: tol = 0._R_P               !< The step's stopping tolerance on |dZ|.
endtype firk_run
integer(I4P)            :: n, uo, us

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
if (vv_report()) then
   call vv_open('firk-orders.dat', uo, 'scheme problem order then (steps error) x 6, [0, 1]')
   call vv_open('firk-stiff.dat', us, 'case steps error_y1 error_y2 (van der Pol) or case steps max_relative mass')
endif
do n=1, size(FIRK_SCHEMES)
   call orders(trim(FIRK_SCHEMES(n)), P_COS, .false.)
   call orders(trim(FIRK_SCHEMES(n)), P_SQ, .false.)
   call orders(trim(FIRK_SCHEMES(n)), P_COS, .true.)
   call orders(trim(FIRK_SCHEMES(n)), P_SQ, .true.)
enddo
if (R_P == R8P) then
   call vdp('radau-iia-3', .false.)
   call robertson('radau-iia-3', .false.)
   call vdp('radau-iia-3', .true.)
   call robertson('radau-iia-3', .true.)
   call vdp('radau-iia-4', .false.) ! the four-stage scheme with the caller's solve (#19, 1.2) and SELAH's (2.3)
   call robertson('radau-iia-4', .false.)
   call vdp('radau-iia-4', .true.)
   call robertson('radau-iia-4', .true.)
   call lockstep_cases
endif
if (failures > 0) error stop 'selah_vv_firk: failed'
print '(A)', 'selah_vv_firk: ok'

contains
   subroutine orders(scheme, prob, selah)
   !< 2 .. 64 steps on [0, 1]: the observed order of the last halving above the rounding.
   character(*), intent(in) :: scheme !< Scheme.
   integer(I4P), intent(in) :: prob   !< Problem.
   logical,      intent(in) :: selah  !< SELAH's solve, else the caller's.
   type(butcher_tableau)    :: bt
   real(R_P)                :: y(1), err(6), pobs, floor, tolo
   logical                  :: seen
   integer(I4P)             :: k, nsteps, p, jj

   bt = butcher(scheme)
   p = bt%order
   floor = merge(1.e-12_R_P, 2.e-5_R_P, R_P == R8P)
   if (bt%stages >= 4_I4P .and. R_P == R8P) floor = 1.e-13_R_P ! the four-stage schemes (#19): one halving further
   do k=1, 6
      nsteps = 2_I4P**k
      y = 1._R_P
      call run(scheme, prob, 1_I4P, y, 0._R_P, 1._R_P / real(nsteps, R_P), nsteps, selah)
      if (prob == P_COS) err(k) = abs(y(1) - exp(sin(1._R_P)))
      if (prob == P_SQ) err(k) = abs(y(1) - 1._R_P / sqrt(3._R_P))
   enddo
   pobs = 0._R_P ; seen = .false.
   do jj=2, 6
      if (err(jj) > floor .and. err(jj) < err(jj-1)) then
         pobs = log(err(jj-1) / err(jj)) / log(2._R_P) ; seen = .true.
      endif
   enddo
   print '(8X,A,A,A,I2,A,6ES10.2,A,F6.2)', scheme, merge(" y' = y cos t", " y' = -y^3   ", prob == P_COS), &
         merge(' (SELAH''s solve)', '                ', selah), p, ' errors', err, '; order', pobs
   print '(8X,A,A,A,ES25.17)', 'checksum '//scheme, merge(' cos  y(1) at 64 steps', ' cube y(1) at 64 steps', &
         prob == P_COS), merge(' selah', '      ', selah), y(1)
   if (vv_report() .and. .not. selah) write(uo, '(A,1X,A,I3,6(I6,ES14.6))') scheme, merge('cos ', 'cube', prob == P_COS), p, &
                                                          (2_I4P**jj, err(jj), jj=1, 6)
   if (.not. seen) then ! single precision: the errors at the rounding from the first halving on (reported)
      print '(8X,A)', scheme//': no halving above the rounding (single precision): the order is not observable'
      return
   endif
   tolo = merge(0.1_R_P, 0.5_R_P, R_P == R8P)
   if (bt%stages >= 4_I4P .and. prob == P_SQ .and. R_P == R8P) tolo = 0.4_R_P ! still rising (gauss-4: 7.15, 7.66, 7.86)
   call check(abs(pobs - real(p, R_P)) <= tolo, &
              scheme//': observed order within '//merge('0.4', '0.1', tolo == 0.4_R_P)//' of the order on '// &
              merge("y' = y cos t", "y' = -y^3   ", prob == P_COS)// &
              merge(' (SELAH''s solve)', '                ', selah))
   endsubroutine orders

   subroutine vdp(scheme, selah)
   !< Van der Pol, eps = 1e-6, a stiffly accurate scheme (radau-iia-3, radau-iia-4): the differential variable's order.
   character(*), intent(in) :: scheme !< Scheme.
   logical,      intent(in) :: selah  !< SELAH's solve, else the caller's.
   type(butcher_tableau) :: bt
   real(R_P)     :: y(2), ref(2), e1(6), e2(6), p1, p2, pmin
   character(16) :: lab
   character(3)  :: smin
   integer(I4P)  :: k, jj, p

   lab = merge(' (SELAH''s solve)', '                ', selah)
   ref = [2._R_P, -2._R_P/3._R_P + 10._R_P/81._R_P * 1.e-6_R_P]
   bt = butcher(scheme)
   p = 2_I4P * bt%stages - 1_I4P ! 2s - 1
   pmin = real(p, R_P) - merge(0.2_R_P, 0.3_R_P, p == 5_I4P) ! radau-iia-3: >= 4.8 (#17); radau-iia-4: >= 6.7 (#19)
   write(smin, '(F3.1)') pmin
   call run(scheme, P_VDP, 2_I4P, ref, 0._R_P, 0.5_R_P / 20480._R_P, 20480_I4P, selah)
   do k=1, 6
      y = [2._R_P, -2._R_P/3._R_P + 10._R_P/81._R_P * 1.e-6_R_P]
      call run(scheme, P_VDP, 2_I4P, y, 0._R_P, 0.5_R_P / real(2_I4P**k, R_P), 2_I4P**k, selah)
      e1(k) = abs(y(1) - ref(1)) ; e2(k) = abs(y(2) - ref(2))
      if (vv_report() .and. .not. selah) write(us, '(A,I6,2ES14.6)') trim(merge('vdp  ', 'vdp-4', p == 5_I4P)), 2_I4P**k, &
                                                                      e1(k), e2(k)
   enddo
   p1 = 0._R_P ; p2 = 0._R_P
   do jj=2, 6
      if (e1(jj) > 1.e-13_R_P) p1 = log(e1(jj-1) / e1(jj)) / log(2._R_P)
      if (e2(jj) > 1.e-13_R_P) p2 = log(e2(jj-1) / e2(jj)) / log(2._R_P)
   enddo
   print '(8X,A,A,2ES25.17)', 'checksum van der Pol, '//scheme//', 64 steps', trim(lab)//':', y
   print '(8X,A,6ES10.2,A,F6.2)', 'van der Pol, '//scheme//', |y1 - ref| at 2 .. 64 steps', e1, '; order', p1
   print '(8X,A,6ES10.2,A,F6.2)', 'van der Pol, '//scheme//', |y2 - ref| at 2 .. 64 steps', e2, '; order', p2
   call check(p1 >= pmin, 'van der Pol, eps = 1e-6: '//scheme//' keeps order '//achar(48 + p)// &
              ' on the differential variable (>= '//smin//')'//trim(lab))
   endsubroutine vdp

   subroutine robertson(scheme, selah)
   !< Robertson to t = 40 by a stiffly accurate scheme (radau-iia-3, radau-iia-4), the prototype's steps.
   character(*), intent(in) :: scheme !< Scheme.
   logical,   intent(in) :: selah !< SELAH's solve, else the caller's.
   real(R_P), parameter :: YREF(3) = [0.7158270687193587_R_P, 9.185534764557e-6_R_P, 0.2841637457458767_R_P]
   type(firk_run)       :: fr
   real(R_P)            :: y(3), t, h, rel, dmax
   integer(I4P)         :: nsteps, it
   logical              :: done

   y = [1._R_P, 0._R_P, 0._R_P] ; t = 0._R_P ; h = 1.e-6_R_P ; nsteps = 0
   call fr_open(fr, scheme, P_ROB, 3_I4P, y, selah) ! one stepper for every step, the step growing
   do while (t < 40._R_P - 1.e-12_R_P)
      h = min(h, 40._R_P - t)
      call fr_start(fr, t, h)
      do it=1, 30
         call fr_window(fr, it, t, h, dmax, done)
         if (done) exit
      enddo
      call fr_finish(fr, h)
      t = t + h ; nsteps = nsteps + 1
      h = min(1.05_R_P * h, 0.05_R_P)
   enddo
   y = fr%y
   call fr_close(fr)
   rel = maxval(abs(y - YREF) / YREF)
   print '(8X,A,A,3ES25.17)', 'checksum Robertson, '//scheme//', t = 40', trim(merge(' (SELAH''s solve)', &
         '                ', selah))//':', y
   print '(8X,A,I5,A,3ES22.13,A,ES9.2,A,ES9.2)', 'Robertson, t = 40, ', nsteps, ' steps:', y, '; relative error', &
         rel, '; |sum - 1|', abs(sum(y) - 1._R_P)
   if (vv_report() .and. .not. selah) write(us, '(A,I6,2ES14.6)') &
      trim(merge('robertson  ', 'robertson-4', scheme == 'radau-iia-3')), nsteps, rel, abs(sum(y) - 1._R_P)
   call check(rel <= 1.e-12_R_P, 'Robertson, t = 40: '//scheme//' within 1e-12 relative of the reference'// &
              trim(merge(' (SELAH''s solve)', '                ', selah)))
   call check(abs(sum(y) - 1._R_P) <= 1.e-14_R_P, 'Robertson, t = 40: the mass conserved within 1e-14'// &
              trim(merge(' (SELAH''s solve)', '                ', selah)))
   endsubroutine robertson

   subroutine run(scheme, prob, m, y, t0, h, nsteps, selah)
   !< nsteps steps of h from t0 on one cell of m components, through the stepper and the caller's Newton (selah false)
   !< or SELAH's transformed solve (selah true).
   character(*), intent(in)    :: scheme    !< Scheme.
   integer(I4P), intent(in)    :: prob, m   !< Problem, components.
   real(R_P),    intent(inout) :: y(m)      !< State.
   real(R_P),    intent(in)    :: t0, h     !< Start, step.
   integer(I4P), intent(in)    :: nsteps    !< Steps.
   logical,      intent(in)    :: selah     !< SELAH's solve.
   type(firk_run)              :: fr
   real(R_P)                   :: t, dmax
   integer(I4P)                :: k, it
   logical                     :: done

   call fr_open(fr, scheme, prob, m, y, selah)
   t = t0
   do k=1, nsteps
      call fr_start(fr, t, h)
      do it=1, 30
         call fr_window(fr, it, t, h, dmax, done)
         if (done) exit
      enddo
      call fr_finish(fr, h)
      t = t + h
   enddo
   y = fr%y
   call fr_close(fr)
   endsubroutine run

   subroutine lockstep_cases
   !< SELAH's transformed solve against the caller's coupled solve, window by window (#17, 2.3; #19, 2.3: radau-iia-4,
   !< two complex blocks, on the same van der Pol and Robertson runs).
   character(*), parameter :: STIFF(2) = ['radau-iia-3', 'radau-iia-4']
   character(16) :: tag
   real(R_P)     :: y(3), t, h, d
   integer(I4P)  :: n, k, ns

   do ns=1, size(STIFF)
      tag = merge('              ', ' (radau-iia-4)', ns == 1)
      y(1:2) = [2._R_P, -2._R_P/3._R_P + 10._R_P/81._R_P * 1.e-6_R_P]
      d = lockstep(STIFF(ns), P_VDP, 2_I4P, y(1:2), 0._R_P, 0.5_R_P / 64._R_P, 64_I4P)
      print '(8X,A,ES10.2)', 'van der Pol, '//STIFF(ns)//', 64 steps: SELAH''s solve against the coupled block, every '// &
            'window', d
      call check(d <= 1.e-14_R_P, 'van der Pol'//trim(tag)//': SELAH''s transformed solve gives the coupled block''s '// &
                 'iterates (1e-14)')
      y = [1._R_P, 0._R_P, 0._R_P] ; t = 0._R_P ; h = 1.e-6_R_P ; d = 0._R_P ; k = 0
      do while (t < 40._R_P - 1.e-12_R_P) ! Robertson's 1002 growing steps, each one lockstep step from the caller's state
         h = min(h, 40._R_P - t)
         d = max(d, lockstep(STIFF(ns), P_ROB, 3_I4P, y, t, h, 1_I4P))
         t = t + h ; k = k + 1
         h = min(1.05_R_P * h, 0.05_R_P)
      enddo
      print '(8X,A,I5,A,ES10.2)', 'Robertson, '//STIFF(ns)//', ', k, ' steps: SELAH''s solve against the coupled block', d
      call check(d <= 1.e-14_R_P, 'Robertson'//trim(tag)//': SELAH''s transformed solve gives the coupled block''s '// &
                 'iterates (1e-14)')
   enddo
   do n=1, size(FIRK_SCHEMES)
      y(1) = 1._R_P
      d = lockstep(trim(FIRK_SCHEMES(n)), P_SQ, 1_I4P, y(1:1), 0._R_P, 0.125_R_P, 8_I4P)
      call check(d <= 1.e-14_R_P, trim(FIRK_SCHEMES(n))//": y' = -y^3, SELAH's solve gives the coupled block's iterates")
   enddo
   endsubroutine lockstep_cases

   function lockstep(scheme, prob, m, y, t0, h, nsteps) result(d)
   !< nsteps steps of both solves from y (y the caller's solve's state at the end): the largest difference of the Z_i
   !< over every window, |Z_selah - Z_caller| / max(1, |y|), the windows those of the caller's stopping test.
   character(*), intent(in)    :: scheme    !< Scheme.
   integer(I4P), intent(in)    :: prob, m   !< Problem, components.
   real(R_P),    intent(inout) :: y(m)      !< State.
   real(R_P),    intent(in)    :: t0, h     !< Start, step.
   integer(I4P), intent(in)    :: nsteps    !< Steps.
   real(R_P)                   :: d         !< Largest difference.
   type(firk_run)              :: fa, fb
   real(R_P)                   :: t, da, db
   integer(I4P)                :: k, it, ii
   logical                     :: done

   d = 0._R_P
   call fr_open(fa, scheme, prob, m, y, .false.)
   call fr_open(fb, scheme, prob, m, y, .true.)
   t = t0
   do k=1, nsteps
      call fr_start(fa, t, h) ; call fr_start(fb, t, h)
      do it=1, 30
         call fr_window(fa, it, t, h, da, done)
         call fr_window(fb, it, t, h, db)
         do ii=1, fa%s
            d = max(d, maxval(abs(fb%z(:,ii) - fa%z(:,ii))) / max(1._R_P, maxval(abs(fa%y))))
         enddo
         if (done) exit
      enddo
      call fr_finish(fa, h) ; call fr_finish(fb, h)
      t = t + h
   enddo
   d = max(d, maxval(abs(fb%y - fa%y)) / max(1._R_P, maxval(abs(fa%y))))
   y = fa%y
   call fr_close(fa) ; call fr_close(fb)
   endfunction lockstep

   subroutine fr_open(fr, scheme, prob, m, y, selah)
   !< A stepper of the scheme on one cell of m components from y; SELAH's solve with iterations=30.
   type(firk_run), intent(inout) :: fr
   character(*),   intent(in)    :: scheme
   integer(I4P),   intent(in)    :: prob, m
   real(R_P),      intent(in)    :: y(m)
   logical,        intent(in)    :: selah
   real(R_P)                     :: hq(m,1,1,1,1)
   integer(I4P)                  :: ierr

   fr%bt = butcher(scheme) ; fr%s = fr%bt%stages ; fr%m = m ; fr%prob = prob ; fr%selah = selah
   allocate(fr%y(m), fr%z(m,fr%s), fr%r(m,fr%s), fr%jac(m,m), fr%big(fr%s*m,fr%s*m))
   fr%y = y
   call dev_alloc(fptr_dev=fr%q, ubounds=[m, 1_I4P, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  ierr=ierr)
   if (selah) call dev_alloc(fptr_dev=fr%djac, ubounds=[m, 1_I4P, 1_I4P, 1_I4P, 1_I4P, m], &
                             lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   fr%bx = box_range([1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], [1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], [m, 1_I4P, 1_I4P, 1_I4P, &
                     1_I4P], .true.)
   call fr%st%initialize(scheme, FORM_FULLY_IMPLICIT, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                         ub=[m, 1_I4P, 1_I4P, 1_I4P, 1_I4P], iterations=merge(30_I4P, 0_I4P, selah))
   hq(:,1,1,1,1) = y
   call dev_memcpy_to_device(dst=fr%q, src=hq)
   endsubroutine fr_open

   subroutine fr_start(fr, t, h)
   !< begin_step, J frozen at (t^n, u^n): the caller's I - h A x J, or the block SELAH's solve reads; Z = 0.
   type(firk_run), intent(inout) :: fr
   real(R_P),      intent(in)    :: t, h
   real(R_P)                     :: hj(fr%m,1,1,1,1,fr%m)
   integer(I4P)                  :: ii, jj, v, m

   m = fr%m
   call fr%st%begin_step(fr%bx, fr%q)
   call jacobian(fr%prob, m, t, fr%y, fr%jac)
   if (fr%selah) then
      do v=1, m
         hj(:,1,1,1,1,v) = fr%jac(:,v)
      enddo
      call dev_memcpy_to_device(dst=fr%djac, src=hj)
   else
      do ii=1, fr%s
         do jj=1, fr%s
            fr%big((ii-1)*m+1:ii*m,(jj-1)*m+1:jj*m) = -h * fr%bt%a(ii,jj) * fr%jac
         enddo
      enddo
      do v=1, fr%s*m
         fr%big(v,v) = fr%big(v,v) + 1._R_P
      enddo
   endif
   fr%z = 0._R_P
   fr%tol = max(1.e-14_R_P, 16._R_P * epsilon(1._R_P)) * max(1._R_P, maxval(abs(fr%y)))
   endsubroutine fr_start

   subroutine fr_window(fr, it, t, h, dmax, done)
   !< Window it: Y_i = q + Z_i, the residuals, then one simplified Newton step (the caller's coupled block or SELAH's
   !< solve_iteration); fr%z the new Z; done when the step's correction is within the tolerance.
   type(firk_run), intent(inout)         :: fr
   integer(I4P),   intent(in)            :: it
   real(R_P),      intent(in)            :: t, h
   real(R_P),      intent(out)           :: dmax
   logical,        intent(out), optional :: done
   real(R_P), pointer                    :: p(:,:,:,:,:)
   real(R_P)                             :: hq(fr%m,1,1,1,1), g(fr%s*fr%m), mc(fr%s*fr%m,fr%s*fr%m)
   integer(I4P)                          :: ii, jj, m

   m = fr%m
   call fr%st%begin_iteration(it, fr%bx, fr%q)         ! Y_i = q + Z_i
   do ii=1, fr%s
      p => fr%st%stage_state(ii)
      call dev_memcpy_from_device(dst=hq, src=p)
      call rhs(fr%prob, m, t + fr%bt%c(ii) * h, hq(:,1,1,1,1), fr%r(:,ii))
      hq(:,1,1,1,1) = fr%r(:,ii)
      p => fr%st%rhs_register(ii)
      call dev_memcpy_to_device(dst=p, src=hq)
   enddo
   if (fr%selah) then
      call fr%st%solve_iteration(fr%bx, h, fr%djac, dmax, atol=fr%tol, rtol=0._R_P)
      do ii=1, fr%s
         p => fr%st%stage_increment(ii)
         call dev_memcpy_from_device(dst=hq, src=p)
         fr%z(:,ii) = hq(:,1,1,1,1)
      enddo
      if (present(done)) done = dmax <= 1._R_P
   else
      do ii=1, fr%s                                    ! -Z + h (A x I) R
         g((ii-1)*m+1:ii*m) = -fr%z(:,ii)
         do jj=1, fr%s
            g((ii-1)*m+1:ii*m) = g((ii-1)*m+1:ii*m) + h * fr%bt%a(ii,jj) * fr%r(:,jj)
         enddo
      enddo
      mc = fr%big
      call solve(fr%s*m, mc, g)
      dmax = 0._R_P
      do ii=1, fr%s
         fr%z(:,ii) = fr%z(:,ii) + g((ii-1)*m+1:ii*m)
         dmax = max(dmax, maxval(abs(g((ii-1)*m+1:ii*m))))
         hq(:,1,1,1,1) = fr%z(:,ii)
         p => fr%st%stage_increment(ii)
         call dev_memcpy_to_device(dst=p, src=hq)
      enddo
      if (present(done)) done = dmax <= fr%tol
   endif
   call fr%st%end_iteration(it)
   endsubroutine fr_window

   subroutine fr_finish(fr, h)
   !< finish_step: q + sum_i d_i Z_i, back into fr%y.
   type(firk_run), intent(inout) :: fr
   real(R_P),      intent(in)    :: h
   real(R_P)                     :: hq(fr%m,1,1,1,1)

   call fr%st%finish_step(fr%bx, h, fr%q)
   call dev_memcpy_from_device(dst=hq, src=fr%q)
   fr%y = hq(:,1,1,1,1)
   endsubroutine fr_finish

   subroutine fr_close(fr)
   !< Free what the run owns.
   type(firk_run), intent(inout) :: fr

   call fr%st%destroy
   call dev_free(fr%q)
   if (associated(fr%djac)) call dev_free(fr%djac)
   deallocate(fr%y, fr%z, fr%r, fr%jac, fr%big)
   endsubroutine fr_close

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
