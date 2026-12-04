!< SELAH test: Newton's method in the implicit stage, block-diagonal and diagonal (selah_newton), host or device.

#include "fundal.H"
program selah_test_newton
!< SELAH test: Newton's method in the implicit stage, block-diagonal and diagonal (selah_newton), host or device.
!<
!< bdf-2 and am-1 with `iterations=2`: stage 2 the only implicit stage, its state the caller's Newton iterate from
!< U^n, the stepper's update returning it (E + gamma R(U) = U to the tolerance):
!<+ **A stiff relaxation, 3 components** (`relaxation`). R = -lambda B (d + kappa d^3) - sin(t + v), d = y - g,
!<  g_v = cos(t + v), B a non-normal 3 x 3 block (eigenvalues 1 and 1 +- 1.96i; its first column pivots), lambda dt =
!<  1, 10, .., 1e4 over 5 cells, y^0 = g + 0.1, 20 steps of dt = 0.01 from the exact history. kappa = 0: the closed-form
!<  BDF step (one 3 x 3 solve per cell, in the test) within 1e-12, at most 4 iterations per step, both layouts (the
!<  components first and last); kappa = 1 (a coupled cubic, its Jacobian -lambda B diag(1 + 3 kappa d^2)): the test's
!<  own Newton to 1e-15 per step within 1e-12, at most 6 iterations per step.
!<+ **Prothero–Robinson, the diagonal form** (`prothero_robinson`). u' = -lambda (u - sin t) + cos t, lambda dt = 100,
!<  am-1 (the trapezoid), 100 steps: dR/du by one difference quotient per iteration; the closed-form trapezoid step
!<  (docs/examples/src/cookbook_implicit.F90's Newton) within 1e-12, at most 4 iterations per step.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: NC = 3_I4P, NCELL = 5_I4P   !< Components, cells.
real(R_P),    parameter :: DT = 0.01_R_P              !< Step.
real(R_P),    parameter :: B(3,3) = reshape([1._R_P, -2._R_P, 0.5_R_P, 2._R_P, 1._R_P, 0._R_P, &
                                             0.3_R_P, 0._R_P, 1._R_P], [3, 3]) !< The coupling block.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
#if !defined _R_P_IS_R4P
call relaxation(LAYOUT_V_FIRST, 0._R_P)
call relaxation(LAYOUT_V_LAST, 0._R_P)
call relaxation(LAYOUT_V_FIRST, 1._R_P)
call prothero_robinson
#else
print '(A)', '  skip  newton: converged to 1e-12, beyond R4P'
#endif

if (failures > 0) error stop 'selah_test_newton: failed'
print '(A)', 'selah_test_newton: ok'

contains
   subroutine relaxation(layout, kappa)
   !< bdf-2 on the 3-component relaxation, the caller's blocks: against the test's own solve of each step.
   integer(I4P), intent(in)   :: layout                        !< Components first or last.
   real(R_P),    intent(in)   :: kappa                         !< The cubic's weight.
   integer(I4P), parameter    :: NS = 20_I4P                   !< Steps.
   type(stepper)              :: st                            !< Stepper.
   type(newton_solver)        :: nw                            !< Newton.
   type(box)                  :: bx                            !< Box.
   type(lmm_coefficients)     :: c                             !< bdf-2.
   real(R_P), pointer         :: q(:,:,:,:,:) => null(), us(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:), lev(:,:,:,:,:)
   real(R_P), pointer         :: jac(:,:,:,:,:,:) => null()    !< The blocks (device).
   real(R_P), allocatable     :: h(:,:,:,:,:)                  !< Host copy of a field.
   real(R_P)                  :: yref(NC,NCELL), yold(NC,NCELL), ynew(NC,NCELL), t, gam, err, ymax
   integer(I4P)               :: n, k, it, itmax, ierr, ub(5)
   logical                    :: last
   character(5)               :: lay

   last = layout == LAYOUT_V_LAST
   lay = merge('last ', 'first', last)
   bx = box_interior(layout, NC, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   ub = bx%hi
   call dev_alloc(fptr_dev=q, ubounds=ub, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[ub, NC], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   allocate(h(ub(1),ub(2),ub(3),ub(4),ub(5)))
   c = lmm('bdf-2')
   call nw%initialize(NEWTON_BLOCK, atol=1.e-14_R_P, rtol=1.e-13_R_P)
   call st%initialize('bdf-2', FORM_MULTISTEP, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=ub, iterations=2_I4P)
   ! the history U^{-1} and q = U^0: the exact solution plus 0.1
   yold = g(-DT) + 0.1_R_P ; yref = g(0._R_P) + 0.1_R_P
   call st%history_view(lev, 1_I4P)
   call to_field(yold, h) ; call dev_memcpy_to_device(dst=lev, src=h)
   call st%resume_history(DT)
   call to_field(yref, h) ; call dev_memcpy_to_device(dst=q, src=h)
   t = 0._R_P ; itmax = 0
   do n=1, NS
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(k)) then
            us => q
         else ! the implicit stage: Newton from U^n
            call st%stage_state_view(us)
            call st%explicit_part_view(e)
            gam = DT * st%stage_gamma(k)
            call selah_copy(bx, q, us)
            call nw%start
            do
               call relax_residual(last, t + DT, kappa, us, r)
               call relax_jacobian(last, t + DT, kappa, us, jac)
               if (nw%converged(nw%update(bx, gam, e, r, us, jac=jac))) exit
            enddo
            itmax = max(itmax, nw%iterations)
         endif
         call relax_residual(last, t + st%stage_time(k) * DT, kappa, us, r)
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      ! the reference step: y = E + gamma R(y), E = a_1 y^n + a_2 y^{n-1}, solved by the test's own Newton
      ynew = host_step(c%a(1) * yref + c%a(2) * yold, DT * c%b(0), t + DT, kappa, yref)
      yold = yref ; yref = ynew
      t = t + DT
   enddo
   call dev_memcpy_from_device(dst=h, src=q)
   err = 0._R_P ; ymax = maxval(abs(yref))
   do n=1, NCELL
      do k=1, NC
         if (last) then
            err = max(err, abs(h(1,n,1,1,k) - yref(k,n)))
         else
            err = max(err, abs(h(k,n,1,1,1) - yref(k,n)))
         endif
      enddo
   enddo
   err = err / ymax
   print '(A,F3.1,A,ES10.2,A,I2)', '        bdf-2 relaxation, components '//lay//', kappa = ', kappa, &
         ': error against the reference step', err, ', Newton iterations per step at most', itmax
   if (kappa == 0._R_P) then
      call check(err <= 1.e-12_R_P, 'relaxation ('//lay//'): the closed-form BDF step within 1e-12')
      call check(itmax <= 4, 'relaxation ('//lay//'): at most 4 iterations per step, lambda dt up to 1e4')
   else
      call check(err <= 1.e-12_R_P, 'relaxation, cubic: the reference Newton''s step within 1e-12')
      call check(itmax <= 6, 'relaxation, cubic: at most 6 iterations per step')
   endif
   call st%destroy
   call dev_free(q) ; call dev_free(jac)
   endsubroutine relaxation

   subroutine prothero_robinson
   !< am-1, the diagonal form: against the closed-form trapezoid step.
   real(R_P), parameter       :: LAMBDA = 1.e4_R_P             !< lambda dt = 100.
   integer(I4P), parameter    :: NS = 100_I4P                  !< Steps.
   type(stepper)              :: st                            !< Stepper.
   type(newton_solver)        :: nw                            !< Newton.
   type(box)                  :: bx                            !< Box.
   real(R_P), pointer         :: q(:,:,:,:,:) => null(), yp(:,:,:,:,:) => null(), rp(:,:,:,:,:) => null()
   real(R_P), pointer         :: us(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:)
   real(R_P)                  :: h(1,4,1,1,1), t, gam, uref, err
   integer(I4P)               :: n, k, itmax, ierr

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 4_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=yp, ubounds=bx%hi, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=rp, ubounds=bx%hi, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call nw%initialize(NEWTON_DIAGONAL, atol=1.e-14_R_P, rtol=1.e-13_R_P)
   call st%initialize('am-1', FORM_MULTISTEP, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=2_I4P)
   h = 0._R_P ; call dev_memcpy_to_device(dst=q, src=h)
   t = 0._R_P ; uref = 0._R_P ; itmax = 0 ; err = 0._R_P
   do n=1, NS
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, DT, q)
         call st%rhs_register_view(r)
         if (st%stage_state_is_q(k)) then
            us => q
         else
            call st%stage_state_view(us)
            call st%explicit_part_view(e)
            gam = DT * st%stage_gamma(k)
            call selah_copy(bx, q, us)
            call nw%start
            do
               call pr_residual(LAMBDA, t + DT, us, r)
               call nw%perturb(bx, us, yp)
               call pr_residual(LAMBDA, t + DT, yp, rp)
               if (nw%converged(nw%update(bx, gam, e, r, us, rp=rp, yp=yp))) exit
            enddo
            itmax = max(itmax, nw%iterations)
         endif
         call pr_residual(LAMBDA, t + st%stage_time(k) * DT, us, r)
         call st%end_stage(k, bx, DT, q)
      enddo
      call st%finish_step(bx, DT, q)
      ! the trapezoid's closed-form step (cookbook_implicit's Newton)
      uref = (uref + 0.5_R_P * DT * (-LAMBDA * (uref - sin(t)) + cos(t)) + &
              0.5_R_P * DT * (LAMBDA * sin(t + DT) + cos(t + DT))) / (1._R_P + 0.5_R_P * DT * LAMBDA)
      t = t + DT
      call dev_memcpy_from_device(dst=h, src=q)
      err = max(err, maxval(abs(h - uref)))
   enddo
   print '(A,ES10.2,A,I2)', '        am-1 Prothero-Robinson, lambda dt = 100, diagonal: largest error', err, &
         ', iterations per step at most', itmax
   call check(err <= 1.e-12_R_P, 'Prothero-Robinson: the diagonal form gives the closed-form trapezoid within 1e-12')
   call check(itmax <= 4, 'Prothero-Robinson: at most 4 iterations per step')
   call st%destroy
   call dev_free(q) ; call dev_free(yp) ; call dev_free(rp)
   endsubroutine prothero_robinson

   pure function g(t) result(y)
   !< The relaxation's equilibrium g_v = cos(t + v), every cell.
   real(R_P), intent(in) :: t            !< Time.
   real(R_P)             :: y(NC,NCELL)  !< Equilibrium.
   integer(I4P)          :: v            !< Component.

   do v=1, NC
      y(v,:) = cos(t + v)
   enddo
   endfunction g

   function host_step(ex, gam, t, kappa, y0) result(y)
   !< The reference: y = ex + gam R(y, t) per cell, Newton with the exact Jacobian to 1e-15 (one 3 x 3 solve per cell
   !< and iteration: a single one when kappa = 0, the closed form).
   real(R_P), intent(in) :: ex(NC,NCELL), gam, t, kappa, y0(NC,NCELL) !< E, gamma, time, cubic, first guess.
   real(R_P)             :: y(NC,NCELL)  !< Solution.
   real(R_P)             :: m(NC,NC), f(NC), d(NC), lam
   integer(I4P)          :: n, v, w, it

   y = y0
   do n=1, NCELL
      lam = 10._R_P**(n - 1) / DT
      do it=1, 50
         d = y(:,n) - cos(t + [(real(v, R_P), v=1, NC)])
         f = y(:,n) - ex(:,n) - gam * (-lam * matmul(B, d + kappa * d**3) - sin(t + [(real(v, R_P), v=1, NC)]))
         do w=1, NC
            m(:,w) = gam * lam * B(:,w) * (1._R_P + 3._R_P * kappa * d(w)**2)
            m(w,w) = m(w,w) + 1._R_P
         enddo
         f = solve3(m, f)
         y(:,n) = y(:,n) - f
         if (maxval(abs(f)) <= 1.e-15_R_P * maxval(abs(y(:,n)))) exit
      enddo
   enddo
   endfunction host_step

   pure function solve3(m, f) result(x)
   !< x = m^{-1} f by Cramer's rule (3 x 3): independent of the solver's elimination.
   real(R_P), intent(in) :: m(3,3), f(3) !< Matrix, right-hand side.
   real(R_P)             :: x(3)         !< Solution.
   real(R_P)             :: det          !< Determinant.

   det = m(1,1) * (m(2,2) * m(3,3) - m(2,3) * m(3,2)) - m(1,2) * (m(2,1) * m(3,3) - m(2,3) * m(3,1)) + &
         m(1,3) * (m(2,1) * m(3,2) - m(2,2) * m(3,1))
   x(1) = (f(1) * (m(2,2) * m(3,3) - m(2,3) * m(3,2)) - m(1,2) * (f(2) * m(3,3) - m(2,3) * f(3)) + &
           m(1,3) * (f(2) * m(3,2) - m(2,2) * f(3))) / det
   x(2) = (m(1,1) * (f(2) * m(3,3) - m(2,3) * f(3)) - f(1) * (m(2,1) * m(3,3) - m(2,3) * m(3,1)) + &
           m(1,3) * (m(2,1) * f(3) - f(2) * m(3,1))) / det
   x(3) = (m(1,1) * (m(2,2) * f(3) - f(2) * m(3,2)) - m(1,2) * (m(2,1) * f(3) - f(2) * m(3,1)) + &
           f(1) * (m(2,1) * m(3,2) - m(2,2) * m(3,1))) / det
   endfunction solve3

   subroutine to_field(y, h)
   !< The host values y(v, cell) into a field of the test's layout (the components first or last: h's shape tells).
   real(R_P), intent(in)    :: y(NC,NCELL)       !< Values.
   real(R_P), intent(inout) :: h(:,:,:,:,:)      !< Field.
   integer(I4P)             :: n                 !< Cell.

   do n=1, NCELL
      if (size(h, 1) == NC) then
         h(:,n,1,1,1) = y(:,n)
      else
         h(1,n,1,1,:) = y(:,n)
      endif
   enddo
   endsubroutine to_field

   subroutine relax_residual(last, t, kappa, y, r)
   !< R_v = -lambda B (d + kappa d^3) - sin(t + v), d = y - g, per cell.
   logical,   intent(in)    :: last                 !< Components last.
   real(R_P), intent(in)    :: t, kappa             !< Time, cubic.
   real(R_P), intent(in)    :: y(1:,1:,1:,1:,1:)    !< State.
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)    !< Residual.
   real(R_P)                :: s, d, lam            !< Sum, deviation, rate.
   integer(I4P)             :: n, v, w              !< Counters.

   !$acc parallel loop independent DEVICEVAR(y, r) private(s, d, lam, v, w)
   !$omp OMPLOOP DEVICEPTR(y, r) private(s, d, lam, v, w)
   do n=1, NCELL
      lam = 10._R_P**(n - 1) / DT
      !$acc loop seq
      do v=1, NC
         s = 0._R_P
         !$acc loop seq
         do w=1, NC
            if (last) then
               d = y(1,n,1,1,w) - cos(t + w)
            else
               d = y(w,n,1,1,1) - cos(t + w)
            endif
            s = s + B(v,w) * (d + kappa * d**3)
         enddo
         if (last) then
            r(1,n,1,1,v) = -lam * s - sin(t + v)
         else
            r(v,n,1,1,1) = -lam * s - sin(t + v)
         endif
      enddo
   enddo
   endsubroutine relax_residual

   subroutine relax_jacobian(last, t, kappa, y, jac)
   !< The blocks dR_v/dy_w = -lambda B_vw (1 + 3 kappa d_w^2), per cell.
   logical,   intent(in)    :: last                    !< Components last.
   real(R_P), intent(in)    :: t, kappa                !< Time, cubic.
   real(R_P), intent(in)    :: y(1:,1:,1:,1:,1:)       !< State.
   real(R_P), intent(inout) :: jac(1:,1:,1:,1:,1:,1:)  !< Blocks.
   real(R_P)                :: d, lam                  !< Deviation, rate.
   integer(I4P)             :: n, v, w                 !< Counters.

   !$acc parallel loop independent DEVICEVAR(y, jac) private(d, lam, v, w)
   !$omp OMPLOOP DEVICEPTR(y, jac) private(d, lam, v, w)
   do n=1, NCELL
      lam = 10._R_P**(n - 1) / DT
      !$acc loop seq
      do w=1, NC
         if (last) then
            d = y(1,n,1,1,w) - cos(t + w)
         else
            d = y(w,n,1,1,1) - cos(t + w)
         endif
         !$acc loop seq
         do v=1, NC
            if (last) then
               jac(1,n,1,1,v,w) = -lam * B(v,w) * (1._R_P + 3._R_P * kappa * d**2)
            else
               jac(v,n,1,1,1,w) = -lam * B(v,w) * (1._R_P + 3._R_P * kappa * d**2)
            endif
         enddo
      enddo
   enddo
   endsubroutine relax_jacobian

   subroutine pr_residual(lambda, t, y, r)
   !< Prothero–Robinson, R = -lambda (y - sin t) + cos t, every cell.
   real(R_P), intent(in)    :: lambda, t            !< Rate, time.
   real(R_P), intent(in)    :: y(1:,1:,1:,1:,1:)    !< State.
   real(R_P), intent(inout) :: r(1:,1:,1:,1:,1:)    !< Residual.
   integer(I4P)             :: n                    !< Cell.

   !$acc parallel loop independent DEVICEVAR(y, r)
   !$omp OMPLOOP DEVICEPTR(y, r)
   do n=1, size(y, 2)
      r(1,n,1,1,1) = -lambda * (y(1,n,1,1,1) - sin(t)) + cos(t)
   enddo
   endsubroutine pr_residual
endprogram selah_test_newton
