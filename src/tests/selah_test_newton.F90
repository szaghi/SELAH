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
!<+ **Every block kernel width (#15 3.1).** One update of 2 cells for each block size of an instance and at its
!<  bounds (1 to 5 exact, 6 and 8 of the class 8, 9 and 16 of the class 16), both layouts, a block whose (1,1) entry
!<  of I - gam J is about 0, so that the elimination must pivot: the test's own elimination with partial pivoting, the
!<  same operations, within 1e-13 (R4P: 1e-4).
!<+ **The fully implicit step (#17 2.2).** newton_firk_update for every scheme of FIRK_SCHEMES, every block size of an
!<  instance and at its bounds (as above), both layouts, dt = 1/2, 2 cells: the correction dZ against the coupled
!<  sm x sm system (A^-1/dt x I - I x J) dZ = F - (A^-1/dt x I) Z solved in the test (A^-1 from the typed A, Gaussian
!<  elimination with partial pivoting), within 1e-13 of max |dZ| (R4P: 1e-4), and dmax = max |dZ| / (atol + rtol |Y|)
!<  within the same; J's first column grows with v (the complex block pivots) and, for 3 stages, J_11 = gam/dt (the
!<  real block's (1,1) entry is 0: it must pivot).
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

call widths(LAYOUT_V_FIRST)
call widths(LAYOUT_V_LAST)
block
   integer(I4P) :: k
   do k=1, size(FIRK_SCHEMES)
      if (registers_needed(trim(FIRK_SCHEMES(k)), FORM_FULLY_IMPLICIT) > 9_I4P) cycle ! the four-stage step: #19 2.2
      call firk_widths(LAYOUT_V_FIRST, trim(FIRK_SCHEMES(k)))
      call firk_widths(LAYOUT_V_LAST, trim(FIRK_SCHEMES(k)))
   enddo
endblock

if (failures > 0) error stop 'selah_test_newton: failed'
print '(A)', 'selah_test_newton: ok'

contains
   subroutine widths(layout)
   !< One block update per block size, against the test's own elimination with partial pivoting (#15 3.1).
   integer(I4P), intent(in) :: layout
   integer(I4P), parameter  :: SIZES(9) = [1, 2, 3, 4, 5, 6, 8, 9, 16], NCL = 2_I4P
   real(R_P),    parameter  :: GAM = 0.7_R_P
   type(newton_solver)      :: nw
   type(box)                :: bx
   real(R_P), pointer       :: y(:,:,:,:,:)=>null(), e(:,:,:,:,:)=>null(), r(:,:,:,:,:)=>null()
   real(R_P), pointer       :: jac(:,:,:,:,:,:)=>null()
   real(R_P), allocatable   :: hy(:,:,:,:,:), he(:,:,:,:,:), hr(:,:,:,:,:), hj(:,:,:,:,:,:), m(:,:), d(:)
   real(R_P)                :: dmax, err, t, p, pm
   integer(I4P)             :: i, n, c, v, w, l, piv, ierr, ub(5)
   logical                  :: last

   last = layout == LAYOUT_V_LAST
   call nw%initialize(NEWTON_BLOCK)
   do i=1, size(SIZES)
      n = SIZES(i)
      bx = box_interior(layout, n, NCL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
      ub = bx%hi
      allocate(hy(ub(1),ub(2),ub(3),ub(4),ub(5)), he(ub(1),ub(2),ub(3),ub(4),ub(5)), hr(ub(1),ub(2),ub(3),ub(4),ub(5)))
      allocate(hj(ub(1),ub(2),ub(3),ub(4),ub(5),n), m(n,n), d(n))
      do c=1, NCL ; do v=1, n
         call put(hy, last, c, v, 1._R_P + 0.1_R_P * v + 0.01_R_P * c)
         call put(he, last, c, v, 0.5_R_P - 0.05_R_P * v)
         call put(hr, last, c, v, 0.2_R_P * v - 0.3_R_P * c)
         do w=1, n ! column 1 grows with v, and m(1,1) = 1 - gam J_11 is about 0 (n > 1): the elimination must pivot
            t = merge(-2._R_P * v, (v - w + 0.3_R_P * mod(v * w, 3)) / real(n, R_P), w == 1)
            if (v == 1 .and. w == 1 .and. n > 1) t = 1._R_P / GAM
            if (last) then
               hj(1,c,1,1,v,w) = t
            else
               hj(v,c,1,1,1,w) = t
            endif
         enddo
      enddo ; enddo
      call dev_alloc(fptr_dev=y, ubounds=ub, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=e, ubounds=ub, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=r, ubounds=ub, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=jac, ubounds=[ub, n], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_memcpy_to_device(dst=y, src=hy) ; call dev_memcpy_to_device(dst=e, src=he)
      call dev_memcpy_to_device(dst=r, src=hr) ; call dev_memcpy_to_device(dst=jac, src=hj)
      dmax = nw%update(bx, GAM, e, r, y, jac=jac)
      err = 0._R_P
      do c=1, NCL ! the reference: the same elimination on the host
         do v=1, n
            d(v) = get(hy, last, c, v) - get(he, last, c, v) - GAM * get(hr, last, c, v)
            do w=1, n
               if (last) then ; m(v,w) = -GAM * hj(1,c,1,1,v,w) ; else ; m(v,w) = -GAM * hj(v,c,1,1,1,w) ; endif
            enddo
            m(v,v) = m(v,v) + 1._R_P
         enddo
         do l=1, n - 1
            piv = l ; pm = abs(m(l,l))
            do v=l + 1, n
               if (abs(m(v,l)) > pm) then
                  piv = v ; pm = abs(m(v,l))
               endif
            enddo
            if (piv /= l) then
               do w=l, n
                  t = m(l,w) ; m(l,w) = m(piv,w) ; m(piv,w) = t
               enddo
               t = d(l) ; d(l) = d(piv) ; d(piv) = t
            endif
            do v=l + 1, n
               p = m(v,l) / m(l,l)
               do w=l + 1, n
                  m(v,w) = m(v,w) - p * m(l,w)
               enddo
               d(v) = d(v) - p * d(l)
            enddo
         enddo
         do v=n, 1, -1
            t = d(v)
            do w=v + 1, n
               t = t - m(v,w) * d(w)
            enddo
            d(v) = t / m(v,v)
         enddo
         do v=1, n
            call put(he, last, c, v, get(hy, last, c, v) - d(v)) ! the expected iterate
         enddo
      enddo
      call dev_memcpy_from_device(dst=hy, src=y)
      do c=1, NCL ; do v=1, n
         err = max(err, abs(get(hy, last, c, v) - get(he, last, c, v)) / abs(get(he, last, c, v)))
      enddo ; enddo
#if defined _R_P_IS_R4P
      call check(err <= 1.e-4_R_P, 'block width '//trim(str(n))//' ('//merge('last ', 'first', last)// &
                 '): the reference within 1e-4')
#else
      call check(err <= 1.e-13_R_P, 'block width '//trim(str(n))//' ('//merge('last ', 'first', last)// &
                 '): the reference within 1e-13')
#endif
      call dev_free(y) ; call dev_free(e) ; call dev_free(r) ; call dev_free(jac)
      deallocate(hy, he, hr, hj, m, d)
   enddo
   endsubroutine widths

   subroutine firk_widths(layout, scheme)
   !< One fully implicit step per block size against the coupled sm x sm system solved in the test (#17 2.2).
   integer(I4P), intent(in) :: layout
   character(*), intent(in) :: scheme
   integer(I4P), parameter  :: SIZES(9) = [1, 2, 3, 4, 5, 6, 8, 9, 16], NCL = 2_I4P
   real(R_P),    parameter  :: H = 0.5_R_P, ATOL = 1.e-6_R_P, RTOL = 1.e-4_R_P
   type(butcher_tableau)    :: bt
   type(box)                :: bx
   real(R_P), pointer       :: z(:,:,:,:,:,:)=>null(), r(:,:,:,:,:,:)=>null(), y(:,:,:,:,:,:)=>null()
   real(R_P), pointer       :: jac(:,:,:,:,:,:)=>null()
   real(R_P), allocatable   :: hz(:,:,:,:,:,:), hz0(:,:,:,:,:,:), hr(:,:,:,:,:,:), hy(:,:,:,:,:,:), hj(:,:,:,:,:,:)
   real(R_P), allocatable   :: ainv(:,:), big(:,:), rhs(:), e(:)
   real(R_P)                :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES), ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES), gam
   real(R_P)                :: alp(FIRK_MAX_STAGES/2), bet(FIRK_MAX_STAGES/2), dmax, dref, err, scl, x
   integer(I4P)             :: i, n, c, v, w, ii, jj, s, nn, ierr, ub(5), ro, co
   logical                  :: last, ok

   last = layout == LAYOUT_V_LAST
   bt = butcher(scheme)
   s = bt%stages
   call firk_transformation(scheme, t, ti, gam, alp, bet, ok)
   allocate(ainv(s,s), e(s))
   do jj=1, s
      e = 0._R_P ; e(jj) = 1._R_P
      ainv(:,jj) = e
      call solve_dense(bt%a, ainv(:,jj))
   enddo
   do i=1, size(SIZES)
      n = SIZES(i)
      nn = s * n
      bx = box_interior(layout, n, NCL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
      ub = bx%hi
      allocate(hz(ub(1),ub(2),ub(3),ub(4),ub(5),s), hr(ub(1),ub(2),ub(3),ub(4),ub(5),s), hy(ub(1),ub(2),ub(3),ub(4),ub(5),s))
      allocate(hj(ub(1),ub(2),ub(3),ub(4),ub(5),n), big(nn,nn), rhs(nn))
      do c=1, NCL ; do v=1, n
         do jj=1, s
            call put6(hz, last, c, v, jj, 0.01_R_P * v - 0.02_R_P * jj + 0.003_R_P * c)
            call put6(hr, last, c, v, jj, 0.3_R_P * jj - 0.1_R_P * v + 0.05_R_P * c)
            call put6(hy, last, c, v, jj, 1._R_P + 0.1_R_P * v + 0.01_R_P * jj)
         enddo
         do w=1, n ! column 1 grows with v (the complex block pivots); J_11 = gam/dt zeroes the real block's (1,1)
            x = merge(-10._R_P * v, (v - w + 0.3_R_P * mod(v * w, 3)) / real(n, R_P), w == 1)
            if (v == 1 .and. w == 1 .and. n > 1 .and. s == 3) x = gam / H
            if (last) then ; hj(1,c,1,1,v,w) = x ; else ; hj(v,c,1,1,1,w) = x ; endif
         enddo
      enddo ; enddo
      hz0 = hz
      call dev_alloc(fptr_dev=z, ubounds=[ub, s], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=r, ubounds=[ub, s], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=y, ubounds=[ub, s], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=jac, ubounds=[ub, n], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
      call dev_memcpy_to_device(dst=z, src=hz) ; call dev_memcpy_to_device(dst=r, src=hr)
      call dev_memcpy_to_device(dst=y, src=hy) ; call dev_memcpy_to_device(dst=jac, src=hj)
      dmax = newton_firk_update(bx, s, H, t, ti, gam, alp, bet, z, r, y, jac, atol=ATOL, rtol=RTOL)
      call dev_memcpy_from_device(dst=hz, src=z)
      err = 0._R_P ; dref = 0._R_P
      do c=1, NCL ! the reference: (A^-1/dt x I - I x J) dZ = F - (A^-1/dt x I) Z, unknowns ordered (stage, component)
         big = 0._R_P
         do ii=1, s
            do v=1, n
               ro = (ii - 1_I4P) * n + v
               rhs(ro) = get6(hr, last, c, v, ii)
               do jj=1, s
                  rhs(ro) = rhs(ro) - ainv(ii,jj) / H * get6(hz0, last, c, v, jj)
                  big(ro,(jj - 1_I4P) * n + v) = ainv(ii,jj) / H
               enddo
               do w=1, n
                  co = (ii - 1_I4P) * n + w
                  if (last) then ; x = hj(1,c,1,1,v,w) ; else ; x = hj(v,c,1,1,1,w) ; endif
                  big(ro,co) = big(ro,co) - x
               enddo
            enddo
         enddo
         call solve_dense(big, rhs)
         scl = maxval(abs(rhs))
         do ii=1, s
            do v=1, n
               x = rhs((ii - 1_I4P) * n + v)
               err = max(err, abs(get6(hz, last, c, v, ii) - get6(hz0, last, c, v, ii) - x) / scl)
               dref = max(dref, abs(x) / (ATOL + RTOL * abs(get6(hy, last, c, v, ii))))
            enddo
         enddo
      enddo
      err = max(err, abs(dmax - dref) / dref)
#if defined _R_P_IS_R4P
      call check(ok .and. err <= 1.e-4_R_P, scheme//', fully implicit step, block width '//trim(str(n))//' ('// &
                 merge('last ', 'first', last)//'): the coupled system within 1e-4')
#else
      call check(ok .and. err <= 1.e-13_R_P, scheme//', fully implicit step, block width '//trim(str(n))//' ('// &
                 merge('last ', 'first', last)//'): the coupled system within 1e-13')
#endif
      call dev_free(z) ; call dev_free(r) ; call dev_free(y) ; call dev_free(jac)
      deallocate(hz, hz0, hr, hy, hj, big, rhs)
   enddo
   endsubroutine firk_widths

   subroutine solve_dense(m0, x)
   !< m0 x = b (b in x on entry) by Gaussian elimination with partial pivoting.
   real(R_P), intent(in)    :: m0(:,:)
   real(R_P), intent(inout) :: x(:)
   real(R_P)                :: m(size(x),size(x)), f, tmp
   integer(I4P)             :: nn, ii, jj, p

   nn = size(x) ; m = m0
   do jj=1, nn
      p = jj - 1_I4P + maxloc(abs(m(jj:nn,jj)), dim=1)
      if (p /= jj) then
         m([jj,p],:) = m([p,jj],:)
         tmp = x(jj) ; x(jj) = x(p) ; x(p) = tmp
      endif
      do ii=jj+1, nn
         f = m(ii,jj) / m(jj,jj)
         m(ii,jj:) = m(ii,jj:) - f * m(jj,jj:)
         x(ii) = x(ii) - f * x(jj)
      enddo
   enddo
   do jj=nn, 1, -1
      x(jj) = (x(jj) - sum(m(jj,jj+1:) * x(jj+1:))) / m(jj,jj)
   enddo
   endsubroutine solve_dense

   subroutine put6(a, last, c, v, k, x)
   !< put for register k of a rank-6 field.
   real(R_P),    intent(inout) :: a(:,:,:,:,:,:)
   logical,      intent(in)    :: last
   integer(I4P), intent(in)    :: c, v, k
   real(R_P),    intent(in)    :: x
   if (last) then ; a(1,c,1,1,v,k) = x ; else ; a(v,c,1,1,1,k) = x ; endif
   endsubroutine put6

   real(R_P) function get6(a, last, c, v, k)
   !< The value put6 stores.
   real(R_P),    intent(in) :: a(:,:,:,:,:,:)
   logical,      intent(in) :: last
   integer(I4P), intent(in) :: c, v, k
   if (last) then ; get6 = a(1,c,1,1,v,k) ; else ; get6 = a(v,c,1,1,1,k) ; endif
   endfunction get6

   subroutine put(a, last, c, v, x)
   !< Component v of cell c (dimension 2) of a 2-cell field: a(1, c, 1, 1, v) components last, a(v, c, 1, 1, 1) first.
   real(R_P),    intent(inout) :: a(:,:,:,:,:)
   logical,      intent(in)    :: last
   integer(I4P), intent(in)    :: c, v
   real(R_P),    intent(in)    :: x
   if (last) then ; a(1,c,1,1,v) = x ; else ; a(v,c,1,1,1) = x ; endif
   endsubroutine put

   real(R_P) function get(a, last, c, v)
   !< The value put stores.
   real(R_P),    intent(in) :: a(:,:,:,:,:)
   logical,      intent(in) :: last
   integer(I4P), intent(in) :: c, v
   if (last) then ; get = a(1,c,1,1,v) ; else ; get = a(v,c,1,1,1) ; endif
   endfunction get

   function str(n) result(s)
   integer(I4P), intent(in) :: n
   character(8)             :: s
   write(s, '(I0)') n
   endfunction str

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
