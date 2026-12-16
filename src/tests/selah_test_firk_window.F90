!< SELAH test: the iteration window of the fully implicit Runge–Kutta schemes (#17, steps 1.2 and 2.1).

#include "fundal.H"
program selah_test_firk_window
!< SELAH test: the iteration window of the fully implicit Runge–Kutta schemes (#17, steps 1.2 and 2.1).
!<
!< Every scheme of FIRK_SCHEMES, on u' = lambda u per cell (8 cells, 2 ghost cells each side, u^n = 0.5 ... 0.92), a
!< rank-5 field of one component, the caller solving the coupled stages exactly:
!<+ **The form.** registers_needed(FORM_FULLY_IMPLICIT) = 3s (and -1 for an explicit scheme and a DIRK, whose stages
!<  are not coupled); stages() = s, stage_time(i) = c_i, stage_weight(i) = b_i; state_aliases_q() and
!<  stage_state_is_q false (the Y_i have their registers).
!<+ **The views.** After begin_step every stage_increment(i) is associated and zero in the box (the first guess), and
!<  stage_state(i) and rhs_register(i) are null outside a window and associated inside it; stage_state() without i is
!<  null (no stage window).
!<+ **The window builds the states.** The first window's Y_i are q (Z = 0) in every cell of the box; the test writes
!<  the exact Z of the linear stages, Y = (I - z A)^-1 1 u^n per cell (z = lambda dt, Gaussian elimination in the
!<  test), into stage_increment(i) and lambda Y_i into rhs_register(i), closes it, and a second window's Y_i are
!<  q + Z_i bit for bit.
!<+ **The update.** finish_step gives R(z) u^n, R the scheme's Padé approximant of e^z computed from its closed form
!<  (Gauss: (s, s); Radau IIA: (s - 1, s); Lobatto IIIC: (s - 2, s)), not from the tableau, at z = -1/2, -10 and -1e6,
!<  within 64 eps (u^n + sum_i |d_i Z_i|) per cell (R4P: 4e-6): Gauss's update d = A^-T b, the stiffly accurate
!<  schemes' Z_s.
!<+ **Ghost cells.** The ghost cells of q, filled with sentinels, are untouched.
!<+ **The typed transformations** (#17, 2.1). firk_transformation(scheme) gives T, T^-1 and Lambda's gam, alp, bet with
!<  T^-1 A^-1 T = Lambda (A^-1 by Gaussian elimination in the test, from the typed A) and T T^-1 = I within 64 eps
!<  max|Lambda| (R4P too: every value typed with 40 digits), bet > 0, and ok false for a name that is not a FIRK.
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
integer(I4P), parameter :: M = 8, NG = 2
real(R_P),    parameter :: SQ = -777._R_P
real(R_P)               :: tol  !< Tolerance, in units of the cell's scale.
integer(I4P)            :: n    !< Scheme.

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
tol = 64._R_P * epsilon(1._R_P)
if (R_P /= R8P) tol = 4.e-6_R_P
call check(registers_needed(SCHEME_SSP_54, FORM_FULLY_IMPLICIT) == -1_I4P .and. &
           registers_needed('alexander-3', FORM_FULLY_IMPLICIT) == -1_I4P, &
           'an explicit scheme and a DIRK have no fully implicit form (registers_needed = -1)')
do n=1, size(FIRK_SCHEMES)
   call window(trim(FIRK_SCHEMES(n)), -0.5_R_P)
   call window(trim(FIRK_SCHEMES(n)), -10._R_P)
   call window(trim(FIRK_SCHEMES(n)), -1.e6_R_P)
   ! the four-stage transformations (12 registers) enter with #19 2.1
   if (registers_needed(trim(FIRK_SCHEMES(n)), FORM_FULLY_IMPLICIT) <= 9_I4P) call transformation(trim(FIRK_SCHEMES(n)))
enddo
block
   real(R_P) :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES), ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES), gam
   real(R_P) :: alp(FIRK_MAX_STAGES/2), bet(FIRK_MAX_STAGES/2)
   logical   :: ok
   call firk_transformation('radau-iia-x', t, ti, gam, alp, bet, ok)
   call check(.not. ok .and. all(t == 0._R_P) .and. all(bet == 0._R_P), &
              'firk_transformation of a name that is not a FIRK: ok false, every value zero')
endblock
if (failures > 0) error stop 'selah_test_firk_window: failed'
print '(A)', 'selah_test_firk_window: ok'

contains
   subroutine window(scheme, z)
   !< One step of u' = lambda u, z = lambda dt, through two iteration windows with the exact stages.
   character(*), intent(in) :: scheme !< Scheme.
   real(R_P),    intent(in) :: z      !< lambda dt.
   real(R_P),    parameter  :: DT = 0.1_R_P
   type(stepper)            :: st
   type(box)                :: bx
   type(butcher_tableau)    :: bt
   real(R_P), pointer       :: q(:,:,:,:,:) => null(), p(:,:,:,:,:) => null()
   real(R_P), allocatable   :: hq(:,:,:,:,:), hp(:,:,:,:,:), zex(:,:), yex(:,:), dz(:)
   real(R_P)                :: lam, want, scale
   integer(I4P)             :: s, i, c, ierr, kp, jq
   logical                  :: ok, oky, null_out, null_q

   bt = butcher(scheme)
   s = bt%stages
   lam = z / DT
   call check(registers_needed(scheme, FORM_FULLY_IMPLICIT) == 3_I4P * s .and. &
              registers_needed(scheme, FORM_BUTCHER) == -1_I4P, scheme//': registers_needed = 3s, no Butcher form')
   allocate(hq(1:1,1-NG:M+NG,1:1,1:1,1:1), hp(1:1,1-NG:M+NG,1:1,1:1,1:1), zex(s,M), yex(s,M), dz(s))
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, M+NG, 1_I4P, 1_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P-NG, 1_I4P, 1_I4P, &
                  1_I4P], ierr=ierr)
   bx = box_range([1_I4P, 1_I4P-NG, 1_I4P, 1_I4P, 1_I4P], [1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], [1_I4P, M, 1_I4P, 1_I4P, 1_I4P], &
                  .true.)
   hq = SQ
   do c=1, M
      hq(1,c,1,1,1) = 0.5_R_P + 0.06_R_P * real(c - 1, R_P)
   enddo
   call dev_memcpy_to_device(dst=q, src=hq)
   call st%initialize(scheme, FORM_FULLY_IMPLICIT, lb=[1_I4P, 1_I4P-NG, 1_I4P, 1_I4P, 1_I4P], &
                      ub=[1_I4P, M+NG, 1_I4P, 1_I4P, 1_I4P], iterations=0_I4P)
   ok = st%stages() == s
   do i=1, s
      ok = ok .and. st%stage_time(i) == bt%c(i) .and. st%stage_weight(i) == bt%b(i)
   enddo
   call check(ok .and. .not. st%state_aliases_q() .and. .not. st%stage_state_is_q(1_I4P), &
              scheme//': stages() = s, stage_time(i) = c_i, stage_weight(i) = b_i; the stage states are not q')
   ! the exact stages of the linear problem, per cell: (I - z A) Y = 1 u^n, Z = Y - u^n
   do c=1, M
      call solve_stages(bt%a, z, hq(1,c,1,1,1), yex(:,c))
      zex(:,c) = yex(:,c) - hq(1,c,1,1,1)
   enddo
   call st%begin_step(bx, q)
   ! outside a window: increments associated (zero in the box), states and residuals null
   ok = .true. ; null_out = .not. associated(st%stage_state())
   do i=1, s
      p => st%stage_increment(i)
      ok = ok .and. associated(p)
      if (associated(p)) then
         call dev_memcpy_from_device(dst=hp, src=p)
         ok = ok .and. all(hp(1,1:M,1,1,1) == 0._R_P)
      endif
      null_out = null_out .and. .not. associated(st%stage_state(i)) .and. .not. associated(st%rhs_register(i))
   enddo
   call check(ok, scheme//': after begin_step stage_increment(i) is associated and zero in the box')
   call check(null_out, scheme//': stage_state(i), rhs_register(i) and stage_state() null outside a window')
   ! window 1: Y_i = q; the caller writes the exact Z and the residuals lambda Y_i
   call st%begin_iteration(1_I4P, bx, q)
   oky = .true. ; null_q = .not. associated(st%stage_state())
   do i=1, s
      p => st%stage_state(i)
      oky = oky .and. associated(p) .and. associated(st%rhs_register(i))
      if (associated(p)) then
         call dev_memcpy_from_device(dst=hp, src=p)
         oky = oky .and. all(hp(1,1:M,1,1,1) == hq(1,1:M,1,1,1))
      endif
      p => st%stage_increment(i)
      call dev_memcpy_from_device(dst=hp, src=p)
      hp(1,1:M,1,1,1) = zex(i,:)
      call dev_memcpy_to_device(dst=p, src=hp)
      p => st%rhs_register(i)
      call dev_memcpy_from_device(dst=hp, src=p)
      hp(1,1:M,1,1,1) = lam * yex(i,:)
      call dev_memcpy_to_device(dst=p, src=hp)
   enddo
   call check(oky, scheme//': window 1, every Y_i = q in the box (Z = 0), its residual register associated')
   call check(null_q, scheme//': stage_state() without i is null inside a window')
   call st%end_iteration(1_I4P)
   ! window 2: Y_i = q + Z_i bit for bit
   call st%begin_iteration(2_I4P, bx, q)
   oky = .true.
   do i=1, s
      p => st%stage_state(i)
      call dev_memcpy_from_device(dst=hp, src=p)
      oky = oky .and. all(hp(1,1:M,1,1,1) == hq(1,1:M,1,1,1) + zex(i,:))
   enddo
   call check(oky, scheme//': window 2, every Y_i = q + Z_i bit for bit')
   call st%end_iteration(2_I4P)
   call st%finish_step(bx, DT, q)
   call dev_memcpy_from_device(dst=hp, src=q)
   ! the update's weights, for the rounding scale only: d = A^-T b (e_s for a stiffly accurate tableau)
   call update_weights(bt, dz)
   kp = 0 ; jq = s
   if (scheme(1:5) == 'radau') kp = s - 1_I4P
   if (scheme(1:5) == 'gauss') kp = s
   if (scheme(1:7) == 'lobatto') kp = s - 2_I4P
   ok = .true.
   do c=1, M
      want = pade(kp, jq, z) * hq(1,c,1,1,1)
      scale = hq(1,c,1,1,1) + sum(abs(dz * zex(:,c)))
      ok = ok .and. abs(hp(1,c,1,1,1) - want) <= tol * scale
   enddo
   write(*, '(A,ES9.2,A)') '        '//scheme//' at z = ', z, ': the update against the closed-form Pade approximant'
   call check(ok, scheme//': finish_step gives R(z) u^n, R the Pade approximant of the family (64 eps of the scale)')
   call check(all(hp(1,1-NG:0,1,1,1) == SQ) .and. all(hp(1,M+1:M+NG,1,1,1) == SQ), &
              scheme//': the ghost cells of q are untouched')
   call st%destroy
   call dev_free(q)
   endsubroutine window

   subroutine transformation(scheme)
   !< T^-1 A^-1 T = Lambda and T T^-1 = I for the typed transformation of one scheme (#17, 2.1).
   character(*), intent(in) :: scheme !< Scheme.
   type(butcher_tableau)    :: bt
   real(R_P)                :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES), ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES), gam, err, ide
   real(R_P)                :: alp(FIRK_MAX_STAGES/2), bet(FIRK_MAX_STAGES/2)
   real(R_P)                :: lam(FIRK_MAX_STAGES,FIRK_MAX_STAGES), e(FIRK_MAX_STAGES)
   real(R_P), allocatable   :: ainv(:,:), r(:,:)
   integer(I4P)             :: s, jj, o, k
   logical                  :: ok

   bt = butcher(scheme)
   s = bt%stages
   call firk_transformation(scheme, t, ti, gam, alp, bet, ok)
   allocate(ainv(s,s), r(s,s))
   do jj=1, s
      e = 0._R_P ; e(jj) = 1._R_P
      call solve_lin(bt%a, e(1:s), ainv(:,jj))
   enddo
   lam = 0._R_P
   if (mod(s, 2_I4P) == 1_I4P) lam(1,1) = gam ! the real eigenvalue first, then the pairs (#19, 0.1)
   do k=1, s / 2_I4P
      o = mod(s, 2_I4P) + 2_I4P * (k - 1_I4P)
      lam(o+1,o+1) = alp(k) ; lam(o+1,o+2) = bet(k) ; lam(o+2,o+1) = -bet(k) ; lam(o+2,o+2) = alp(k)
   enddo
   r = matmul(ti(1:s,1:s), matmul(ainv, t(1:s,1:s))) - lam(1:s,1:s)
   err = maxval(abs(r)) / maxval(abs(lam))
   r = matmul(t(1:s,1:s), ti(1:s,1:s))
   do jj=1, s
      r(jj,jj) = r(jj,jj) - 1._R_P
   enddo
   ide = maxval(abs(r))
   call check(ok .and. all(bet(1:s/2) > 0._R_P) .and. err <= 64._R_P * epsilon(1._R_P) .and. &
              ide <= 64._R_P * epsilon(1._R_P) .and. &
              all(t(s+1:,:) == 0._R_P) .and. all(t(:,s+1:) == 0._R_P), &
              scheme//': the typed T^-1 A^-1 T = Lambda and T T^-1 = I within 64 eps (bet > 0)')
   endsubroutine transformation

   pure subroutine solve_stages(a, z, u, y)
   !< (I - z A) y = 1 u by Gaussian elimination with partial pivoting.
   real(R_P), intent(in)  :: a(:,:) !< A.
   real(R_P), intent(in)  :: z      !< lambda dt.
   real(R_P), intent(in)  :: u      !< u^n.
   real(R_P), intent(out) :: y(:)   !< Stage values.
   real(R_P)              :: m(size(y),size(y)), f
   integer(I4P)           :: s, ii, jj, p

   s = size(y)
   m = -z * a
   do ii=1, s
      m(ii,ii) = m(ii,ii) + 1._R_P
   enddo
   y = u
   do jj=1, s
      p = jj - 1_I4P + maxloc(abs(m(jj:s,jj)), dim=1)
      if (p /= jj) then
         m([jj,p],:) = m([p,jj],:)
         y([jj,p]) = y([p,jj])
      endif
      do ii=jj+1, s
         f = m(ii,jj) / m(jj,jj)
         m(ii,jj:) = m(ii,jj:) - f * m(jj,jj:)
         y(ii) = y(ii) - f * y(jj)
      enddo
   enddo
   do jj=s, 1, -1
      y(jj) = (y(jj) - sum(m(jj,jj+1:) * y(jj+1:))) / m(jj,jj)
   enddo
   endsubroutine solve_stages

   pure subroutine update_weights(bt, d)
   !< d = A^-T b: e_s when the last row of A is b, else the solve.
   type(butcher_tableau), intent(in)  :: bt   !< Tableau.
   real(R_P),             intent(out) :: d(:) !< Weights.
   real(R_P)                          :: at(size(d),size(d))
   integer(I4P)                       :: s

   s = size(d)
   if (all(bt%a(s,:) == bt%b)) then
      d = 0._R_P ; d(s) = 1._R_P
      return
   endif
   at = transpose(bt%a)
   call solve_lin(at, bt%b, d)
   endsubroutine update_weights

   pure subroutine solve_lin(m0, b, x)
   !< m0 x = b by Gaussian elimination with partial pivoting.
   real(R_P), intent(in)  :: m0(:,:), b(:)
   real(R_P), intent(out) :: x(:)
   real(R_P)              :: m(size(x),size(x)), f
   integer(I4P)           :: s, ii, jj, p

   s = size(x) ; m = m0 ; x = b
   do jj=1, s
      p = jj - 1_I4P + maxloc(abs(m(jj:s,jj)), dim=1)
      if (p /= jj) then
         m([jj,p],:) = m([p,jj],:)
         x([jj,p]) = x([p,jj])
      endif
      do ii=jj+1, s
         f = m(ii,jj) / m(jj,jj)
         m(ii,jj:) = m(ii,jj:) - f * m(jj,jj:)
         x(ii) = x(ii) - f * x(jj)
      enddo
   enddo
   do jj=s, 1, -1
      x(jj) = (x(jj) - sum(m(jj,jj+1:) * x(jj+1:))) / m(jj,jj)
   enddo
   endsubroutine solve_lin

   pure function pade(k, j, z) result(r)
   !< The (k, j) Padé approximant of e^z: P_k(z) / Q_j(z), P_k(z) = sum_{i<=k} (k+j-i)! k! / ((k+j)! i! (k-i)!) z^i,
   !< Q_j(z) = P_j(-z) with k and j exchanged (Hairer & Wanner II, IV.3).
   integer(I4P), intent(in) :: k, j !< Degrees.
   real(R_P),    intent(in) :: z    !< Argument.
   real(R_P)                :: r    !< Value.
   real(R_P)                :: pn, qd
   integer(I4P)             :: i

   pn = 0._R_P ; qd = 0._R_P
   do i=0, k
      pn = pn + fact(k + j - i) * fact(k) / (fact(k + j) * fact(i) * fact(k - i)) * z**i
   enddo
   do i=0, j
      qd = qd + fact(k + j - i) * fact(j) / (fact(k + j) * fact(i) * fact(j - i)) * (-z)**i
   enddo
   r = pn / qd
   endfunction pade

   pure function fact(n) result(f)
   !< n! as a real.
   integer(I4P), intent(in) :: n
   real(R_P)                :: f
   integer(I4P)             :: i

   f = 1._R_P
   do i=2, n
      f = f * real(i, R_P)
   enddo
   endfunction fact
endprogram selah_test_firk_window
