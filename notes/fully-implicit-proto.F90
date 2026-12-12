!< A prototype for #14 step 4.1 (a design, not in the library): Radau IIA of 3 stages (order 5) with its coupled stage
!< system solved per cell (a) as one dense sm x sm block and (b) by Butcher's transformation (one real and one complex
!< m x m system), on van der Pol (eps = 1e-6) and Robertson. Build and run (no library needed):
!<   gfortran -O2 notes/fully-implicit-proto.F90 -o exe/fully-implicit-proto && exe/fully-implicit-proto
!< The simplified Newton iteration (J at the step's start), for Z_i = Y_i - y_n:
!<   (a) (I - h A (x) J) dZ = -Z + h (A (x) I) F(y_n + Z),
!<   (b) T^{-1} A^{-1} T = [gamma; alpha, -beta; beta, alpha]: with W = (T^{-1} (x) I) Z the system splits into
!<       (gamma/h I - J) dW_1 = r_1 (real) and ((alpha + i beta)/h I - J) (dW_2 + i dW_3) = r_2 + i r_3 (complex),
!<   r = (T^{-1} (x) I) [-(h A)^{-1} (x) I Z + F]. T and the eigenvalues are computed here from A^{-1}.
program fully_implicit_proto
implicit none
integer, parameter :: R8 = selected_real_kind(15, 307)
integer, parameter :: S = 3
real(R8) :: a(S,S), b(S), c(S), ainv(S,S), t(S,S), ti(S,S), gam, alp, bet
real(R8) :: err(6), err2(6), ref(2), y(2), yb(2), dif
integer  :: k, n
logical  :: ok

call radau_iia(a, b, c)
call inverse3(a, ainv)
call transformation(ainv, t, ti, gam, alp, bet)
print '(A,3F20.15)', 'eigenvalues of A^-1: gamma, alpha, beta =', gam, alp, bet
print '(A,ES10.2)', 'max |T^-1 A^-1 T - [gamma; alpha -beta; beta alpha]| =', block_error(ainv, t, ti, gam, alp, bet)
ok = .true.
! van der Pol, eps = 1e-6, y(0) = (2, -2/3 + 10/81 eps), t in [0, 1/2], fixed steps; the reference with 20480 steps
ref = vdp_run(20480, .false.)
print '(A)', 'van der Pol, eps = 1e-6, t = 1/2:   steps   |y1 - ref|     order    |y2 - ref|     order   max |(a) - (b)|'
do k=1, 6
   n = 2 * 2**(k - 1)
   y = vdp_run(n, .false.) ; yb = vdp_run(n, .true.)
   dif = maxval(abs(y - yb))
   err(k) = abs(y(1) - ref(1))
   err2(k) = abs(y(2) - ref(2))
   if (k == 1) then
      print '(A,I6,ES14.4,10X,ES14.4,10X,ES12.2)', '                                    ', n, err(k), err2(k), dif
   else
      print '(A,I6,ES14.4,F8.3,ES14.4,F8.3,2X,ES12.2)', '                                    ', n, err(k), &
            log(err(k-1) / err(k)) / log(2._R8), err2(k), log(err2(k-1) / err2(k)) / log(2._R8), dif
   endif
   ok = ok .and. dif <= 1.e-10_R8 * maxval(abs(y))
enddo
print '(A,F8.3)', 'observed order on y1 (the last halving above 1e-13):', last_order(err)
ok = ok .and. last_order(err) >= 4.8_R8
call robertson(ok)
if (.not. ok) error stop 'fully-implicit-proto: failed'
print '(A)', 'fully-implicit-proto: ok'

contains
   subroutine radau_iia(a, b, c)
   !< Radau IIA, s = 3, order 5 (Hairer & Wanner II, IV.5, Table 5.6).
   real(R8), intent(out) :: a(S,S), b(S), c(S)
   real(R8)              :: r6
   r6 = sqrt(6._R8)
   a(1,:) = [(88 - 7*r6)/360, (296 - 169*r6)/1800, (-2 + 3*r6)/225]
   a(2,:) = [(296 + 169*r6)/1800, (88 + 7*r6)/360, (-2 - 3*r6)/225]
   a(3,:) = [(16 - r6)/36, (16 + r6)/36, 1._R8/9]
   b = a(3,:) ; c = [(4 - r6)/10, (4 + r6)/10, 1._R8]
   endsubroutine radau_iia

   subroutine inverse3(m, mi)
   real(R8), intent(in)  :: m(3,3)
   real(R8), intent(out) :: mi(3,3)
   real(R8)              :: det
   mi(1,1) = m(2,2)*m(3,3) - m(2,3)*m(3,2) ; mi(1,2) = m(1,3)*m(3,2) - m(1,2)*m(3,3)
   mi(1,3) = m(1,2)*m(2,3) - m(1,3)*m(2,2) ; mi(2,1) = m(2,3)*m(3,1) - m(2,1)*m(3,3)
   mi(2,2) = m(1,1)*m(3,3) - m(1,3)*m(3,1) ; mi(2,3) = m(1,3)*m(2,1) - m(1,1)*m(2,3)
   mi(3,1) = m(2,1)*m(3,2) - m(2,2)*m(3,1) ; mi(3,2) = m(1,2)*m(3,1) - m(1,1)*m(3,2)
   mi(3,3) = m(1,1)*m(2,2) - m(1,2)*m(2,1)
   det = m(1,1)*mi(1,1) + m(1,2)*mi(2,1) + m(1,3)*mi(3,1)
   mi = mi / det
   endsubroutine inverse3

   subroutine transformation(m, t, ti, gam, alp, bet)
   !< The real eigenvalue gamma and the pair alpha +- i beta of m (its characteristic cubic, Newton on the real root),
   !< T = [v_gamma, Re v, Im v] (v for alpha + i beta), so that T^-1 m T = [gamma; alpha, beta; -beta, alpha] up to the
   !< sign of beta, fixed below.
   real(R8), intent(in)  :: m(3,3)
   real(R8), intent(out) :: t(3,3), ti(3,3), gam, alp, bet
   real(R8)              :: p1, p2, p3, x, f, df, q1, q0
   complex(R8)           :: lam, mc(3,3), v(3)
   integer               :: it
   p1 = -(m(1,1) + m(2,2) + m(3,3))                                    ! x^3 + p1 x^2 + p2 x + p3
   p2 = m(1,1)*m(2,2) - m(1,2)*m(2,1) + m(1,1)*m(3,3) - m(1,3)*m(3,1) + m(2,2)*m(3,3) - m(2,3)*m(3,2)
   p3 = -(m(1,1)*(m(2,2)*m(3,3) - m(2,3)*m(3,2)) - m(1,2)*(m(2,1)*m(3,3) - m(2,3)*m(3,1)) + &
          m(1,3)*(m(2,1)*m(3,2) - m(2,2)*m(3,1)))
   x = 3._R8
   do it=1, 100
      f = ((x + p1)*x + p2)*x + p3 ; df = (3*x + 2*p1)*x + p2
      x = x - f / df
   enddo
   gam = x
   q1 = p1 + gam ; q0 = p2 + gam*q1                                     ! deflated: x^2 + q1 x + q0
   alp = -q1 / 2 ; bet = sqrt(q0 - alp*alp)
   t(:,1) = null_vector(cmplx(m, 0._R8, R8), cmplx(gam, 0._R8, R8))
   lam = cmplx(alp, bet, R8)
   mc = cmplx(m, 0._R8, R8)
   v = null_vector_c(mc, lam)
   t(:,2) = real(v, R8) ; t(:,3) = aimag(v)
   call inverse3(t, ti)
   endsubroutine transformation

   function null_vector(m, lam) result(v)
   complex(R8), intent(in) :: m(3,3), lam
   real(R8)                :: v(3)
   complex(R8)             :: w(3)
   w = null_vector_c(m, lam) ; v = real(w, R8) / maxval(abs(real(w, R8)))
   endfunction null_vector

   function null_vector_c(m, lam) result(v)
   !< A null vector of m - lam I: the cross product of two of its rows.
   complex(R8), intent(in) :: m(3,3), lam
   complex(R8)             :: v(3), r1(3), r2(3)
   r1 = m(1,:) ; r1(1) = r1(1) - lam
   r2 = m(2,:) ; r2(2) = r2(2) - lam
   v = [r1(2)*r2(3) - r1(3)*r2(2), r1(3)*r2(1) - r1(1)*r2(3), r1(1)*r2(2) - r1(2)*r2(1)]
   v = v / v(maxloc(abs(v), 1))
   endfunction null_vector_c

   function block_error(m, t, ti, gam, alp, bet) result(e)
   real(R8), intent(in) :: m(3,3), t(3,3), ti(3,3), gam, alp, bet
   real(R8)             :: e, d(3,3)
   d = matmul(ti, matmul(m, t))
   e = max(abs(d(1,1) - gam), abs(d(2,2) - alp), abs(d(3,3) - alp), abs(abs(d(2,3)) - bet), abs(abs(d(3,2)) - bet), &
           abs(d(1,2)), abs(d(1,3)), abs(d(2,1)), abs(d(3,1)))
   endfunction block_error

   function vdp_run(n, transformed) result(y)
   !< n steps of van der Pol over [0, 1/2].
   integer, intent(in) :: n
   logical, intent(in) :: transformed
   real(R8)            :: y(2), h
   integer             :: k
   y = [2._R8, -2._R8/3 + 10._R8/81 * 1.e-6_R8]
   h = 0.5_R8 / n
   do k=1, n
      call radau_step(1, 2, y, h, transformed)
   enddo
   endfunction vdp_run

   subroutine robertson(ok)
   !< Robertson's reactions to t = 40 by geometrically growing steps (h_0 = 1e-6, growth 1.05, then fixed), in both
   !< solves: mass conserved, and y(40) against Hairer & Wanner's reference (Solving ODEs II, IV.10).
   logical, intent(inout) :: ok
   real(R8), parameter    :: YREF(3) = [0.7158270687193587_R8, 9.185534764557e-6_R8, 0.2841637457458767_R8]
   real(R8)               :: y(3), yb(3), tt, h
   integer                :: nsteps
   y = [1._R8, 0._R8, 0._R8] ; yb = y ; tt = 0._R8 ; h = 1.e-6_R8 ; nsteps = 0
   do while (tt < 40._R8 - 1.e-12_R8)
      h = min(h, 40._R8 - tt)
      call radau_step(2, 3, y, h, .false.) ; call radau_step(2, 3, yb, h, .true.)
      tt = tt + h ; nsteps = nsteps + 1
      h = min(1.05_R8 * h, 0.05_R8)
   enddo
   print '(A,I6,A,3ES22.13)', 'Robertson, t = 40, ', nsteps, ' steps:', y
   print '(A,ES10.2,A,ES10.2,A,ES10.2)', '  relative error against the reference', maxval(abs(y - YREF) / YREF), &
         '; |sum - 1|', abs(sum(y) - 1._R8), '; max |(a) - (b)|', maxval(abs(y - yb) / YREF)
   ok = ok .and. maxval(abs(y - YREF) / YREF) < 1.e-6_R8 .and. abs(sum(y) - 1._R8) < 1.e-12_R8 .and. &
        maxval(abs(y - yb) / YREF) < 1.e-9_R8
   endsubroutine robertson

   subroutine radau_step(prob, m, y, h, transformed)
   !< One Radau IIA step by simplified Newton (J at y_n), until the increment is below 1e-14 relative (at most 30).
   integer,  intent(in)    :: prob, m
   real(R8), intent(inout) :: y(m)
   real(R8), intent(in)    :: h
   logical,  intent(in)    :: transformed
   real(R8)                :: z(m,S), fz(m,S), jac(m,m), dz(m,S), big(S*m,S*m), rhs(S*m), w(m,S), r(m,S)
   real(R8)                :: g1(m,m)
   complex(R8)             :: g2(m,m), rc(m), xc(m)
   integer                 :: it, i, j, p, q
   z = 0._R8
   call jacobian(prob, m, y, jac)
   if (.not. transformed) then ! (a): I - h A (x) J, sm x sm
      do i=1, S
         do j=1, S
            big((i-1)*m+1:i*m,(j-1)*m+1:j*m) = -h * a(i,j) * jac
         enddo
      enddo
      do p=1, S*m
         big(p,p) = big(p,p) + 1._R8
      enddo
   else                        ! (b): gamma/h I - J (real), (alpha + i beta)/h I - J (complex)
      g1 = -jac ; g2 = cmplx(-jac, 0._R8, R8)
      do p=1, m
         g1(p,p) = g1(p,p) + gam / h ; g2(p,p) = g2(p,p) + cmplx(alp, bet_sign() * bet, R8) / h
      enddo
   endif
   do it=1, 30
      do i=1, S
         call rhs_f(prob, m, y + z(:,i), fz(:,i))
      enddo
      if (.not. transformed) then
         do i=1, S
            rhs((i-1)*m+1:i*m) = -z(:,i) + h * matmul(fz, a(i,:))
         enddo
         call solve_real(S*m, big, rhs)
         dz = reshape(rhs, [m, S])
      else
         r = matmul(fz - matmul(z, transpose(ainv)) / h, transpose(ti))  ! (T^-1 (x) I)[F - (hA)^-1 Z]
         w(:,1) = r(:,1) ; call solve_real(m, g1, w(:,1))
         rc = cmplx(r(:,2), r(:,3), R8) ; xc = rc ; call solve_complex(m, g2, xc)
         w(:,2) = real(xc, R8) ; w(:,3) = aimag(xc)
         dz = matmul(w, transpose(t))                                     ! (T (x) I) dW
      endif
      z = z + dz
      if (maxval(abs(dz)) <= 1.e-14_R8 * max(1._R8, maxval(abs(y)))) exit
   enddo
   y = y + z(:,S) ! stiffly accurate: y_{n+1} = Y_s
   q = it ; if (q < 0) print *, q
   endsubroutine radau_step

   pure function bet_sign() result(sg)
   !< The sign of beta in T^-1 A^-1 T's (3,2) entry: the complex system reads (alpha + i sg beta)/h I - J.
   real(R8) :: sg, d(3,3)
   d = matmul(ti, matmul(ainv, t))
   sg = sign(1._R8, -d(2,3))
   endfunction bet_sign

   subroutine rhs_f(prob, m, y, f)
   integer,  intent(in)  :: prob, m
   real(R8), intent(in)  :: y(m)
   real(R8), intent(out) :: f(m)
   if (prob == 1) then
      f = [y(2), ((1 - y(1)**2) * y(2) - y(1)) / 1.e-6_R8]
   else
      f = [-0.04_R8*y(1) + 1.e4_R8*y(2)*y(3), 0.04_R8*y(1) - 1.e4_R8*y(2)*y(3) - 3.e7_R8*y(2)**2, 3.e7_R8*y(2)**2]
   endif
   endsubroutine rhs_f

   subroutine jacobian(prob, m, y, jac)
   integer,  intent(in)  :: prob, m
   real(R8), intent(in)  :: y(m)
   real(R8), intent(out) :: jac(m,m)
   if (prob == 1) then
      jac(1,:) = [0._R8, 1._R8]
      jac(2,:) = [(-2*y(1)*y(2) - 1) / 1.e-6_R8, (1 - y(1)**2) / 1.e-6_R8]
   else
      jac(1,:) = [-0.04_R8, 1.e4_R8*y(3), 1.e4_R8*y(2)]
      jac(2,:) = [0.04_R8, -1.e4_R8*y(3) - 6.e7_R8*y(2), -1.e4_R8*y(2)]
      jac(3,:) = [0._R8, 6.e7_R8*y(2), 0._R8]
   endif
   endsubroutine jacobian

   subroutine solve_real(n, m, x)
   !< x = m^-1 x by Gaussian elimination with partial pivoting (m kept).
   integer,  intent(in)    :: n
   real(R8), intent(in)    :: m(n,n)
   real(R8), intent(inout) :: x(n)
   real(R8)                :: w(n,n), f, tmp(n), tx
   integer                 :: i, k, p
   w = m
   do k=1, n
      p = maxloc(abs(w(k:,k)), 1) + k - 1
      tmp = w(k,:) ; w(k,:) = w(p,:) ; w(p,:) = tmp ; tx = x(k) ; x(k) = x(p) ; x(p) = tx
      do i=k+1, n
         f = w(i,k) / w(k,k) ; w(i,k:) = w(i,k:) - f * w(k,k:) ; x(i) = x(i) - f * x(k)
      enddo
   enddo
   do k=n, 1, -1
      x(k) = (x(k) - dot_product(w(k,k+1:), x(k+1:))) / w(k,k)
   enddo
   endsubroutine solve_real

   subroutine solve_complex(n, m, x)
   integer,     intent(in)    :: n
   complex(R8), intent(in)    :: m(n,n)
   complex(R8), intent(inout) :: x(n)
   complex(R8)                :: w(n,n), f, tmp(n), tx
   integer                    :: i, k, p
   w = m
   do k=1, n
      p = maxloc(abs(w(k:,k)), 1) + k - 1
      tmp = w(k,:) ; w(k,:) = w(p,:) ; w(p,:) = tmp ; tx = x(k) ; x(k) = x(p) ; x(p) = tx
      do i=k+1, n
         f = w(i,k) / w(k,k) ; w(i,k:) = w(i,k:) - f * w(k,k:) ; x(i) = x(i) - f * x(k)
      enddo
   enddo
   do k=n, 1, -1
      x(k) = (x(k) - sum(w(k,k+1:) * x(k+1:))) / w(k,k)
   enddo
   endsubroutine solve_complex

   function last_order(e) result(p)
   real(R8), intent(in) :: e(:)
   real(R8)             :: p
   integer              :: k
   p = 0._R8
   do k=2, size(e)
      if (e(k) > 1.e-13_R8) p = log(e(k-1) / e(k)) / log(2._R8)
   enddo
   endfunction last_order
endprogram fully_implicit_proto
