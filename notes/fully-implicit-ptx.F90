!< The per-cell device footprint of the two solves of #14 step 4.1's fully implicit stage system (a design, not in the
!< library): one simplified-Newton solve per cell, (a) the dense sm x sm block I - h A (x) J, (b) Butcher's transformed
!< pair, gamma/h I - J (real) and (alpha + i beta)/h I - J (complex), m x m each; s = 3 (Radau IIA), M components.
!< Compiled for the A30's architecture, its registers and stack read from ptxas:
!<   nvfortran -acc -gpu=cc80,ptxinfo -Mpreprocess -DM=2 -c notes/fully-implicit-ptx.F90   (and -DM=5)
module fully_implicit_ptx
implicit none
integer, parameter :: R8 = selected_real_kind(15, 307), S = 3
contains
   subroutine solve_block(n, h, a, jac, rhs)
   !< (a): per cell, (I - h A (x) J) x = rhs, Gaussian elimination in the thread's own sm x sm array.
   integer,  intent(in)    :: n
   real(R8), intent(in)    :: h, a(S,S), jac(M,M,n)
   real(R8), intent(inout) :: rhs(S*M,n)
   real(R8)                :: big(S*M,S*M), x(S*M), f
   integer                 :: c, i, j, k, p, q
   !$acc parallel loop gang vector copyin(a, jac) copy(rhs) private(big, x)
   do c=1, n
      do j=1, S
         do i=1, S
            do q=1, M
               do p=1, M
                  big((i-1)*M+p,(j-1)*M+q) = -h * a(i,j) * jac(p,q,c)
               enddo
            enddo
         enddo
      enddo
      do p=1, S*M
         big(p,p) = big(p,p) + 1._R8
         x(p) = rhs(p,c)
      enddo
      do k=1, S*M
         do i=k+1, S*M
            f = big(i,k) / big(k,k)
            do j=k, S*M
               big(i,j) = big(i,j) - f * big(k,j)
            enddo
            x(i) = x(i) - f * x(k)
         enddo
      enddo
      do k=S*M, 1, -1
         f = x(k)
         do j=k+1, S*M
            f = f - big(k,j) * x(j)
         enddo
         x(k) = f / big(k,k)
      enddo
      do p=1, S*M
         rhs(p,c) = x(p)
      enddo
   enddo
   endsubroutine solve_block

   subroutine solve_transformed(n, h, gam, alp, bet, jac, rhs)
   !< (b): per cell, (gamma/h I - J) x1 = r1 and ((alpha + i beta)/h I - J) (x2 + i x3) = r2 + i r3.
   integer,  intent(in)    :: n
   real(R8), intent(in)    :: h, gam, alp, bet, jac(M,M,n)
   real(R8), intent(inout) :: rhs(S*M,n)
   real(R8)                :: g1(M,M), x1(M), f
   complex(R8)             :: g2(M,M), x2(M), fc
   integer                 :: c, i, j, k
   !$acc parallel loop gang vector copyin(jac) copy(rhs) private(g1, x1, g2, x2)
   do c=1, n
      do j=1, M
         do i=1, M
            g1(i,j) = -jac(i,j,c) ; g2(i,j) = cmplx(-jac(i,j,c), 0._R8, R8)
         enddo
         g1(j,j) = g1(j,j) + gam / h ; g2(j,j) = g2(j,j) + cmplx(alp, bet, R8) / h
         x1(j) = rhs(j,c) ; x2(j) = cmplx(rhs(M+j,c), rhs(2*M+j,c), R8)
      enddo
      do k=1, M
         do i=k+1, M
            f = g1(i,k) / g1(k,k) ; fc = g2(i,k) / g2(k,k)
            do j=k, M
               g1(i,j) = g1(i,j) - f * g1(k,j) ; g2(i,j) = g2(i,j) - fc * g2(k,j)
            enddo
            x1(i) = x1(i) - f * x1(k) ; x2(i) = x2(i) - fc * x2(k)
         enddo
      enddo
      do k=M, 1, -1
         f = x1(k) ; fc = x2(k)
         do j=k+1, M
            f = f - g1(k,j) * x1(j) ; fc = fc - g2(k,j) * x2(j)
         enddo
         x1(k) = f / g1(k,k) ; x2(k) = fc / g2(k,k)
      enddo
      do j=1, M
         rhs(j,c) = x1(j) ; rhs(M+j,c) = real(x2(j), R8) ; rhs(2*M+j,c) = aimag(x2(j))
      enddo
   enddo
   endsubroutine solve_transformed
endmodule fully_implicit_ptx
