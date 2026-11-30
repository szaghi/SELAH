subroutine residual(u, p, ru, rp, explicit)
!< u' = -u_x - psi; psi' = sigma u - explicit * lambda psi (explicit = 0 when the stepper integrates the decay).
real(R_P), intent(in)    :: u(1:,0:,0:,0:,1:), p(1:,0:,0:,0:,1:)
real(R_P), intent(inout) :: ru(1:,0:,0:,0:,1:), rp(1:,0:,0:,0:,1:)
real(R_P), intent(in)    :: explicit
integer(I4P)             :: b, i
real(R_P)                :: d

do b=1, NB
   do i=1, NI
      call gideon_fd_d1_c2([u(1,i-1,1,1,b), u(1,i,1,1,b), u(1,i+1,1,1,b)], dx, d)
      ru(1,i,1,1,b) = -d - p(1,i,1,1,b)
      rp(1,i,1,1,b) = sig(1,i,1,1,b) * u(1,i,1,1,b) - explicit * lam(1,i,1,1,b) * p(1,i,1,1,b)
   enddo
enddo
endsubroutine residual
