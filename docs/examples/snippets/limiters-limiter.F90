subroutine limit(u, r, tau, limited)
!< The residual of each fluid cell cut so that the forward-Euler state u + tau r stays >= RHO_MIN.
real(R_P),    intent(in)    :: u(1:,0:,0:,0:,1:)
real(R_P),    intent(inout) :: r(1:,0:,0:,0:,1:)
real(R_P),    intent(in)    :: tau
integer(I4P), intent(inout) :: limited
integer(I4P)                :: b, i

do b=1, NB
   do i=1, NI
      if (mask(1,i,1,1,b) >= 0._R_P) cycle                      ! a solid cell: the stepper ignores its residual
      if (u(1,i,1,1,b) + tau * r(1,i,1,1,b) < RHO_MIN) then
         r(1,i,1,1,b) = (RHO_MIN - u(1,i,1,1,b)) / tau           ! the largest decrease the floor allows
         limited = limited + 1
      endif
   enddo
enddo
endsubroutine limit
