subroutine cool(u, h)
!< The exact flow of u' = -k(x) u^2 over h: 1/u grows by k h (Townsend's exact cooling has this form).
real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
real(R_P), intent(in)    :: h
integer(I4P)             :: b, i

do b=1, NB
   do i=1, NI
      u(1,i,1,1,b) = u(1,i,1,1,b) / (1._R_P + kc((b-1)*NI + i) * h * u(1,i,1,1,b))
   enddo
enddo
endsubroutine cool
