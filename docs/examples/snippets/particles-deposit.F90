subroutine deposit(x0, x1, qc, h)
!< H: the charge-conserving current that moves the particles from x0 to x1 in DT (Esirkepov's in 1-D): through
!< face f, q (right(x1, f) - right(x0, f)) / DT. For any displacement below a cell.
real(R_P), intent(in)  :: x0(:), x1(:), qc(:)
real(R_P), intent(out) :: h(1:,1:,1:,1:,1:)
real(R_P)              :: jf(NC)
integer(I4P)           :: j, f

jf = 0._R_P
do j=1, NP
   if (abs(x1(j) - x0(j)) >= DX) error stop 'particles: a displacement of a cell or more'
   do f=floor(min(x0(j), x1(j)) / DX) - 1, floor(max(x0(j), x1(j)) / DX) + 1
      jf(cell(f)) = jf(cell(f)) + qc(j) * (right(x1(j), f) - right(x0(j), f)) / DT
   enddo
enddo
h(1,:,1,1,:) = reshape(jf, [NI, NB])
endsubroutine deposit
