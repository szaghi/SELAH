function gauss(e, x, qc) result(gmax)
!< max over the cells of |(E_c - E_{c-1})/DX - rho_c - 1|: Gauss's law, the background of charge 1 included.
real(R_P), intent(in) :: e(1:,1:,1:,1:,1:), x(:), qc(:)
real(R_P)             :: gmax, ef(NC), rho(NC)

ef = reshape(e(1,:,1,1,:), [NC])
rho = density(x, qc)
gmax = maxval(abs((ef - cshift(ef, -1)) / DX - rho - 1._R_P))
endfunction gauss
