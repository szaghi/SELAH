!run check_install check_install
program check_install
!< Check an install of SELAH: a scheme of the catalogue, and one step of du/dt = -u taken by hand with its tableau.
use selah
implicit none
type(butcher_tableau) :: bt      ! the Butcher tableau of a scheme
real(R_P)             :: u, dt   ! the state and the time step
real(R_P)             :: k(3)    ! the stage derivatives (ssp-33 has three stages)
integer(I4P)          :: i

bt = butcher(SCHEME_SSP_33)
print '(A,I0,A,I0,A,L1)', 'ssp-33: stages ', bt%stages, ', order ', bt%order, ', explicit ', is_explicit(bt)
print '(A,I0)', 'decimal digits of R_P: ', precision(1._R_P)
u  = 1._R_P
dt = 0.1_R_P
do i=1, bt%stages
   k(i) = -(u + dt * sum(bt%a(i,1:i-1) * k(1:i-1)))   ! the stage derivative f(U_i), U_i = u + dt sum_j a_ij k_j
enddo
u = u + dt * sum(bt%b * k)
print '(A,F9.7)', 'one step, dt = 0.1: u = ', u
print '(A,F9.7)', 'exact:     exp(-0.1) = ', exp(-dt)
print '(A,ES8.2)', 'error (third order, about dt**4/24): ', abs(u - exp(-dt))
endprogram check_install
