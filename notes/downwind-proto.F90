!< A prototype for #14 step 4.2 (a design, not in the library): explicit downwind-biased SSP Runge-Kutta schemes,
!< read from notes/downwind-schemes.txt (written by notes/downwind-check.py: the schemes derived there, dw-s-p, and
!< Ruuth & Spiteri's published SSP(s,5), rs-s-p, both in their canonical Shu-Osher form), in the Shu-Osher form
!<   u^(i) = sum_{k<i} alpha_ik u^(k) + dt (beta+_ik L(u^(k)) - beta-_ik L~(u^(k))),
!< L the upwind residual, L~ the caller's downwind one (the contract under design: a second residual per stage).
!< Build and run from the repository root (no library needed):
!<   gfortran -O2 notes/downwind-proto.F90 -o exe/downwind-proto && exe/downwind-proto
!<+ TVD: linear advection u_t + u_x = 0, 200 periodic cells, a square wave; L_j = -(u_j - u_{j-1})/h (forward Euler TVD
!<  for dt <= h), L~_j = -(u_{j+1} - u_j)/h (u - dt L~ TVD for dt <= h): 400 steps at C h keep the total variation
!<  within 1e-12 of its start; the onset of its growth is swept (f C h, f = 1.01 .. 2) and reported.
!<+ Order: the logistic equation y' = y (1 - y), y(0) = 1/2, to t = 2, L = L~ = F: 4 to 64 steps against the exact
!<  solution; the observed order of the last halving whose error stays above 1e-12 (below it, 64 steps of 9 stages
!<  carry rounding of 1e-13), within 0.1 of p.
program downwind_proto
implicit none
integer, parameter :: R8 = selected_real_kind(15, 307), N = 200, SMAX = 10
real(R8)          :: al(SMAX,0:SMAX-1), bp(SMAX,0:SMAX-1), bm(SMAX,0:SMAX-1), c
integer           :: s, p, ios, u
character(len=16) :: name
logical           :: ok

ok = .true.
open(newunit=u, file='notes/downwind-schemes.txt', status='old', action='read')
do
   read(u, *, iostat=ios) name, s, p, c
   if (ios /= 0) exit
   call read_scheme(u, s, al, bp, bm)
   call tvd(name, s, p, c, ok)
   call order(s, p, ok)
enddo
close(u)
if (.not. ok) error stop 'downwind-proto: failed'
print '(A)', 'downwind-proto: ok'

contains
   subroutine read_scheme(u, s, al, bp, bm)
   integer,  intent(in)  :: u, s
   real(R8), intent(out) :: al(SMAX,0:SMAX-1), bp(SMAX,0:SMAX-1), bm(SMAX,0:SMAX-1)
   integer               :: i
   al = 0._R8 ; bp = 0._R8 ; bm = 0._R8
   do i=1, s
      read(u, *) al(i,0:i-1)
      read(u, *) bp(i,0:i-1)
      read(u, *) bm(i,0:i-1)
   enddo
   endsubroutine read_scheme

   subroutine tvd(name, s, p, c, ok)
   !< 400 steps at f C dt_FE: f = 1 must keep the total variation (within 1e-12); the onset of its growth (above 1e-8)
   !< is swept over f = 1.00, 1.01, .., 2.00 and reported (C is sufficient: the data decide where TV first grows).
   character(*), intent(in)    :: name
   integer,      intent(in)    :: s, p
   real(R8),     intent(in)    :: c
   logical,      intent(inout) :: ok
   real(R8)                    :: q(N), tv0, grow, f, onset
   integer                 :: it, l ! not n: Fortran's case-insensitive names would shadow the parameter N
   onset = 0._R8
   do l=0, 100
      f = 1._R8 + 0.01_R8 * l
      q = 0._R8 ; q(N/4:N/2) = 1._R8 ; q(3*N/5:3*N/5+10) = -0.5_R8
      tv0 = total_variation(q)
      grow = 0._R8
      do it=1, 400
         call step_advection(s, f * c / N, q)
         grow = max(grow, total_variation(q) - tv0)
      enddo
      if (l == 0) then
         ok = ok .and. grow <= 1.e-12_R8 * tv0
         print '(A,A,I0,A,I0,A,F9.6,A,ES10.2)', trim(name), ' SSP(', s, ',', p, '), C = ', c, &
               ': TV growth at C dt_FE ', grow
      elseif (grow > 1.e-8_R8 * tv0) then
         onset = f
         exit
      endif
   enddo
   if (onset > 0._R8) then
      print '(A,F5.2,A)', '   TV first grows at ', onset, ' C dt_FE'
   else
      print '(A)', '   TV does not grow up to 2 C dt_FE on this problem'
   endif
   endsubroutine tvd

   subroutine step_advection(s, dt, q)
   !< One step on u_t + u_x = 0, h = 1/N, periodic.
   integer,  intent(in)    :: s
   real(R8), intent(in)    :: dt
   real(R8), intent(inout) :: q(N)
   real(R8)                :: st(N,0:SMAX), lu(N,0:SMAX-1), ld(N,0:SMAX-1)
   integer                 :: i, k
   st(:,0) = q
   do i=1, s
      lu(:,i-1) = -(st(:,i-1) - cshift(st(:,i-1), -1)) * N
      ld(:,i-1) = -(cshift(st(:,i-1), 1) - st(:,i-1)) * N
      st(:,i) = 0._R8
      do k=0, i-1
         st(:,i) = st(:,i) + al(i,k) * st(:,k) + dt * (bp(i,k) * lu(:,k) - bm(i,k) * ld(:,k))
      enddo
   enddo
   q = st(:,s)
   endsubroutine step_advection

   pure function total_variation(q) result(tv)
   real(R8), intent(in) :: q(N)
   real(R8)             :: tv
   tv = sum(abs(q - cshift(q, -1)))
   endfunction total_variation

   subroutine order(s, p, ok)
   integer, intent(in)    :: s, p
   logical, intent(inout) :: ok
   real(R8)               :: e(5), y, ob
   integer                :: k, nsteps, m
   do k=1, 5
      nsteps = 4 * 2**(k - 1)
      y = 0.5_R8
      do m=1, nsteps
         call step_logistic(s, 2._R8 / nsteps, y)
      enddo
      e(k) = abs(y - 1._R8 / (1._R8 + exp(-2._R8)))
   enddo
   ob = 0._R8
   do k=2, 5
      if (e(k) > 1.e-12_R8) ob = log(e(k-1) / e(k)) / log(2._R8)
   enddo
   print '(A,5ES10.2,A,F7.3)', '   logistic, 4 to 64 steps:', e, '  order', ob
   ok = ok .and. abs(ob - p) <= 0.1_R8
   endsubroutine order

   subroutine step_logistic(s, dt, y)
   integer,  intent(in)    :: s
   real(R8), intent(in)    :: dt
   real(R8), intent(inout) :: y
   real(R8)                :: st(0:SMAX), fk(0:SMAX-1)
   integer                 :: i
   st(0) = y
   do i=1, s
      fk(i-1) = st(i-1) * (1._R8 - st(i-1))
      st(i) = sum(al(i,0:i-1) * st(0:i-1)) + dt * sum((bp(i,0:i-1) - bm(i,0:i-1)) * fk(0:i-1))
   enddo
   y = st(s)
   endsubroutine step_logistic
endprogram downwind_proto
