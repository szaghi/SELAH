!run imex imex
program imex_tour
!< Tutorial, chapter 16: an IMEX pair on advection-diffusion: the transport explicit, the diffusion implicit and solved
!< by your own linear solver, at a diffusion number where an explicit scheme diverges.
use selah
use gideon, only : gideon_fd_face_ul1, gideon_fd_d2_c2 ! the space operators: upwind face, centred second derivative
implicit none
integer(I4P), parameter        :: NX=256
real(R_P),    parameter        :: PI=acos(-1._R_P), DX=1._R_P/NX, A=1._R_P, MU=0.5_R_P, TEND=0.1_R_P
character(*), parameter        :: PAIRS(3)=[character(8) :: 'ars-222', 'kc-ark-3', 'kc-ark-4']
real(R_P), allocatable, target :: q(:)
type(box)                      :: bx
type(stepper)                  :: st
real(R_P)                      :: dt, err(3)
integer(I4P)                   :: p, l, n

allocate(q(0:NX+1))
bx = box_interior(lb=[0_I4P], ub=[NX+1], ngc=1_I4P, components=.false.)
dt = TEND / 32                                               ! a Courant number of 0.8
print '(A,F6.1)', 'diffusion number mu dt / dx^2 =', MU * dt / DX**2
!region explicit
call st%initialize('ssp-33', FORM_BUTCHER, lb=[0_I4P], ub=[NX+1], components=.false.)
call initial(q)
do n=1, 10
   call st%begin_step(bx, q)
   do p=1, st%stages()
      call st%begin_stage(p, bx, dt, q)
      call explicit_stage(st, p)
      call st%end_stage(p, bx, dt, q)
   enddo
   call st%finish_step(bx, dt, q)
enddo
print '(A,F6.3,A,ES10.2)', 'ssp-33, both terms explicit, real-axis bound', st%real_axis_bound(), &
      ': max |u| after 10 steps', maxval(abs(q(1:NX)))
call st%destroy
!endregion explicit
!region orders
print '(A)', 'pair     steps: 32          64          128      order'
do p=1, size(PAIRS)
   do l=1, 3
      call run(PAIRS(p), 32_I4P * 2**(l-1), err(l))       ! to t = 0.1: Courant 0.8, 0.4, 0.2
   enddo
   print '(A8,3ES12.3,F8.2)', PAIRS(p), err, log(err(2) / err(3)) / log(2._R_P)
enddo
!endregion orders

contains
   subroutine run(scheme, nsteps, e)
   !< nsteps steps of the pair to t = TEND, the error against the semi-discrete exact solution, relative.
   character(*), intent(in)  :: scheme
   integer(I4P), intent(in)  :: nsteps
   real(R_P),    intent(out) :: e
   real(R_P), pointer        :: y(:), re(:), ri(:), ex(:)
   real(R_P)                 :: h, exact(NX)
   complex(R_P)              :: lam
   integer(I4P)              :: k, s, i
   !region step
   call st%initialize(scheme, FORM_BUTCHER, lb=[0_I4P], ub=[NX+1], components=.false., iterations=0_I4P)
   call initial(q)
   h = TEND / nsteps
   do s=1, nsteps
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, h, q)
         call st%stage_state_view(y)
         call st%rhs_register_view(re)
         call st%rhs_implicit_register_view(ri)
         if (st%stage_needs_residual(k)) then             ! an explicit row: the diffusion at E_i
            call diffusion(y, ri)
         else                                             ! your solve: (I - gamma mu D2) Y = E, gamma = h a_ii
            call st%explicit_part_view(ex)
            call periodic_solve(h * st%stage_gamma(k) * MU / DX**2, ex, y)
         endif
         if (st%stage_needs_explicit_residual(k)) call transport(y, re) ! the transport at the solved stage
         call st%end_stage(k, bx, h, q)
      enddo
      call st%finish_step(bx, h, q)
   enddo
   !endregion step
   lam = -A * (1._R_P - exp(cmplx(0._R_P, -2*PI*DX, R_P))) / DX - MU * 4._R_P * sin(PI*DX)**2 / DX**2
   do i=1, NX
      exact(i) = aimag(exp(cmplx(0._R_P, 2*PI*(i - 0.5_R_P)*DX, R_P)) * exp(lam * TEND))
   enddo
   e = maxval(abs(q(1:NX) - exact)) / maxval(abs(exact))
   call st%destroy
   endsubroutine run

   subroutine explicit_stage(s, k)
   !< One stage of the explicit scheme on the whole residual, transport plus diffusion.
   type(stepper), intent(inout) :: s
   integer(I4P),  intent(in)    :: k
   real(R_P), pointer           :: y(:), r(:)
   real(R_P)                    :: d(NX)

   call s%stage_state_view(y)
   call s%rhs_register_view(r)
   call diffusion(y, r)
   d = r(1:NX)
   call transport(y, r)
   r(1:NX) = r(1:NX) + d
   endsubroutine explicit_stage

   subroutine initial(u)
   !< u = sin(2 pi x) at the cell centres.
   real(R_P), intent(inout) :: u(0:)
   integer(I4P)             :: i

   u = 0._R_P
   do i=1, NX
      u(i) = sin(2*PI*(i - 0.5_R_P)*DX)
   enddo
   endsubroutine initial

   subroutine fill_ghosts(u)
   !< The periodic boundary.
   real(R_P), intent(inout) :: u(0:)

   u(0) = u(NX) ; u(NX+1) = u(1)
   endsubroutine fill_ghosts

   subroutine transport(u, r)
   !< R^E = -a u_x, upwind: the face values from GIDEON's first-order left face (a > 0).
   real(R_P), intent(inout) :: u(0:)
   real(R_P), intent(inout) :: r(0:)
   real(R_P)                :: fp, fm
   integer(I4P)             :: i

   call fill_ghosts(u)
   do i=1, NX
      call gideon_fd_face_ul1(u(i:i), fp)
      call gideon_fd_face_ul1(u(i-1:i-1), fm)
      r(i) = -A * (fp - fm) / DX
   enddo
   endsubroutine transport

   subroutine diffusion(u, r)
   !< R^I = mu u_xx, GIDEON's centred second derivative.
   real(R_P), intent(inout) :: u(0:)
   real(R_P), intent(inout) :: r(0:)
   real(R_P)                :: d
   integer(I4P)             :: i

   call fill_ghosts(u)
   do i=1, NX
      call gideon_fd_d2_c2(u(i-1:i+1), DX, d)
      r(i) = MU * d
   enddo
   endsubroutine diffusion

   subroutine periodic_solve(c, e, y)
   !< Your solver: (I - c D2) y = e, periodic, a cyclic tridiagonal system (Thomas with the Sherman-Morrison
   !< correction; Numerical Recipes' cyclic). c = h a_ii mu / dx^2.
   real(R_P), intent(in)    :: c
   real(R_P), intent(in)    :: e(0:)
   real(R_P), intent(inout) :: y(0:)
   real(R_P)                :: d, gm, fact, bb(NX), x(NX), u(NX), w(NX)

   d = 1._R_P + 2._R_P * c ; gm = -d
   bb = d ; bb(1) = d - gm ; bb(NX) = d - c * c / gm
   call thomas(bb, c, e(1:NX), x)
   u = 0._R_P ; u(1) = gm ; u(NX) = -c
   call thomas(bb, c, u, w)
   fact = (x(1) - c * x(NX) / gm) / (1._R_P + w(1) - c * w(NX) / gm)
   y(1:NX) = x - fact * w
   endsubroutine periodic_solve

   subroutine thomas(bb, c, rhs, sol)
   !< B sol = rhs, B tridiagonal: bb on the diagonal, -c off it.
   real(R_P), intent(in)  :: bb(:), c, rhs(:)
   real(R_P), intent(out) :: sol(:)
   real(R_P)              :: bet, cp(size(bb))
   integer(I4P)           :: m

   bet = bb(1) ; sol(1) = rhs(1) / bet
   do m=2, size(bb)
      cp(m) = -c / bet
      bet = bb(m) + c * cp(m)
      sol(m) = (rhs(m) + c * sol(m-1)) / bet
   enddo
   do m=size(bb)-1, 1, -1
      sol(m) = sol(m) - cp(m+1) * sol(m+1)
   enddo
   endsubroutine thomas
endprogram imex_tour
