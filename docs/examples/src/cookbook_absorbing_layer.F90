!run -s absorbing-layer cookbook_absorbing_layer
program cookbook_absorbing_layer
!< Cookbook, an absorbing layer: a 1-D pulse u_t + u_x = -psi, periodic, absorbed in x > 3/4 by the auxiliary field
!< psi' = sigma u - lambda psi, a companion of the field stepper whose decay the stepper integrates exactly.
use selah
use gideon, only : gideon_fd_d1_c2   ! the space operator: GIDEON's centred first derivative
implicit none
integer(I4P), parameter        :: NC=64, NSTEPS=256                   ! cells, steps to t = 1
real(R_P),    parameter        :: DX=1._R_P/NC, DT=1._R_P/NSTEPS, LAMBDA_DT=50._R_P, KAPPA=40._R_P
real(R_P), allocatable, target :: u(:), psi(:), lam(:), sig(:)
real(R_P), pointer             :: us(:), ps(:), ru(:), rp(:)
type(stepper)                  :: st, sp
type(box)                      :: bx
real(R_P)                      :: e0, d
integer(I4P)                   :: i, k, step, lo, hi

!region setup
allocate(u(0:NC+1), psi(0:NC+1), lam(0:NC+1), sig(0:NC+1))     ! a scalar field, one ghost cell each side
bx = box_interior(lb=[0], ub=[NC+1], ngc=1, components=.false.)
lo = bx%lo(box_dim(bx, 1_I4P)) ; hi = bx%hi(box_dim(bx, 1_I4P))   ! the interior of the field's dimension 1
lam = 0._R_P ; sig = 0._R_P                                      ! outside the layer: no decay, no source
do i=3*NC/4+1, NC                                                 ! the layer, x in (3/4, 1)
   lam(i) = LAMBDA_DT / DT                                        ! lambda dt = 50
   sig(i) = KAPPA * ((i - 0.5_R_P - 3*NC/4) / (NC/4))**2 * lam(i) ! psi relaxes to kappa(x) u: a graded damping
enddo
call st%initialize(SCHEME_SSP_33, FORM_BUTCHER, lb=[0], ub=[NC+1], components=.false.)
call sp%initialize_companion(st, lb=[0], ub=[NC+1], components=.false.)
print '(A,F7.4,A,F5.1)', 'ssp-33: real-axis bound', st%real_axis_bound(), ', lambda dt in the layer', LAMBDA_DT
print '(A,ES9.2,A,ES9.2)', 'explicit stages of the decay need dt <= ', st%real_axis_bound() / maxval(lam), &
      '; dt = ', DT
!endregion setup
u = [(exp(-(((i - 0.5_R_P) * DX - 0.375_R_P) / 0.05_R_P)**2), i=0, NC+1)] ; psi = 0._R_P
e0 = sum(u(lo:hi)**2) * DX
print '(A)', '    t   energy / energy(0)'
do step=1, NSTEPS
   !region step
   call st%begin_step(bx, u) ; call sp%begin_step(bx, psi)
   do k=1, st%stages()
      call st%begin_stage(k, bx, DT, u) ; call sp%begin_stage(k, bx, DT, psi, decay=lam)  ! psi's decay: exact
      call st%stage_state_view(us) ; call sp%stage_state_view(ps)
      call st%rhs_register_view(ru) ; call sp%rhs_register_view(rp)
      us(lo-1) = us(hi) ; us(hi+1) = us(lo)                           ! periodic ghost cells of the stage state
      do i=lo, hi
         call gideon_fd_d1_c2([us(i-1), us(i), us(i+1)], DX, d)
         ru(i) = -d - ps(i)                                            ! central advection, damped by psi
         rp(i) = sig(i) * us(i)                                        ! psi's source alone: no -lambda psi
      enddo
      call st%end_stage(k, bx, DT, u) ; call sp%end_stage(k, bx, DT, psi)
   enddo
   call st%finish_step(bx, DT, u) ; call sp%finish_step(bx, DT, psi, decay=lam)
   !endregion step
   if (mod(step, NSTEPS/8) == 0) print '(F5.3,ES16.3)', step * DT, sum(u(lo:hi)**2) * DX / e0
enddo
print '(A,L1)', 'absorbed, less than 1 % of the energy left at t = 1: ', sum(u(lo:hi)**2) * DX < 1.e-2_R_P * e0
if (sum(u(lo:hi)**2) * DX >= 1.e-2_R_P * e0) error stop 'absorbing layer: the pulse was not absorbed'
call st%destroy ; call sp%destroy
endprogram cookbook_absorbing_layer
