!run -s limiters limiters
program limiters
!< Tutorial, chapter 11: a positivity limiter inside every stage of ssp-54, at the forward-Euler step of each stage.
use selah
use gideon, only : gideon_fd_d1_c2   ! the space operator: GIDEON's centred first derivative
implicit none
character(*), parameter        :: SCHEME=SCHEME_SSP_54
integer(I4P), parameter        :: NI=16, NB=4, NSTEPS=16
real(R_P),    parameter        :: RHO_MIN=1.e-2_R_P              ! the floor: a density is admissible when >= RHO_MIN
real(R_P), allocatable, target :: q(:,:,:,:,:)
real(R_P), allocatable         :: mask(:,:,:,:,:)
type(stepper)                  :: st
type(box)                      :: bx
real(R_P)                      :: dt, dx, lo(NSTEPS,2)
integer(I4P)                   :: limited(2), step, k, share

dx = 1._R_P / (NI * NB) ; dt = 0.25_R_P / NSTEPS                ! dt = dx: a Courant number of 1
allocate(q(1:1, 0:NI+1, 0:2, 0:2, 1:NB), mask(1:1, 0:NI+1, 0:2, 0:2, 1:NB))
bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, 1_I4P, NB)
!region setup
mask = -1._R_P
mask(:,:,:,:,4) = 1._R_P                                          ! block 4 is solid
call st%initialize(SCHEME, FORM_BUTCHER, lb=lbound(q), ub=ubound(q), masked_q=.true.) ! solid cells of a stage: q^n
!endregion setup
!region fractions
print '(A,*(F7.4))', SCHEME//' f_k =', [(st%stage_euler_fraction(k), k=1, st%stages())]
print '(A,F7.4,A,F9.6)', repeat(' ', len(SCHEME))//' C   =', st%ssp_coefficient(), ',  C max f_k =', &
      st%ssp_coefficient() * maxval([(st%stage_euler_fraction(k), k=1, st%stages())])
!endregion fractions
do share=1, 2
   call advect(share, lo(:,share), limited(share))
enddo
!region result
print '(A,ES9.3)', 'floor RHO_MIN = ', RHO_MIN
print '(A)', 'step   lowest density of the step''s stage states and result'
print '(A)', '       tau_k = f_k dt   tau_k = f_k dt / 2'
do step=1, NSTEPS
   print '(I4,2ES17.3)', step, lo(step,:)
enddo
print '(A,2I17)', 'cells limited', limited
print '(A,L1)', 'tau_k = f_k dt:     every stage state >= RHO_MIN: ', minval(lo(:,1)) >= RHO_MIN * (1._R_P - 1.e-12_R_P)
print '(A,L1)', 'tau_k = f_k dt / 2: a stage state < 0:          ', minval(lo(:,2)) < 0._R_P
if (minval(lo(:,1)) < RHO_MIN * (1._R_P - 1.e-12_R_P)) error stop 'limiters: below the floor at tau_k = f_k dt'
if (minval(lo(:,2)) >= 0._R_P) error stop 'limiters: no negative density at tau_k = f_k dt / 2'
!endregion result
call st%destroy

contains
   subroutine advect(share, lo, limited)
   !< NSTEPS steps of the limited advection, the limiter's step tau_k = f_k dt / share; the lowest density per step.
   integer(I4P), intent(in)  :: share   !< 1: the step the stage takes; 2: half of it.
   real(R_P),    intent(out) :: lo(:)   !< The lowest density of each step's stage states and result.
   integer(I4P), intent(out) :: limited !< Cells the limiter changed, over every stage.
   real(R_P), pointer        :: u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)                 :: tau
   integer(I4P)              :: step, k, b, i

   do b=1, NB                                                     ! a slab of density 1 on block 2, 0.1 elsewhere
      do i=0, NI+1
         q(1,i,:,:,b) = merge(1._R_P, 0.1_R_P, b == 2 .and. i >= 1 .and. i <= NI)
      enddo
   enddo
   limited = 0
   do step=1, NSTEPS
      lo(step) = huge(1._R_P)
      !region step
      call st%begin_step(bx, q, mask=mask)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q, mask=mask)
         if (st%stage_state_is_q(k)) then
            u => q
         else
            u => st%stage_state()
         endif
         r => st%rhs_register()
         lo(step) = min(lo(step), minval(u(1,1:NI,1,1,:)))          ! every cell: the solid ones hold q^n (masked_q)
         call fill_ghosts(u)
         call residual(u, r, dx)
         tau = st%stage_euler_fraction(k) * dt / share              ! the forward-Euler step of stage k
         call limit(u, r, tau, limited)                             ! u + tau r >= RHO_MIN in every fluid cell
         call st%end_stage(k, bx, dt, q, mask=mask)
      enddo
      call st%finish_step(bx, dt, q, mask=mask)
      !endregion step
      lo(step) = min(lo(step), minval(q(1,1:NI,1,1,:)))
   enddo
   endsubroutine advect

   !region limiter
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
   !endregion limiter

   subroutine fill_ghosts(u)
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
   integer(I4P)             :: b
   do b=1, NB
      u(1,0,1,1,b)    = u(1,NI,1,1,1 + modulo(b-2, NB))
      u(1,NI+1,1,1,b) = u(1,1,1,1,1 + modulo(b, NB))
   enddo
   endsubroutine fill_ghosts

   subroutine residual(u, r, dx)
   real(R_P), intent(in)    :: u(1:,0:,0:,0:,1:)
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:)
   real(R_P), intent(in)    :: dx
   integer(I4P)             :: b, i
   real(R_P)                :: d
   do b=1, NB
      do i=1, NI
         call gideon_fd_d1_c2([u(1,i-1,1,1,b), u(1,i,1,1,b), u(1,i+1,1,1,b)], dx, d) ; r(1,i,1,1,b) = -d
      enddo
   enddo
   endsubroutine residual
endprogram limiters
