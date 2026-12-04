!run initial-step cookbook_initial_step
program cookbook_initial_step
!< Step control: the starting step of an embedded pair, measured by the stepper, chosen by the controller.
use selah
implicit none
integer(I4P), parameter :: M=4                               ! 4 cells of u' = u (1 - u), u(0) = 0.2, ..., 0.8
real(R_P),    parameter :: TOL=1.e-6_R_P                     ! atol = rtol = TOL
type(stepper)           :: st
type(box)               :: bx
type(butcher_tableau)   :: bt
type(step_controller)   :: ctl
real(R_P), allocatable, target :: u(:)
real(R_P), pointer      :: us(:), r(:)
real(R_P)               :: parts(4), d0, d1, d2, dmax, dsum, h0, dt, emax, esum
integer(I8P)            :: ncells
integer(I4P)            :: k, j

u = [(0.2_R_P * j, j=1, M)]
bx = box_interior(lb=[1_I4P], ub=[M], ngc=0_I4P, components=.false.)
call st%initialize(SCHEME_DOPRI_54, FORM_BUTCHER, lb=[1_I4P], ub=[M], components=.false.)
bt = butcher(SCHEME_DOPRI_54)
call ctl%initialize(CONTROL_PI, bt%embedded_order)
!region start
call st%begin_step(bx, u)                                    ! stage 1 of the first step: its residual F^0
call st%begin_stage(1_I4P, bx, 0._R_P, u)
call st%stage_state_view(us) ; call st%rhs_register_view(r)
r = us * (1._R_P - us)
call st%end_stage(1_I4P, bx, 0._R_P, u)
call st%initial_step_norms(bx, u, TOL, TOL, parts, ncells)  ! reduce parts and ncells over boxes and ranks here
d0 = sqrt(parts(2) / ncells) ; d1 = sqrt(parts(4) / ncells) ! ||q^0||, ||F^0|| (RMS)
h0 = ctl%initial_probe(d0, d1)
call st%initial_step_probe(bx, h0, u)                        ! the probe q^0 + h0 F^0: its residual F^1
call st%stage_state_view(us) ; call st%rhs_register_view(r)
r = us * (1._R_P - us)
call st%initial_step_difference(bx, h0, u, TOL, TOL, dmax, dsum, ncells)
d2 = sqrt(dsum / ncells)                                     ! ||F^1 - F^0|| / h0
dt = ctl%initial_step(h0, d1, d2)
!endregion start
print '(A,3ES10.2)', 'd0, d1, d2: ', d0, d1, d2
print '(A,ES10.2,A,ES10.2)', 'probe step ', h0, ', first step ', dt
call st%begin_step(bx, u)                                    ! the first step: stage 1's F^0 is kept
do k=1, st%stages()
   call st%begin_stage(k, bx, dt, u)
   if (st%stage_needs_residual(k)) then
      if (st%stage_state_is_q(k)) then ; us => u ; else ; call st%stage_state_view(us) ; endif
      call st%rhs_register_view(r)
      r = us * (1._R_P - us)
   endif
   call st%end_stage(k, bx, dt, u)
enddo
call st%step_error(bx, dt, u, TOL, TOL, emax, esum, ncells)
print '(A,ES10.2,A,L2)', 'its scaled error (RMS) ', sqrt(esum / ncells), ', accepted', sqrt(esum / ncells) <= 1._R_P
call st%destroy
endprogram cookbook_initial_step
