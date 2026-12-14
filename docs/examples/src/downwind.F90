!run downwind downwind
program downwind
!< Stepper reference, downwind stages (#16): Ruuth & Spiteri's SSP(8,5) on u_t + u_x = 0, with the downwind residual
!< F~ on the stage the stepper names, at the scheme's SSP coefficient; then with F on every stage, the mistake.
use selah
use gideon, only : gideon_fv_face_ul1 ! the space operator: GIDEON's first-order face value
implicit none
character(*), parameter        :: SCHEME=SCHEME_SSP_DOWNWIND_85
character(SCHEME_NAME_LEN), parameter :: DW(3) = [character(SCHEME_NAME_LEN) :: SCHEME_SSP_DOWNWIND_75, &
                                                  SCHEME_SSP_DOWNWIND_85, SCHEME_SSP_DOWNWIND_95]
integer(I4P), parameter        :: NI=200, NSTEPS=400
real(R_P), allocatable, target :: q(:,:,:,:,:)
type(stepper)                  :: st
type(box)                      :: bx
real(R_P)                      :: c, growth(2)
integer(I4P)                   :: k, case, s

allocate(q(1:1, 0:NI+1, 0:2, 0:2, 1:1))
bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
!region query
do s=1, size(DW)
   call st%initialize(trim(DW(s)), FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
   print '(A16,A,L2,A,*(L2))', DW(s), ' requires_downwind()', st%requires_downwind(), &
         ';  stage_residual_is_downwind(k)', [(st%stage_residual_is_downwind(k), k=1, st%stages())]
   print '(A16,A,F12.9,A,L2)', '', ' ssp_coefficient() =', st%ssp_coefficient(), &  ! C with F~ on those stages
         ';  one sign per column:', one_sign_columns(st%bt)
   call st%destroy
enddo
!endregion query
call st%initialize(SCHEME, FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
c = st%ssp_coefficient()
do case=1, 2
   growth(case) = advect(case == 1)
enddo
!region result
print '(A,ES9.2)', 'dt = C dx, F~ on its stages:  largest one-step TV growth / TV0 =', growth(1)
print '(A,ES9.2)', 'dt = C dx, F on every stage:  largest one-step TV growth / TV0 =', growth(2)
if (growth(1) > 1.e-12_R_P) error stop 'downwind: the total variation grew with F~'
if (growth(2) <= 1.e-8_R_P) error stop 'downwind: no growth with F on every stage'
!endregion result
call st%destroy

contains
   function advect(down) result(growth)
   !< NSTEPS steps at dt = C dx of a square wave and a bump; the largest one-step growth of the total variation.
   logical, intent(in)  :: down    !< F~ on the downwind stages (else F everywhere).
   real(R_P)            :: growth
   real(R_P), pointer   :: u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)            :: dx, dt, tv0, tv_old, tv_new, fl, fr
   integer(I4P)         :: step, k, i, o

   q = 0._R_P
   do i=1, NI
      if (i >= NI/4 .and. i <= NI/2) q(1,i,1,1,1) = 1._R_P
      if (i >= 3*NI/5 .and. i <= 3*NI/5+10) q(1,i,1,1,1) = -0.5_R_P
   enddo
   dx = 1._R_P / NI ; dt = c * dx
   tv0 = tv() ; tv_old = tv0 ; growth = 0._R_P
   do step=1, NSTEPS
      call st%begin_step(bx, q)
      !region stages
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         if (st%stage_state_is_q(k)) then ; u => q ; else ; u => st%stage_state() ; endif
         r => st%rhs_register()
         u(1,0,1,1,1) = u(1,NI,1,1,1) ; u(1,NI+1,1,1,1) = u(1,1,1,1,1)           ! periodic ghosts
         o = 0                                                                   ! F: the upwind cell's value
         if (down .and. st%stage_residual_is_downwind(k)) o = 1                  ! F~: the downwind cell's
         do i=1, NI                                                              ! flux form, GIDEON's face values
            call gideon_fv_face_ul1(u(1,i-1+o:i-1+o,1,1,1), fl) ; call gideon_fv_face_ul1(u(1,i+o:i+o,1,1,1), fr)
            r(1,i,1,1,1) = -(fr - fl) / dx
         enddo
         call st%end_stage(k, bx, dt, q)
      enddo
      !endregion stages
      call st%finish_step(bx, dt, q)
      tv_new = tv()
      growth = max(growth, (tv_new - tv_old) / tv0)
      tv_old = tv_new
   enddo
   endfunction advect

   function tv() result(v)
   !< Total variation of the periodic cells.
   real(R_P) :: v
   v = abs(q(1,1,1,1,1) - q(1,NI,1,1,1)) + sum(abs(q(1,2:NI,1,1,1) - q(1,1:NI-1,1,1,1)))
   endfunction tv
endprogram downwind
