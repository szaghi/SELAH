!run -s additive additive
program additive
!< Tutorial, chapter 12: additive splitting of the stepper's advection and the caller's exact cooling, lie and strang.
use selah
use gideon, only : gideon_fd_d1_c2   ! the space operator: GIDEON's centred first derivative
implicit none
integer(I4P), parameter        :: NI=16, NB=4, NLEVELS=5, NREF=4096
real(R_P),    parameter        :: PI=acos(-1._R_P), T_END=0.25_R_P, K0=8._R_P
character(*), parameter        :: SCHEMES(2)=[character(6) :: SCHEME_LIE, SCHEME_STRANG]
real(R_P),    parameter        :: ORDERS(2)=[1._R_P, 2._R_P]
real(R_P), allocatable, target :: q(:,:,:,:,:)
real(R_P), allocatable         :: kc(:), qref(:,:,:,:,:)
type(stepper)                  :: st
type(box)                      :: bx
real(R_P)                      :: dx, err(NLEVELS,2), p(NLEVELS-1,2)
integer(I4P)                   :: s, l, b, i

dx = 1._R_P / (NI * NB)
allocate(q(1:1, 0:NI+1, 0:2, 0:2, 1:NB), kc(NI*NB))
bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, 1_I4P, NB)
do b=1, NB
   do i=1, NI
      kc((b-1)*NI + i) = K0 * sin(PI*((b-1)*NI + i - 0.5_R_P)*dx)**2  ! the cooling rate: 0 at x = 0, K0 at x = 1/2
   enddo
enddo
call reference                                                  ! rk4 on the whole system, NREF steps
call st%initialize(SCHEME_SSP_54, FORM_BUTCHER, lb=lbound(q), ub=ubound(q)) ! the field step
do s=1, 2
   do l=1, NLEVELS
      err(l,s) = split(trim(SCHEMES(s)), 8 * 2**(l-1))
   enddo
   p(:,s) = log(err(1:NLEVELS-1,s) / err(2:NLEVELS,s)) / log(2._R_P)
enddo
!region result
print '(A)', 'steps        dt   error, lie  error, strang'
do l=1, NLEVELS
   print '(I5,ES10.2,2ES13.3)', 8 * 2**(l-1), T_END / (8 * 2**(l-1)), err(l,:)
enddo
print '(A,4F6.2)', 'observed orders, lie:   ', p(:,1)
print '(A,4F6.2)', 'observed orders, strang:', p(:,2)
do s=1, 2
   if (any(abs(p(:,s) - ORDERS(s)) > 0.15_R_P)) error stop 'additive: '//trim(SCHEMES(s))//' off its order'
enddo
print '(A)', 'lie order 1, strang order 2: ok'
!endregion result
call st%destroy

contains
   function split(scheme, nsteps) result(err)
   !< nsteps steps of the composition to T_END; the largest difference from the reference.
   character(*), intent(in) :: scheme
   integer(I4P), intent(in) :: nsteps
   real(R_P)                :: err
   type(additive_splitting) :: sp
   real(R_P)                :: dt, h
   integer(I4P)             :: n, m

   call initial(q)
   dt = T_END / nsteps
   !region split
   call sp%initialize(scheme)                                   ! lie: field, flow; strang: flow/2, field, flow/2
   do n=1, nsteps
      do m=1, sp%substeps()
         h = sp%substep_fraction(m) * dt                        ! the substep's length
         if (sp%substep_operator(m) == OPERATOR_FIELD) then
            call field_step(h)                                  ! one step of the stepper, of length h
         else
            call cool(q, h)                                     ! the caller's flow over h
         endif
      enddo
   enddo
   !endregion split
   err = maxval(abs(q(1,1:NI,1,1,:) - qref(1,1:NI,1,1,:)))
   endfunction split

   !region field
   subroutine field_step(h)
   !< One step of the stepper on the advection alone, of length h.
   real(R_P), intent(in) :: h
   real(R_P), pointer    :: u(:,:,:,:,:), r(:,:,:,:,:)
   integer(I4P)          :: k

   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, h, q)
      u => st%stage_state()
      r => st%rhs_register()
      call fill_ghosts(u)
      call residual(u, r, cooling=.false.)
      call st%end_stage(k, bx, h, q)
   enddo
   call st%finish_step(bx, h, q)
   endsubroutine field_step
   !endregion field

   !region cool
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
   !endregion cool

   subroutine reference
   !< The whole system u' = -u_x - k u^2 with rk4 through the stepper, NREF steps: the reference solution.
   type(stepper)      :: ref
   real(R_P), pointer :: u(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)          :: dt
   integer(I4P)       :: n, k

   call initial(q)
   dt = T_END / NREF
   call ref%initialize(SCHEME_RK4, FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
   do n=1, NREF
      call ref%begin_step(bx, q)
      do k=1, ref%stages()
         call ref%begin_stage(k, bx, dt, q)
         u => ref%stage_state()
         r => ref%rhs_register()
         call fill_ghosts(u)
         call residual(u, r, cooling=.true.)
         call ref%end_stage(k, bx, dt, q)
      enddo
      call ref%finish_step(bx, dt, q)
   enddo
   call ref%destroy
   qref = q
   endsubroutine reference

   subroutine initial(u)
   !< u = 1 + sin(2 pi x)/2: positive, so that the cooling is defined.
   real(R_P), intent(out) :: u(1:,0:,0:,0:,1:)
   integer(I4P)           :: b, i

   u = 0._R_P
   do b=1, NB
      do i=1, NI
         u(1,i,1,1,b) = 1._R_P + 0.5_R_P * sin(2._R_P*PI*((b-1)*NI + i - 0.5_R_P)*dx)
      enddo
   enddo
   endsubroutine initial

   subroutine fill_ghosts(u)
   real(R_P), intent(inout) :: u(1:,0:,0:,0:,1:)
   integer(I4P)             :: b
   do b=1, NB
      u(1,0,1,1,b)    = u(1,NI,1,1,1 + modulo(b-2, NB))
      u(1,NI+1,1,1,b) = u(1,1,1,1,1 + modulo(b, NB))
   enddo
   endsubroutine fill_ghosts

   subroutine residual(u, r, cooling)
   !< r = -u_x (GIDEON's central difference), minus k u^2 when cooling.
   real(R_P), intent(in)    :: u(1:,0:,0:,0:,1:)
   real(R_P), intent(inout) :: r(1:,0:,0:,0:,1:)
   logical,   intent(in)    :: cooling
   integer(I4P)             :: b, i
   real(R_P)                :: d
   do b=1, NB
      do i=1, NI
         call gideon_fd_d1_c2([u(1,i-1,1,1,b), u(1,i,1,1,b), u(1,i+1,1,1,b)], dx, d) ; r(1,i,1,1,b) = -d
         if (cooling) r(1,i,1,1,b) = r(1,i,1,1,b) - kc((b-1)*NI + i) * u(1,i,1,1,b)**2
      enddo
   enddo
   endsubroutine residual
endprogram additive
