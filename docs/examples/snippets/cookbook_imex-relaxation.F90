integer(I4P), parameter :: NCELL = 4
real(R_P),    parameter :: EPS = 1.e-6_R_P
character(7), parameter :: PAIRS(3) = ['ars-111', 'ars-222', 'ars-343']
type(stepper)           :: st
type(box)               :: bx
real(R_P), allocatable, target :: q(:)
real(R_P), pointer      :: y(:), re(:), ri(:), e(:)
real(R_P)               :: t, dt, g, err(3)
integer(I4P)            :: p, l, n, k

bx = box_interior(lb=[1_I4P], ub=[NCELL], ngc=0_I4P, components=.false.)
allocate(q(NCELL))
print '(A)', 'pair     steps: 10          20          40       order'
do p=1, size(PAIRS)
   do l=1, 3
      call st%initialize(PAIRS(p), FORM_BUTCHER, lb=[1_I4P], ub=[NCELL], components=.false., iterations=0_I4P)
      q = 0._R_P ; t = 0._R_P ; dt = 1._R_P / (10 * 2**(l-1))
      do n=1, 10 * 2**(l-1)
         call st%begin_step(bx, q)
         do k=1, st%stages()
            call st%begin_stage(k, bx, dt, q)
            call st%stage_state_view(y)
            call st%rhs_register_view(re)
            call st%rhs_implicit_register_view(ri)
            g = sin(t + st%stage_time_implicit(k) * dt)           ! the relaxation's target at c^I
            if (st%stage_needs_residual(k)) then                 ! an explicit row: R^I at E_i
               ri = -(y - g) / EPS
            else                                                 ! U = E + gamma R^I(U), in closed form
               call st%explicit_part_view(e)
               y = (e + dt * st%stage_gamma(k) * g / EPS) / (1._R_P + dt * st%stage_gamma(k) / EPS)
            endif
            if (st%stage_needs_explicit_residual(k)) re = cos(t + st%stage_time(k) * dt) ! R^E at c^E
            call st%end_stage(k, bx, dt, q)
         enddo
         call st%finish_step(bx, dt, q)
         t = t + dt
      enddo
      err(l) = maxval(abs(q - sin(t)))
   enddo
   print '(A7,3ES12.3,F8.2)', PAIRS(p), err, log(err(2) / err(3)) / log(2._R_P)
enddo
call st%destroy
