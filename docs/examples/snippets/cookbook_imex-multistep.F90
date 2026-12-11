integer(I4P), parameter :: NCELL = 4
real(R_P),    parameter :: EPS = 1.e-6_R_P
character(SCHEME_NAME_LEN), parameter :: NAMES(7) = [character(SCHEME_NAME_LEN) :: SCHEME_SBDF_1, SCHEME_SBDF_2, &
                                                     SCHEME_SBDF_3, SCHEME_SBDF_4, SCHEME_CNAB, SCHEME_MCNAB, SCHEME_CNLF]
type(stepper)               :: st
type(box)                   :: bx
type(imex_lmm_coefficients) :: c
real(R_P), allocatable, target :: q(:)
real(R_P), pointer          :: y(:), re(:), ri(:), e(:)
real(R_P)                   :: t, dt, g, err(3)
integer(I4P)                :: s, l, n, k, ms, mr, mi

if (any(NAMES /= IMEX_LMM_SCHEMES)) error stop 'cookbook_imex: the IMEX multistep list'
bx = box_interior(lb=[1_I4P], ub=[NCELL], ngc=0_I4P, components=.false.)
allocate(q(NCELL))
print '(A)', 'scheme  order start-up registers  steps: 10          20          40       order'
do s=1, size(NAMES)
   c = imex_lmm(trim(NAMES(s)))                              ! a, b (R^E), g (R^I) of k steps
   call imex_lmm_history(c, ms, mr, mi)                      ! the levels kept between steps
   do l=1, 3
      call st%initialize(trim(NAMES(s)), FORM_MULTISTEP, lb=[1_I4P], ub=[NCELL], components=.false., iterations=0_I4P)
      q = 0._R_P ; t = 0._R_P ; dt = 1._R_P / (10 * 2**(l-1))
      do n=1, 10 * 2**(l-1)
         call st%begin_step(bx, q)
         do k=1, st%stages()                                 ! the start-up pair's stages, or 2
            call st%begin_stage(k, bx, dt, q)
            if (st%stage_state_is_q(k)) then ; y => q ; else ; call st%stage_state_view(y) ; endif
            call st%rhs_register_view(re)
            call st%rhs_implicit_register_view(ri)
            g = sin(t + st%stage_time_implicit(k) * dt)
            if (st%stage_gamma(k) > 0._R_P .and. .not. st%stage_needs_residual(k)) then ! U = E + gamma R^I(U)
               call st%explicit_part_view(e)
               y = (e + dt * st%stage_gamma(k) * g / EPS) / (1._R_P + dt * st%stage_gamma(k) / EPS)
            endif
            if (st%stage_needs_residual(k)) ri = -(y - g) / EPS
            if (st%stage_needs_explicit_residual(k)) re = cos(t + st%stage_time(k) * dt)
            call st%end_stage(k, bx, dt, q)
         enddo
         call st%finish_step(bx, dt, q)
         t = t + dt
      enddo
      err(l) = maxval(abs(q - sin(t)))
   enddo
   print '(A6,I6,A10,I10,3ES12.3,F8.2)', NAMES(s), c%order, imex_lmm_starter(trim(NAMES(s))), &
         registers_needed(trim(NAMES(s)), FORM_MULTISTEP), err, log(err(2) / err(3)) / log(2._R_P)
enddo
call st%destroy
