!run imex-relaxation cookbook_imex relaxation
!run imex-stages cookbook_imex stages
!run imex-multistep cookbook_imex multistep
program cookbook_imex
!< Cookbook: an IMEX pair, a non-stiff term explicit and a stiff relaxation implicit, on the same stages.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('relaxation') ; call relaxation
case('stages')     ; call stages
case('multistep')  ; call multistep
case default       ; error stop 'usage: cookbook_imex relaxation|stages|multistep'
endselect

contains
   subroutine relaxation
   !< y' = cos t - (y - sin t)/eps per cell, eps = 1e-6: the forcing explicit (R^E = cos t), the relaxation implicit
   !< (R^I = -(y - sin t)/eps), its stage equation U = E + gamma R^I(U) solved in closed form. The exact solution is
   !< sin t from y(0) = 0. An explicit scheme needs dt < 2 eps; the pairs take dt = 1/10 .. 1/40, dt/eps = 1e5.
   !region relaxation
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
   !endregion relaxation
   endsubroutine relaxation

   subroutine stages
   !< The stage table of a pair in both modes: per stage, its row's times and weights, and which residual the caller
   !< writes (R^I into rhs_implicit_register(), R^E into rhs_register()). A rank-5 field of one cell; no step is taken
   !< beyond opening each stage.
   !region stages
   type(stepper)      :: st
   type(box)          :: bx
   real(R_P), target  :: q(1,1,1,1,1)
   real(R_P), pointer :: ri(:,:,:,:,:)
   integer(I4P)       :: mode, k

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   q = 1._R_P
   do mode=0, 2, 2                                      ! iterations=0: your solver; 2: fixed-point stages
      call st%initialize('ars-222', FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=mode)
      print '(A,I0,A)', 'ars-222, iterations=', mode, ':'
      print '(A)', '  k   c^E     c^I     b^E     b^I     gamma   writes'
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 1._R_P, q)
         ri => st%rhs_implicit_register()             ! associated inside every stage window of a pair
         if (.not. associated(ri)) error stop 'stages: a pair has an implicit residual register'
         print '(I3,5F8.4,3X,A)', k, st%stage_time(k), st%stage_time_implicit(k), st%stage_weight(k), &
               st%stage_weight_implicit(k), st%stage_gamma(k), &
               trim(merge('R^I  ', 'solve', st%stage_needs_residual(k))// &
                    merge(' R^E', '    ', st%stage_needs_explicit_residual(k)))
         call st%end_stage(k, bx, 1._R_P, q)
      enddo
   enddo
   call st%destroy
   !endregion stages
   endsubroutine stages

   subroutine multistep
   !< The same relaxation by the IMEX multistep schemes (#14 2.6): one implicit stage per step, U = E + gamma R^I(U),
   !< solved in closed form; their start-up steps are an IMEX pair's, driven through the same loop.
   !region multistep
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
   !endregion multistep
   endsubroutine multistep
endprogram cookbook_imex
