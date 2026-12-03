!run schemes-implicit cookbook_implicit table
!run own-step-newton cookbook_implicit newton
program cookbook_implicit
!< Cookbook: the implicit multistep schemes, run by fixed-point stages; a caller's Newton step through stage_gamma.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('table')  ; call table
case('newton') ; call newton
case default   ; error stop 'usage: cookbook_implicit table|newton'
endselect

contains
   subroutine table
   !< The implicit multistep schemes: order, default iterations, registers, and the axis bounds of the converged scheme
   !< and of the step its iterations make.
   !region implicit-table
   type(lmm_coefficients)     :: c, cp
   integer(I4P)               :: k, m
   character(SCHEME_NAME_LEN) :: name

   print '(A)', 'scheme  order  iterations  registers   converged: real   imaginary    iterated: real   imaginary'
   do k=0, AM_MAX_STEPS
      if (k > 3 .and. mod(k, 5) /= 0) cycle                ! a sample: 0, 1, 2, 3, 5, 10, 15
      name = am_name(k)
      if (am_steps(name) /= k) error stop 'implicit: am_steps does not parse am_name'
      c = lmm(trim(name))                                  ! b(0) /= 0: implicit
      cp = multistep_predictor(trim(name))                 ! k = 0: none, the iterations start from U^n
      m = multistep_iterations(trim(name))                 ! the default: the fewest that keep the order
      print '(A6,I7,I12,I11,F18.4,F12.4,F17.4,F12.4)', name, lmm_order(c), m, &
            registers_needed(trim(name), FORM_MULTISTEP), lmm_real_axis_bound(c), lmm_imag_axis_bound(c), &
            fixed_point_real_axis_bound(c, cp, m), fixed_point_imag_axis_bound(c, cp, m)
   enddo
   do k=1, ABM_MAX_STEPS
      if (k > 2 .and. iand(k, k - 1) /= 0) cycle           ! a sample: 1, 2, 4, 8, 16
      name = abm_name(k)
      if (abm_steps(name) /= k) error stop 'implicit: abm_steps does not parse abm_name'
      c = lmm(trim(name))                                  ! the corrector, am-<k-1>, over k levels
      cp = multistep_predictor(trim(name))                 ! ab-<k>: the first iterate
      m = multistep_iterations(trim(name))                 ! 1: the predictor has the order
      print '(A6,I7,I12,I11,F18.4,F12.4,F17.4,F12.4)', name, lmm_order(c), m, &
            registers_needed(trim(name), FORM_MULTISTEP), lmm_real_axis_bound(c), lmm_imag_axis_bound(c), &
            fixed_point_real_axis_bound(c, cp, m), fixed_point_imag_axis_bound(c, cp, m)
   enddo
   do k=1, BDF_MAX_STEPS
      name = bdf_name(k)
      if (bdf_steps(name) /= k) error stop 'implicit: bdf_steps does not parse bdf_name'
      c = lmm(trim(name))                                  ! a(1:k), b(0) = beta, b(1:k) = 0
      cp = multistep_predictor(trim(name))                 ! none: from U^n
      m = multistep_iterations(trim(name))                 ! k
      print '(A6,I7,I12,I11,F18.4,F12.4,F17.4,F12.4)', name, lmm_order(c), m, &
            registers_needed(trim(name), FORM_MULTISTEP), lmm_real_axis_bound(c), lmm_imag_axis_bound(c), &
            fixed_point_real_axis_bound(c, cp, m), fixed_point_imag_axis_bound(c, cp, m)
   enddo
   !endregion implicit-table
   endsubroutine table

   subroutine newton
   !< Prothero–Robinson, u' = -lambda (u - sin t) + cos t, u = sin t, lambda dt = 100: am-1 (the trapezoid) with the
   !< caller's Newton solve in stage 2, against its own fixed-point iterations, which diverge (|gamma lambda| = 50).
   !region newton
   real(R_P), parameter :: LAMBDA = 1.e4_R_P, DT = 0.01_R_P
   type(stepper)        :: st
   type(box)            :: bx
   real(R_P), target    :: q(0:2)                          ! one cell, one ghost cell each side
   real(R_P), pointer   :: r(:), y(:), e(:)
   real(R_P)            :: t, gam
   integer(I4P)         :: n, k, how

   do how=1, 2                                             ! 1: the caller's Newton; 2: the stepper's iterations
      call st%initialize('am-1', FORM_MULTISTEP, lb=[0_I4P], ub=[2_I4P], components=.false., iterations=2_I4P)
      bx = box_interior(lb=[0_I4P], ub=[2_I4P], ngc=1_I4P, components=.false.)
      if (.not. associated(st%explicit_part())) error stop 'newton: E is null' ! null for an explicit scheme
      q = 0._R_P ; t = 0._R_P
      do n=1, 100
         call st%begin_step(bx, q)
         do k=1, st%stages()
            call st%begin_stage(k, bx, DT, q)
            call st%rhs_register_view(r)
            if (st%stage_state_is_q(k)) then
               y => q
            else
               call st%stage_state_view(y)
               if (how == 1) then                          ! solve Y = E + gamma R(Y): linear here, one Newton step
                  call st%explicit_part_view(e)
                  gam = DT * st%stage_gamma(k)
                  y(1) = (e(1) + gam * (LAMBDA * sin(t + DT) + cos(t + DT))) / (1._R_P + gam * LAMBDA)
               endif
            endif
            r(1) = -LAMBDA * (y(1) - sin(t + st%stage_time(k) * DT)) + cos(t + st%stage_time(k) * DT)
            call st%end_stage(k, bx, DT, q)
         enddo
         call st%finish_step(bx, DT, q)
         t = t + DT
         if (abs(q(1)) > 1.e10_R_P) exit
      enddo
      if (how == 1) then
         print '(A,ES10.2)', 'am-1, the caller''s Newton in stage 2: |u - sin t| at t = 1:', abs(q(1) - sin(t))
      else
         print '(A,I4,A)', 'am-1, two fixed-point iterations: |u| > 1e10 after', n, ' steps (|gamma lambda| = 50)'
      endif
      call st%destroy
   enddo
   !endregion newton
   endsubroutine newton
endprogram cookbook_implicit
