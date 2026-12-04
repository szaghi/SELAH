!run nordsieck-orders cookbook_nordsieck orders
!run nordsieck-adaptive cookbook_nordsieck adaptive
program cookbook_nordsieck
!< Cookbook: the Nordsieck form, Adams and BDF at a fixed order, the step changed between steps.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('orders')   ; call orders
case('adaptive') ; call adaptive
case default     ; error stop 'usage: cookbook_nordsieck orders|adaptive'
endselect

contains
   subroutine orders
   !< y' = -y from 1 over [0, 2], the array started from the exact derivatives at order q, the step alternating
   !< between 0.095 and 0.105 (a change of 10 % at every step): the error at t = 2 of every Adams and BDF order; then
   !< Adams with the step alternating between 0.08 and 0.12 (50 % at every step).
   !region orders
   integer(I4P), parameter :: NCELL = 2
   type(nordsieck_stepper) :: ns
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), hf(:,:,:,:,:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:), e(:,:,:,:,:), z(:,:,:,:,:)
   real(R_P)               :: t, h, err
   integer(I4P)            :: nq, j, k, istep, fam
   real(R_P)               :: dh
   character(5)            :: family

   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NCELL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   allocate(q(1,NCELL,1,1,1), hf(1,NCELL,1,1,1))
   print '(A)', ' family order   l_0           step change   error at t = 2'
   do fam=1, 3
      family = merge(NORDSIECK_ADAMS, NORDSIECK_BDF//'  ', fam /= 2)
      dh = merge(0.02_R_P, 0.005_R_P, fam == 3)                 ! the alternation, +- dh around 0.1
      do nq=1, merge(NORDSIECK_ADAMS_MAX_ORDER, NORDSIECK_BDF_MAX_ORDER, fam /= 2)
         call ns%initialize(trim(family), lb=bx%lb, ub=bx%hi, qmax=nq)
         h = 0.1_R_P ; t = 0._R_P
         q = 1._R_P ; hf = -h                            ! y(0) and h y'(0)
         call ns%start(bx, h, hf, order=nq)
         do j=2, nq                                      ! z_j = h^j y^(j)(0) / j!
            z => ns%column(j)
            z = (-h)**j / product([(real(k, R_P), k=1, j)])
         enddo
         do istep=1, 20
            call ns%set_step(bx, 0.1_R_P + merge(-dh, dh, mod(istep, 2) == 1)) ! the columns rescaled
            h = ns%h
            call ns%begin_step(bx, q)                    ! the Pascal prediction
            do k=1, ns%stages()
               call ns%begin_stage(k, bx)
               y => ns%stage_state()
               if (ns%stage_gamma(k) > 0._R_P) then      ! the implicit stage, y = E + gamma R(y): linear here
                  e => ns%explicit_part()
                  y = e / (1._R_P + h * ns%stage_gamma(k))
               endif
               r => ns%rhs_register()
               r = -y
               call ns%end_stage(k)
            enddo
            call ns%finish_step(bx, q)                   ! the correction
            t = t + h
         enddo
         err = abs(q(1,1,1,1,1) - exp(-t))
         if (err < 1.e-12_R_P) then                     ! round-off: printed so, the same on every machine
            print '(A6,I6,F16.12,A13,A)', trim(family), nq, ns%stage_gamma(2_I4P), &
                  merge('   10 %      ', '   50 %      ', fam /= 3), '  below 1e-12'
         else
            print '(A6,I6,F16.12,A13,ES14.2)', trim(family), nq, ns%stage_gamma(2_I4P), &
                  merge('   10 %      ', '   50 %      ', fam /= 3), err
         endif
         call ns%destroy
      enddo
   enddo
   !endregion orders
   endsubroutine orders
   subroutine adaptive
   !< Variable step and order: Adams on the oscillator y' = v, v' = -y from (1, 0) to t = 10, from order 1 and a step
   !< of 1e-4, at three tolerances: the error follows the tolerance, the order climbs as it tightens.
   !region adaptive
   type(nordsieck_stepper) :: ns
   type(box)               :: bx
   real(R_P), allocatable, target :: q(:,:,:,:,:), hf(:,:,:,:,:)
   real(R_P), pointer      :: y(:,:,:,:,:), r(:,:,:,:,:)
   real(R_P)               :: t, tol, sums(5), h_next, err
   integer(I4P)            :: k, it, q_next, qhi
   logical                 :: accept

   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P) ! (y, v) on one cell
   allocate(q(2,1,1,1,1), hf(2,1,1,1,1))
   print '(A)', '   tol      error at t = 10   steps  rejected  highest order'
   do it=1, 3
      tol = 10._R_P**(-2 * it - 2)
      q(:,1,1,1,1) = [1._R_P, 0._R_P] ; hf(:,1,1,1,1) = 1.e-4_R_P * [0._R_P, -1._R_P] ! h (v, -y)
      call ns%initialize(NORDSIECK_ADAMS, lb=bx%lb, ub=bx%hi)
      call ns%start(bx, 1.e-4_R_P, hf)
      t = 0._R_P ; qhi = 1
      do while (t < 10._R_P - 1.e-12_R_P)
         if (t + ns%h > 10._R_P) call ns%set_step(bx, 10._R_P - t)
         call ns%begin_step(bx, q)
         do k=1, ns%stages()
            call ns%begin_stage(k, bx)
            y => ns%stage_state() ; r => ns%rhs_register()
            r(1,:,:,:,:) = y(2,:,:,:,:) ; r(2,:,:,:,:) = -y(1,:,:,:,:)
            call ns%end_stage(k)
         enddo
         call ns%error_sums(bx, q, tol, tol, sums)     ! with MPI: sums reduced (summed) over the ranks first
         call ns%select(sums, accept, h_next, q_next)  ! accept? and the next step and order
         if (accept) then
            t = t + ns%h
            call ns%finish_step(bx, q)
            qhi = max(qhi, ns%q)
         else
            call ns%reject_step(bx)
         endif
         if (q_next /= ns%q) call ns%set_order(bx, q_next)
         call ns%set_step(bx, h_next)
      enddo
      err = max(abs(q(1,1,1,1,1) - cos(t)), abs(q(2,1,1,1,1) + sin(t)))
      print '(ES8.1,ES14.2,I11,I9,I12)', tol, err, ns%accepted, ns%rejected, qhi
      call ns%destroy
   enddo
   !endregion adaptive
   endsubroutine adaptive
endprogram cookbook_nordsieck
