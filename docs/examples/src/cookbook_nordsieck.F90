!run nordsieck-orders cookbook_nordsieck orders
program cookbook_nordsieck
!< Cookbook: the Nordsieck form, Adams and BDF at a fixed order, the step changed between steps.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('orders') ; call orders
case default   ; error stop 'usage: cookbook_nordsieck orders'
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
endprogram cookbook_nordsieck
