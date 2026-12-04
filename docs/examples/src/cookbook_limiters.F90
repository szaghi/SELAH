!run limiters-fractions cookbook_limiters fractions
!run -s limiters-limit cookbook_limiters limit
program cookbook_limiters
!< Cookbook, a stage limited admissibly: the forward-Euler step of each stage of every SSP scheme; a positivity
!< limiter on ssp-104 in its two registers, at no step, the whole step and the stage's step.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('fractions') ; call fractions
case('limit')     ; call limit_runs
case default      ; error stop 'usage: cookbook_limiters fractions|limit'
endselect

contains
   subroutine fractions
   !< f_k of each stage (the forward-Euler step of its residual, a fraction of dt) and the SSP coefficient C, from the
   !< scheme's Shu–Osher form: max_k f_k = 1/C.
   !region fractions
   type(shu_osher_form) :: so
   integer(I4P)         :: s

   print '(A)', 'scheme       C   1/C   f_k'
   do s=1, size(RK_SCHEMES)
      so = shu_osher(trim(RK_SCHEMES(s)))
      if (so%stages == 0) cycle                                    ! no Shu–Osher form, no guarantee
      if (ssp_coefficient(so) <= 0._R_P) cycle                    ! a form with a negative coefficient (jiang-shu-4)
      print '(A8,2F6.3,2X,*(F6.3))', RK_SCHEMES(s), ssp_coefficient(so), 1 / ssp_coefficient(so), &
            euler_step_fractions(so)
   enddo
   !endregion fractions
   endsubroutine fractions

   subroutine limit_runs
   !< A density slab (1 in [1/4, 1/2), 0.01 elsewhere) advected by central differences, 8 steps at a Courant number of 4; the
   !< lowest density of every stage state, and the cells the limiter changed.
   real(R_P) :: lowest
   integer(I4P) :: run, limited
   character(*), parameter :: RUNS(3)=[character(24) :: 'no limiter', 'tau = dt (whole step)', 'tau = f_k dt (the stage)']

   print '(A)', 'limiter                    lowest density   cells limited'
   do run=1, 3
      call advect(run, lowest, limited)
      print '(A24,ES17.3,I16)', RUNS(run), lowest, limited
   enddo
   endsubroutine limit_runs

   subroutine advect(run, lowest, limited)
   integer(I4P), intent(in)  :: run              !< 1: no limiter; 2: tau = dt; 3: tau = f_k dt.
   real(R_P),    intent(out) :: lowest           !< The lowest density of the stage states and the steps.
   integer(I4P), intent(out) :: limited          !< Cells the limiter changed.
   integer(I4P), parameter   :: NC=64
   real(R_P),    parameter   :: DX=1._R_P/NC, RHO_MIN=1.e-3_R_P ! the floor: admissible when >= RHO_MIN
   real(R_P), allocatable, target :: q(:)
   real(R_P), pointer        :: r(:)
   type(stepper)             :: st
   type(box)                 :: bx
   real(R_P)                 :: dt, tau
   integer(I4P)              :: i, k, step

   allocate(q(0:NC+1))
   q = [(merge(1._R_P, 1.e-2_R_P, i > NC/4 .and. i <= NC/2), i=0, NC+1)]
   bx = box_interior(lb=[0], ub=[NC+1], ngc=1, components=.false.)
   !region limit
   call st%initialize(SCHEME_SSP_104, FORM_KETCHESON_2R, lb=[0], ub=[NC+1], components=.false.)
   if (.not. st%state_aliases_q()) error stop 'the limiter below works on q: a low-storage form'
   dt = 4 * DX                                                   ! a Courant number of 4 (imag_axis_bound(): 4.92)
   !endregion limit
   lowest = minval(q(1:NC)) ; limited = 0
   do step=1, 8
      !region step
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)                         ! the stage state is q itself
         call st%rhs_register_view(r)
         lowest = min(lowest, minval(q(1:NC)))
         q(0) = q(NC) ; q(NC+1) = q(1)
         r(1:NC) = -(q(2:NC+1) - q(0:NC-1)) / (2 * DX)             ! central: not positivity-preserving
         tau = merge(dt, st%stage_euler_fraction(k) * dt, run == 2) ! the forward-Euler step to make admissible
         if (run > 1) then
            do i=1, NC
               if (q(i) + tau * r(i) < RHO_MIN) then              ! cut the residual: q + tau r = RHO_MIN
                  r(i) = (RHO_MIN - q(i)) / tau
                  limited = limited + 1
               endif
            enddo
         endif
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
      !endregion step
      lowest = min(lowest, minval(q(1:NC)))
   enddo
   call st%destroy
   if (run > 1 .and. lowest < RHO_MIN * (1 - 1.e-12_R_P)) error stop 'limiters: a stage below the floor'
   endsubroutine advect
endprogram cookbook_limiters
