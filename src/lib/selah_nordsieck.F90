!< SELAH, L2: the Nordsieck form, variable-step Adams and BDF methods driven stage by stage.

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):

module selah_nordsieck
!< SELAH, L2: the Nordsieck form, variable-step Adams and BDF methods driven stage by stage.
!<
!< **The Nordsieck array** of order q holds the scaled derivatives z_j = h^j y^(j) / j!, j = 0 .. q, of the solution at
!< t^n (Nordsieck 1962; Gear 1971): z_0 is q itself (the caller's array), z_1 .. z_q are registers. A step
!<
!<+ predicts by the Pascal matrix, z_j <- sum_{i >= j} C(i, j) z_i, in place (one fused kernel, which also makes the
!<  predicted value y_p = sum_i z_i, the first stage's state, and E = y_p - l_0 z_1);
!<+ corrects: z_j <- z_j + l_j Delta, Delta = h R(y) - z_1 (the predicted z_1), the new solution q = E + gamma R(y),
!<  gamma = h l_0: y = E + gamma R(y) is the implicit stage, solved by fixed-point stages (the caller's residual at
!<  each, as the stepper's implicit multistep schemes) or by a solver of the caller's in stage 2 (`stage_gamma`,
!<  `explicit_part`: newton_solver, anderson_mixing, newton_krylov).
!<
!< The coefficients are fixed per order (Byrne & Hindmarsh 1975): Adams of order q (1 .. 12) l = the coefficients of
!< int_{-1}^{x} prod_{i=1}^{q-1} (s + i) ds / (q - 1)!, BDF of order q (1 .. 5) those of prod_{i=1}^{q} (1 + x/i)
!< divided by their x coefficient (l_1 = 1 in both). A change of step is a rescaling of the columns, z_j <- eta^j
!< z_j (`set_step`: local, no reduction, decision D5 of #11), a change of order one column more or less
!< (`set_order`). The method is exact on polynomials of degree <= q whatever the step sequence, and at a constant
!< step it is am-(q-1) (Adams) or bdf-q (BDF) (notes/nordsieck-check.py, in exact rationals).
!<
!< **Registers:** z_1 .. z_qmax, the last correction Delta (the next step's estimate at order q + 1), the stage state,
!< the stage's residual, E: qmax + 4 of the field's size. Fields of rank 5 (a field of lower rank as its rank-5 view,
!< selah_box); every array device resident in a device build.
!<
!< **A step**, the caller's loop (t the caller's):
!<
!<     call ns%begin_step(bx, q)                ! the prediction
!<     do k=1, ns%stages()
!<        call ns%begin_stage(k, bx)            ! stage k's state (k >= 2: E + gamma R of the previous one)
!<        ... R(t + h, ns%stage_state()) into ns%rhs_register() ...
!<        call ns%end_stage(k)
!<     enddo
!<     call ns%finish_step(bx, q)              ! the correction: q = y^{n+1}
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_box, only : box, box_wait_all, box_device_only
use selah_lmm, only : lmm_coefficients, lmm, am_name, bdf_name, ab_name, fixed_point_imag_axis_bound, &
                      lmm_imag_axis_bound
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device
implicit none
private
public :: nordsieck_stepper
public :: NORDSIECK_ADAMS, NORDSIECK_BDF, NORDSIECK_ADAMS_MAX_ORDER, NORDSIECK_BDF_MAX_ORDER

character(*), parameter :: NORDSIECK_ADAMS = 'adams' !< The Adams family (orders 1 .. 12).
character(*), parameter :: NORDSIECK_BDF   = 'bdf'   !< The BDF family (orders 1 .. 5).
integer(I4P), parameter :: NORDSIECK_ADAMS_MAX_ORDER = 12_I4P !< Adams' highest order.
integer(I4P), parameter :: NORDSIECK_BDF_MAX_ORDER = 5_I4P    !< BDF's highest order.
integer(I4P), parameter :: QM = 13_I4P                        !< Columns a kernel holds at most (order 12 + 1).

type :: nordsieck_stepper
   !< A variable-step, variable-order Adams or BDF method in the Nordsieck form.
   character(5)           :: family = ''            !< NORDSIECK_ADAMS or NORDSIECK_BDF.
   integer(I4P)           :: qmax = 0_I4P           !< The highest order (registers allocated for it).
   integer(I4P)           :: q = 1_I4P              !< The current order.
   integer(I4P)           :: m = 2_I4P              !< Stages per step (residual evaluations).
   real(R_P)              :: h = 0._R_P             !< The current step.
   real(R_P), allocatable :: l(:,:)                 !< l(0:qmax, q): the corrector's vector of each order.
   real(R_P), allocatable :: cerr(:)                !< cerr(q) = C_{q+1}: the error constant of order q (1 .. qmax+1).
   real(R_P), pointer     :: l_d(:) => null()       !< The current order's l(0:q), device resident.
   real(R_P), pointer     :: regs(:,:,:,:,:,:) => null() !< z_1 .. z_qmax, Delta, state, residual, E.
   integer(I4P)           :: lb(5) = 0_I4P, ub(5) = -1_I4P !< The field's bounds.
   integer(I4P)           :: k_active = 0_I4P       !< The active stage (0 outside a step).
   logical                :: started = .false.      !< The array holds a solution (start called).
   logical                :: in_step = .false.      !< Between begin_step and finish_step / reject_step.
   real(R_P), allocatable :: beta(:)                !< The imaginary-axis bound of each order's step (stability cap).
   real(R_P)              :: rho = 0._R_P           !< The caller's spectral-radius estimate (0: no cap).
   integer(I4P)           :: since = 0_I4P          !< Steps accepted since the last change of order.
   integer(I4P)           :: failures = 0_I4P       !< Consecutive rejections.
   integer(I4P)           :: accepted = 0_I4P       !< Steps accepted (statistics).
   integer(I4P)           :: rejected = 0_I4P       !< Steps rejected (statistics).
   logical                :: stability_detection = .true. !< BDF: detect steps limited by stability (orders 3-5).
   integer(I4P)           :: q_stable = 0_I4P       !< The highest order allowed after a detection (0: qmax).
   integer(I4P)           :: detections = 0_I4P     !< Detections (statistics).
   real(R_P)              :: zq_norm(8) = 0._R_P    !< ||z_q|| of the last steps at a constant step and order.
   integer(I4P)           :: nz = 0_I4P             !< How many.
   contains
      procedure, pass(self) :: initialize    !< Family, highest order, field bounds, stages.
      procedure, pass(self) :: destroy       !< Free the registers.
      procedure, pass(self) :: start         !< The array from q^0, h F(t^0, q^0) and the first step (order 1).
      procedure, pass(self) :: begin_step    !< The prediction.
      procedure, pass(self) :: stages        !< Stages per step.
      procedure, pass(self) :: begin_stage   !< A stage's state.
      procedure, pass(self) :: end_stage     !< A stage done.
      procedure, pass(self) :: finish_step   !< The correction.
      procedure, pass(self) :: reject_step   !< The prediction undone (a step to retry).
      procedure, pass(self) :: set_step      !< A new step: the columns rescaled.
      procedure, pass(self) :: set_order     !< A new order: a column more or less.
      procedure, pass(self) :: stage_state   !< The active stage's state (rank-5 view).
      procedure, pass(self) :: rhs_register  !< Where the caller writes the active stage's residual.
      procedure, pass(self) :: explicit_part !< E (from begin_step to finish_step).
      procedure, pass(self) :: stage_gamma   !< l_0 for the implicit stages (k >= 2), 0 for stage 1.
      procedure, pass(self) :: column        !< z_j, j = 1 .. q (rank-5 view).
      procedure, pass(self) :: error_constant !< C_{p+1} of order p.
      procedure, pass(self) :: error_sums    !< The local error estimates at q - 1, q, q + 1: the box's sums.
      procedure, pass(self) :: select        !< Accept or reject; the next step and order (host).
      procedure, pass(self) :: set_spectral_radius !< The caller's spectral-radius estimate: the stability cap.
      procedure, pass(self) :: stability_bound !< The imaginary-axis bound of order p's step.
endtype nordsieck_stepper

contains
   subroutine initialize(self, family, lb, ub, qmax, stages)
   !< family NORDSIECK_ADAMS or NORDSIECK_BDF, the field's bounds (rank 5, ghosts included), the highest order
   !< (default the family's), the stages per step (default 2: the prediction's residual, then one implicit stage).
   class(nordsieck_stepper), intent(inout)        :: self   !< Stepper.
   character(*),             intent(in)           :: family !< Family.
   integer(I4P),             intent(in)           :: lb(5)  !< Lower bounds.
   integer(I4P),             intent(in)           :: ub(5)  !< Upper bounds.
   integer(I4P),             intent(in), optional :: qmax   !< Highest order.
   integer(I4P),             intent(in), optional :: stages !< Stages per step (>= 1).
   integer(I4P)                                   :: ierr, p !< Status, order.

   call self%destroy
   select case(family)
   case(NORDSIECK_ADAMS) ; self%qmax = NORDSIECK_ADAMS_MAX_ORDER
   case(NORDSIECK_BDF)   ; self%qmax = NORDSIECK_BDF_MAX_ORDER
   case default          ; error stop 'selah_nordsieck: the family is NORDSIECK_ADAMS or NORDSIECK_BDF'
   endselect
   if (present(qmax)) then
      if (qmax < 1_I4P .or. qmax > self%qmax) error stop 'selah_nordsieck: qmax out of the family''s orders'
      self%qmax = qmax
   endif
   self%family = family
   self%m = 2_I4P ; if (present(stages)) self%m = stages
   if (self%m < 1_I4P) error stop 'selah_nordsieck: at least one stage'
   self%lb = lb ; self%ub = ub
   allocate(self%l(0:self%qmax+1,self%qmax+1), self%cerr(self%qmax+2), self%beta(self%qmax+1))
   self%l = 0._R_P ; self%cerr = 0._R_P ; self%beta = 0._R_P
   do p=1, self%qmax + 1                     ! one order beyond: the estimate at q + 1
      self%l(0:p,p) = l_vector(family, p)
   enddo
   do p=1, self%qmax + 2                     ! C_{p+1}; 0 where the family has no such scheme (bdf-7)
      self%cerr(p) = lmm_error_constant(family, p)
   enddo
   do p=1, self%qmax + 1                     ! the stability cap's bounds: Adams, the P(EC)^m step from ab-p;
      if (family == NORDSIECK_ADAMS) then    ! BDF, the scheme's own (its implicit stage solved)
         self%beta(p) = fixed_point_imag_axis_bound(lmm(trim(am_name(p - 1_I4P))), lmm(trim(ab_name(p))), self%m)
      elseif (p <= 6_I4P) then
         self%beta(p) = lmm_imag_axis_bound(lmm(trim(bdf_name(p))))
      endif
   enddo
   call dev_alloc(fptr_dev=self%regs, ubounds=[ub, self%qmax + 4_I4P], lbounds=[lb, 1_I4P], init_value=0._R_P, ierr=ierr)
   if (ierr /= 0_I4P) error stop 'selah_nordsieck: the registers could not be allocated'
   call dev_alloc(fptr_dev=self%l_d, ubounds=[QM], lbounds=[0_I4P], init_value=0._R_P, ierr=ierr)
   self%q = 1_I4P ; self%h = 0._R_P ; self%started = .false. ; self%in_step = .false. ; self%k_active = 0_I4P
   endsubroutine initialize

   subroutine destroy(self)
   !< Free the registers.
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.

   call box_wait_all() ! no queue may still read what is freed (#15 D7)
   if (associated(self%regs)) call dev_free(self%regs)
   if (associated(self%l_d)) call dev_free(self%l_d)
   self%regs => null() ; self%l_d => null()
   if (allocated(self%l)) deallocate(self%l, self%cerr, self%beta)
   self%rho = 0._R_P ; self%since = 0_I4P ; self%failures = 0_I4P ; self%accepted = 0_I4P ; self%rejected = 0_I4P
   self%q_stable = 0_I4P ; self%detections = 0_I4P ; self%nz = 0_I4P
   self%family = '' ; self%qmax = 0_I4P ; self%started = .false.
   endsubroutine destroy

   subroutine start(self, bx, h, hf0, order)
   !< The array at t^0 from q^0 (the caller's q, z_0) and hf0 = h F(t^0, q^0): z_1 = hf0, the higher columns 0;
   !< h the first step, order the starting order (default 1; a higher one needs its columns written by the caller,
   !< `column(j)`, before the first step).
   class(nordsieck_stepper), intent(inout)        :: self              !< Stepper.
   type(box),                intent(in)           :: bx                !< Box.
   real(R_P),                intent(in)           :: h                 !< First step.
   real(R_P),                intent(in)           :: hf0(SELAH_BOUNDS) !< h F(t^0, q^0).
   integer(I4P),             intent(in), optional :: order             !< Starting order.

   call box_device_only(bx, 'selah_nordsieck')
   if (.not. associated(self%regs)) error stop 'selah_nordsieck: initialize first'
   self%q = 1_I4P ; if (present(order)) self%q = order
   if (self%q < 1_I4P .or. self%q > self%qmax) error stop 'selah_nordsieck: start: order out of 1 .. qmax'
   self%h = h
   self%since = 0_I4P ; self%failures = 0_I4P ; self%nz = 0_I4P ; self%q_stable = 0_I4P
   call k_start(bx, self%qmax, hf0, self%regs)
   call load_l(self)
   self%started = .true. ; self%in_step = .false.
   endsubroutine start

   subroutine begin_step(self, bx, q)
   !< The prediction: the Pascal matrix on z_1 .. z_q in place, the predicted value (stage 1's state) and E.
   class(nordsieck_stepper), intent(inout) :: self            !< Stepper.
   type(box),                intent(in)    :: bx              !< Box.
   real(R_P),                intent(in)    :: q(SELAH_BOUNDS) !< Solution, q^n (z_0).

   call box_device_only(bx, 'selah_nordsieck')
   if (.not. self%started) error stop 'selah_nordsieck: start before the first step'
   if (self%in_step) error stop 'selah_nordsieck: begin_step inside a step (finish_step or reject_step first)'
   call k_predict(bx, self%q, self%qmax, q, self%regs, self%l(0,self%q))
   self%in_step = .true. ; self%k_active = 0_I4P
   endsubroutine begin_step

   pure function stages(self) result(s)
   !< Stages (residual evaluations) per step.
   class(nordsieck_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                         :: s    !< Stages.

   s = self%m
   endfunction stages

   subroutine begin_stage(self, k, bx)
   !< Stage k's state: the prediction for k = 1, E + gamma R(the previous state) after (in place).
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   integer(I4P),             intent(in)    :: k    !< Stage.
   type(box),                intent(in)    :: bx   !< Box.

   call box_device_only(bx, 'selah_nordsieck')
   if (.not. self%in_step) error stop 'selah_nordsieck: begin_stage outside a step'
   if (k /= self%k_active + 1_I4P .or. k > self%m) error stop 'selah_nordsieck: stages in order, 1 .. stages()'
   if (k > 1_I4P) call k_iterate(bx, self%h * self%l(0,self%q), self%regs(:,:,:,:,:,self%qmax+4), &
                                 self%regs(:,:,:,:,:,self%qmax+3), self%regs(:,:,:,:,:,self%qmax+2))
   self%k_active = k
   endsubroutine begin_stage

   subroutine end_stage(self, k)
   !< Stage k done (its residual written).
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   integer(I4P),             intent(in)    :: k    !< Stage.

   if (k /= self%k_active) error stop 'selah_nordsieck: end_stage of the active stage'
   endsubroutine end_stage

   subroutine finish_step(self, bx, q)
   !< The correction from the last stage's residual R: Delta = h R - z_1, q = E + gamma R, z_j += l_j Delta, Delta kept.
   class(nordsieck_stepper), intent(inout) :: self            !< Stepper.
   type(box),                intent(in)    :: bx              !< Box.
   real(R_P),                intent(inout) :: q(SELAH_BOUNDS) !< Solution: q^{n+1} out.

   call box_device_only(bx, 'selah_nordsieck')
   if (.not. self%in_step .or. self%k_active /= self%m) error stop 'selah_nordsieck: finish_step after the last stage'
   call k_correct(bx, self%q, self%qmax, self%h, self%l_d, q, self%regs)
   self%in_step = .false. ; self%k_active = 0_I4P
   endsubroutine finish_step

   subroutine reject_step(self, bx)
   !< The prediction undone (the inverse Pascal matrix on z_1 .. z_q): the array of t^n again, to rounding, for a step
   !< retried with another step or order (set_step, set_order). q was never written.
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   type(box),                intent(in)    :: bx   !< Box.

   call box_device_only(bx, 'selah_nordsieck')
   if (.not. self%in_step) error stop 'selah_nordsieck: reject_step outside a step'
   call k_retract(bx, self%q, self%qmax, self%regs)
   self%in_step = .false. ; self%k_active = 0_I4P
   endsubroutine reject_step

   subroutine set_step(self, bx, h)
   !< The next step h: z_j <- eta^j z_j, Delta <- eta^(q+1) Delta, eta = h / the current step. Between steps.
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   type(box),                intent(in)    :: bx   !< Box.
   real(R_P),                intent(in)    :: h    !< New step.

   call box_device_only(bx, 'selah_nordsieck')
   if (self%in_step) error stop 'selah_nordsieck: set_step between steps'
   if (h <= 0._R_P) error stop 'selah_nordsieck: a positive step'
   if (h /= self%h) call k_rescale(bx, self%q, self%qmax, h / self%h, self%regs)
   self%h = h
   endsubroutine set_step

   subroutine set_order(self, bx, q)
   !< The next order, the current one +- 1 (between steps, after an accepted step): up, z_{q+1} = l_q Delta / (q + 1)
   !< (h^{q+1} y^(q+1) / (q+1)! from the last correction); down, z_q dropped.
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   type(box),                intent(in)    :: bx   !< Box.
   integer(I4P),             intent(in)    :: q    !< New order.

   call box_device_only(bx, 'selah_nordsieck')
   if (self%in_step) error stop 'selah_nordsieck: set_order between steps'
   if (q < 1_I4P .or. q > self%qmax .or. abs(q - self%q) > 1_I4P) &
      error stop 'selah_nordsieck: set_order: the order +- 1, within 1 .. qmax'
   if (q == self%q + 1_I4P) call k_order_up(bx, self%q, self%qmax, self%l(self%q,self%q) / real(self%q + 1, R_P), &
                                            self%regs)
   if (q == self%q - 1_I4P) call k_zero(bx, self%regs(:,:,:,:,:,self%q))
   self%q = q ; self%nz = 0_I4P
   call load_l(self)
   endsubroutine set_order

   function stage_state(self) result(u)
   !< The active stage's state, with the field's bounds.
   class(nordsieck_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                   :: u(:,:,:,:,:) !< State.

   u(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%qmax+2)
   endfunction stage_state

   function rhs_register(self) result(r)
   !< Where the caller writes the active stage's residual, with the field's bounds.
   class(nordsieck_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                   :: r(:,:,:,:,:) !< Residual.

   r(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%qmax+3)
   endfunction rhs_register

   function explicit_part(self) result(e)
   !< E = y_p - l_0 z_1 (from begin_step to finish_step): the implicit stage is U = E + gamma R(U), gamma = h l_0.
   class(nordsieck_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                   :: e(:,:,:,:,:) !< E.

   e(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%qmax+4)
   endfunction explicit_part

   function column(self, j) result(z)
   !< The column z_j = h^j y^(j) / j!, j = 1 .. qmax, with the field's bounds (its Delta: j = qmax + 1).
   class(nordsieck_stepper), intent(in) :: self         !< Stepper.
   integer(I4P),             intent(in) :: j            !< Column.
   real(R_P), pointer                   :: z(:,:,:,:,:) !< Column.

   if (j < 1_I4P .or. j > self%qmax + 1_I4P) error stop 'selah_nordsieck: column 1 .. qmax + 1'
   z(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,j)
   endfunction column

   pure function stage_gamma(self, k) result(g)
   !< The implicit coefficient of stage k as a fraction of the step: l_0 for k >= 2, 0 for stage 1 (the prediction).
   class(nordsieck_stepper), intent(in) :: self !< Stepper.
   integer(I4P),             intent(in) :: k    !< Stage.
   real(R_P)                            :: g    !< gamma / h.

   g = 0._R_P
   if (k >= 2_I4P) g = self%l(0,self%q)
   endfunction stage_gamma

   pure function error_constant(self, p) result(c)
   !< C_{p+1}, the local error constant of the family's method of order p (LTE = C_{p+1} h^{p+1} y^(p+1)).
   class(nordsieck_stepper), intent(in) :: self !< Stepper.
   integer(I4P),             intent(in) :: p    !< Order.
   real(R_P)                            :: c    !< Constant.

   c = self%cerr(p)
   endfunction error_constant

   subroutine error_sums(self, bx, q, atol, rtol, sums)
   !< After the last stage, before finish_step: the local error estimates of the step at the orders q - 1, q and
   !< q + 1, scaled by atol + rtol |y| (y the corrected value), summed over the box: sums(1:3) their squares,
   !< sums(4) the values counted, sums(5) the squares of the last stage's residual (unscaled: the stability-limit
   !< detection's measure of the solution's growth). The caller sums them over its boxes and ranks, then `select`.
   !< With h^{q+1} y^(q+1) = q! l_q Delta (z_q's correction) and C_{p+1} the error constant of order p:
   !< e_{q-1} = C_q q! z_q, e_q = C_{q+1} q! l_q Delta, e_{q+1} = C_{q+2} q! l_q (Delta - Delta_{n-1}).
   class(nordsieck_stepper), intent(inout) :: self            !< Stepper.
   type(box),                intent(in)    :: bx              !< Box.
   real(R_P),                intent(in)    :: q(SELAH_BOUNDS) !< Solution (q^n: unused but for the bounds).
   real(R_P),                intent(in)    :: atol, rtol      !< Tolerances.
   real(R_P),                intent(out)   :: sums(5)         !< Sums of squares at q - 1, q, q + 1; count; R.
   real(R_P)                               :: fq, c(3)        !< q!, the three factors.
   integer(I4P)                            :: j               !< Counter.

   call box_device_only(bx, 'selah_nordsieck')
   if (.not. self%in_step .or. self%k_active /= self%m) error stop 'selah_nordsieck: error_sums after the last stage'
   fq = product([(real(j, R_P), j=1, self%q)])
   c = 0._R_P
   if (self%q > 1_I4P) c(1) = abs(self%cerr(self%q - 1_I4P)) * fq
   c(2) = abs(self%cerr(self%q)) * fq * self%l(self%q,self%q)
   if (self%q < self%qmax) c(3) = abs(self%cerr(self%q + 1_I4P)) * fq * self%l(self%q,self%q)
   call k_error(bx, self%q, self%qmax, self%h, self%l(0,self%q), self%l(self%q,self%q), c, atol, rtol, self%regs, sums)
   endsubroutine error_sums

   subroutine select(self, sums, accept, h_next, q_next)
   !< From the reduced sums: the step is accepted when the RMS estimate at q is <= 1; the next step and order. After
   !< q + 1 accepted steps at an order, the order of the largest step among q - 1, q, q + 1 is chosen (biases 1.3,
   !< 1.2, 1.4 on the estimates), and the step changes only when it grows by 10 % or shrinks; in between the step
   !< stays. Each candidate is capped at 0.9 beta(p) / rho when the caller gave a spectral radius rho, and an order
   !< whose step has no imaginary-axis interval (beta = 0: Adams 3, 4, 7, 8, 11, 12 with 2 stages) is then never
   !< moved to. A rejection
   !< shrinks the step (0.2 to 0.9 of it), and the order too from the third in a row.
   class(nordsieck_stepper), intent(inout) :: self    !< Stepper.
   real(R_P),                intent(in)    :: sums(5) !< Reduced sums.
   logical,                  intent(out)   :: accept  !< The step is accepted.
   real(R_P),                intent(out)   :: h_next  !< The next step.
   integer(I4P),             intent(out)   :: q_next  !< The next order.
   real(R_P)                               :: e(3), eta(3), hc(3), best !< RMS estimates, ratios, candidates.
   integer(I4P)                            :: k, p                      !< Candidate, its order.

   e = sqrt(sums(1:3) / max(sums(4), 1._R_P))
   accept = e(2) <= 1._R_P
   q_next = self%q
   if (.not. accept) then
      self%rejected = self%rejected + 1_I4P ; self%failures = self%failures + 1_I4P ; self%since = 0_I4P
      h_next = self%h * min(0.9_R_P, max(0.2_R_P, 1._R_P / (1.2_R_P * e(2)**(1._R_P / (self%q + 1)) + 1.2e-6_R_P)))
      if (self%failures >= 3_I4P .and. self%q > 1_I4P) q_next = self%q - 1_I4P
      h_next = min(h_next, cap(self, q_next, h_next))
      return
   endif
   self%accepted = self%accepted + 1_I4P ; self%failures = 0_I4P ; self%since = self%since + 1_I4P
   h_next = self%h
   if (stability_limited(self, sqrt(sums(5)))) then ! BDF 3-5: limited by stability, not accuracy
      self%detections = self%detections + 1_I4P
      q_next = self%q - 1_I4P ; self%q_stable = q_next ; self%since = 0_I4P ; self%nz = 0_I4P
      h_next = min(h_next, cap(self, q_next, h_next))
      return
   endif
   if (self%since > self%q) then             ! q + 1 steps at this order: choose the order and the step
      eta(1) = 0._R_P ; eta(3) = 0._R_P
      if (self%q > 1_I4P) eta(1) = 1._R_P / (1.3_R_P * e(1)**(1._R_P / self%q) + 1.3e-6_R_P)
      eta(2) = 1._R_P / (1.2_R_P * e(2)**(1._R_P / (self%q + 1)) + 1.2e-6_R_P)
      if (self%q < self%qmax .and. (self%q_stable == 0_I4P .or. self%q < self%q_stable)) &
         eta(3) = 1._R_P / (1.4_R_P * e(3)**(1._R_P / (self%q + 2)) + 1.4e-6_R_P)
      hc = 0._R_P
      do k=1, 3
         p = self%q + k - 2_I4P
         if (eta(k) <= 0._R_P) cycle
         if (k /= 2_I4P .and. self%rho > 0._R_P .and. self%beta(p) <= 0._R_P) cycle ! no interval: never moved to
         hc(k) = min(self%h * min(eta(k), 10._R_P), cap(self, p, self%h * eta(k)))
      enddo
      best = hc(2)                           ! the current order, unless another order's step is larger
      if (hc(1) > best) then
         best = hc(1) ; q_next = self%q - 1_I4P
      endif
      if (hc(3) > best) then
         best = hc(3) ; q_next = self%q + 1_I4P
      endif
      if (q_next /= self%q) then
         self%since = 0_I4P
         h_next = best
      elseif (best > 1.1_R_P * self%h .or. best < self%h) then
         h_next = best
      endif
   endif
   h_next = min(h_next, cap(self, q_next, h_next))
   endsubroutine select

   function stability_limited(self, e1) result(yes)
   !< BDF at orders 3 to 5 (`stability_detection`): the step is limited by stability when the solution's derivative,
   !< ||R|| at the last stage (e1, from error_sums: unscaled, the tolerance's weights would hide the growth), grows at
   !< every one of the last q + 2 accepted steps at the order (a step change does not reset the window). A mode that
   !< decays, or oscillates under BDF's damping, cannot make it grow; the amplification of a mode
   !< outside the step's stability region does. A simplification of the principle of Hindmarsh's detection (the
   !< characteristic root read from the history of the scaled derivatives), not his algorithm: it also fires on a
   !< solution that grows, where a lower order costs accuracy only.
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   real(R_P),                intent(in)    :: e1   !< ||R|| at the last stage, this step.
   logical                                 :: yes  !< Limited by stability.
   integer(I4P)                            :: k    !< Counter.

   yes = .false.
   if (self%family /= NORDSIECK_BDF .or. self%q < 3_I4P .or. .not. self%stability_detection) return
   if (self%nz == size(self%zq_norm)) self%zq_norm(1:self%nz-1) = self%zq_norm(2:self%nz)
   self%nz = min(self%nz + 1_I4P, int(size(self%zq_norm), I4P))
   self%zq_norm(self%nz) = e1
   if (self%nz < self%q + 3_I4P) return
   yes = .true.
   do k=self%nz - self%q - 1_I4P, self%nz
      yes = yes .and. self%zq_norm(k) > self%zq_norm(k-1)
   enddo
   endfunction stability_limited

   pure function cap(self, p, h) result(hmax)
   !< The stability cap of order p: 0.9 beta(p) / rho, or h itself without a spectral radius.
   class(nordsieck_stepper), intent(in) :: self !< Stepper.
   integer(I4P),             intent(in) :: p    !< Order.
   real(R_P),                intent(in) :: h    !< The uncapped step.
   real(R_P)                            :: hmax !< Capped.

   hmax = h                                  ! beta 100: the scan's end (unbounded); 0: no interval (left as it is)
   if (self%rho > 0._R_P .and. self%beta(p) > 0._R_P .and. self%beta(p) < 99._R_P) &
      hmax = 0.9_R_P * self%beta(p) / self%rho
   endfunction cap

   subroutine set_spectral_radius(self, rho)
   !< The caller's estimate of the largest |lambda| of its residual's Jacobian, on the imaginary axis (an advection's
   !< a / dx): each order's step is capped at 0.9 beta(p) / rho (`stability_bound`), and `select` prefers the order
   !< with the largest capped step. 0 removes the cap.
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   real(R_P),                intent(in)    :: rho  !< Spectral radius.

   self%rho = rho
   endsubroutine set_spectral_radius

   pure function stability_bound(self, p) result(b)
   !< The imaginary-axis bound of order p's step (in h |lambda|): Adams, the P(EC)^m step from ab-p's prediction
   !< (selah_lmm fixed_point_imag_axis_bound, m the stages); BDF, the scheme's own (100: the scan's end, unbounded).
   class(nordsieck_stepper), intent(in) :: self !< Stepper.
   integer(I4P),             intent(in) :: p    !< Order.
   real(R_P)                            :: b    !< Bound.

   b = self%beta(p)
   endfunction stability_bound

   subroutine load_l(self)
   !< The current order's l to the device.
   class(nordsieck_stepper), intent(inout) :: self !< Stepper.
   real(R_P)                               :: lq(0:QM) !< l, padded.

   lq = 0._R_P ; lq(0:self%q) = self%l(0:self%q,self%q)
   call box_wait_all() ! the queue may still read the buffer (#15 D7)
   call dev_memcpy_to_device(dst=self%l_d, src=lq)
   endsubroutine load_l

   pure function l_vector(family, q) result(l)
   !< l(0:q) of order q: Adams, the coefficients of int_{-1}^x prod_{i<q} (s + i) ds / (q-1)!; BDF, those of
   !< prod_{i<=q} (1 + x/i) over their x coefficient.
   character(*), intent(in) :: family !< Family.
   integer(I4P), intent(in) :: q      !< Order.
   real(R_P)                :: l(0:q) !< Vector.
   real(R_P)                :: p(0:q) !< Polynomial.
   integer(I4P)             :: i, j   !< Counters.

   p = 0._R_P ; p(0) = 1._R_P
   if (family == NORDSIECK_ADAMS) then
      do i=1, q - 1                          ! prod (s + i)
         do j=i, 1, -1
            p(j) = p(j) * i + p(j-1)
         enddo
         p(0) = p(0) * i
      enddo
      l(0) = 0._R_P
      do j=0, q - 1                          ! the antiderivative, then minus its value at -1
         l(j+1) = p(j) / real(j + 1, R_P)
      enddo
      l(0) = -sum([(l(j) * (-1._R_P)**j, j=1, q)])
      l = l / l(1)
   else
      do i=1, q                              ! prod (1 + x/i)
         do j=i, 1, -1
            p(j) = p(j) + p(j-1) / real(i, R_P)
         enddo
      enddo
      l = p / p(1)
   endif
   endfunction l_vector

   pure function lmm_error_constant(family, p) result(c)
   !< C_{p+1} of the linear multistep scheme of order p (am-(p-1), bdf-p): its residual on t^(p+1)/(p+1)! at
   !< t_{n+1} = 0, h = 1.
   character(*), intent(in) :: family !< Family.
   integer(I4P), intent(in) :: p      !< Order.
   real(R_P)                :: c      !< Constant.
   type(lmm_coefficients)   :: cf     !< Coefficients.
   integer(I4P)             :: j      !< Level.
   real(R_P)                :: fp, fp1 !< (p+1)!, p!.

   if (family == NORDSIECK_ADAMS) then
      cf = lmm(trim(am_name(p - 1_I4P)))
   else
      cf = lmm(trim(bdf_name(p)))
   endif
   c = 0._R_P
   if (cf%k == 0_I4P) return                 ! no such scheme (bdf-7)
   fp1 = product([(real(j, R_P), j=1, p)]) ; fp = fp1 * (p + 1)
   do j=1, cf%k
      c = c - cf%a(j) * (-real(j, R_P))**(p + 1) / fp
   enddo
   c = c - cf%b(0) * merge(1._R_P, 0._R_P, p == 0_I4P) / fp1   ! (-0)^p, 0 unless p = 0
   do j=1, cf%k
      c = c - cf%b(j) * (-real(j, R_P))**p / fp1
   enddo
   endfunction lmm_error_constant

   ! ---- kernels: every array device resident; the cells of the box, each with its columns in private registers

   subroutine k_error(bx, nq, qmax, h, l0, lq, c, atol, rtol, regs, sums)
   !< The three scaled estimates' sums of squares, and the count (see error_sums).
   type(box),    intent(in)  :: bx                    !< Box.
   integer(I4P), intent(in)  :: nq, qmax              !< Order, highest order.
   real(R_P),    intent(in)  :: h, l0, lq             !< Step, l_0, l_q.
   real(R_P),    intent(in)  :: c(3)                  !< The estimates' factors.
   real(R_P),    intent(in)  :: atol, rtol            !< Tolerances.
   real(R_P),    intent(in)  :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P),    intent(out) :: sums(5)               !< Sums.
   real(R_P)                 :: d, w, y, rr, s1, s2, s3, s4, s5, c1, c2, c3 !< Delta, weight, y, R, sums, factors.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   c1 = c(1) ; c2 = c(2) ; c3 = c(3)
   s1 = 0._R_P ; s2 = 0._R_P ; s3 = 0._R_P ; s4 = 0._R_P ; s5 = 0._R_P
   !$acc parallel loop collapse(5) DEVICEVAR(regs) private(d, w, y, rr) reduction(+:s1, s2, s3, s4, s5) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(regs) private(d, w, y, rr) reduction(+:s1, s2, s3, s4, s5) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
                  rr = regs(i1,i2,i3,i4,i5,qmax+3)
                  d = h * rr - regs(i1,i2,i3,i4,i5,1)
                  y = regs(i1,i2,i3,i4,i5,qmax+4) + h * l0 * rr
                  w = 1._R_P / (atol + rtol * abs(y))
                  s1 = s1 + (c1 * w * (regs(i1,i2,i3,i4,i5,nq) + lq * d))**2
                  s2 = s2 + (c2 * w * d)**2
                  s3 = s3 + (c3 * w * (d - regs(i1,i2,i3,i4,i5,qmax+1)))**2
                  s4 = s4 + 1._R_P
                  s5 = s5 + rr * rr
               enddo
            enddo
         enddo
      enddo
   enddo
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
   sums = [s1, s2, s3, s4, s5]
   endsubroutine k_error

   subroutine k_start(bx, qmax, hf0, regs)
   !< z_1 = hf0, z_2 .. z_qmax and Delta = 0.
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: qmax                  !< Columns.
   real(R_P),    intent(in)    :: hf0(SELAH_BOUNDS)     !< h F(t^0, q^0).
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   integer(I4P)                :: j                     !< Column.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(hf0, regs) private(j) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(hf0, regs) private(j) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(j)
#endif
               do i1=lo1, hi1
                  regs(i1,i2,i3,i4,i5,1) = hf0(i1,i2,i3,i4,i5)
                  !$acc loop seq
                  do j=2, qmax + 1
                     regs(i1,i2,i3,i4,i5,j) = 0._R_P
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_start

   subroutine k_predict(bx, nq, qmax, q, regs, l0)
   !< The Pascal matrix on z_0 .. z_nq (z_0 = q, read only): z_1 .. z_nq in place, the state y_p = the new z_0, and
   !< E = y_p - l0 z_1 (the predicted z_1).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: nq, qmax              !< Order, highest order.
   real(R_P),    intent(in)    :: q(SELAH_BOUNDS)       !< z_0.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P),    intent(in)    :: l0                    !< l_0.
   real(R_P)                   :: a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13 !< The cell's columns,
                                                        !< scalars (#15 3.2: registers, not a local array indexed by nq)
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(q, regs) &
   !$acc private(a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(q, regs) &
   !$omp private(a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13)
#endif
               do i1=lo1, hi1
                  ! the Pascal matrix unrolled over the 14 columns, each update under its nq guard: the loops' order
                  a0 = q(i1,i2,i3,i4,i5)
                  if (nq >= 1) a1 = regs(i1,i2,i3,i4,i5,1)
                  if (nq >= 2) a2 = regs(i1,i2,i3,i4,i5,2)
                  if (nq >= 3) a3 = regs(i1,i2,i3,i4,i5,3)
                  if (nq >= 4) a4 = regs(i1,i2,i3,i4,i5,4)
                  if (nq >= 5) a5 = regs(i1,i2,i3,i4,i5,5)
                  if (nq >= 6) a6 = regs(i1,i2,i3,i4,i5,6)
                  if (nq >= 7) a7 = regs(i1,i2,i3,i4,i5,7)
                  if (nq >= 8) a8 = regs(i1,i2,i3,i4,i5,8)
                  if (nq >= 9) a9 = regs(i1,i2,i3,i4,i5,9)
                  if (nq >= 10) a10 = regs(i1,i2,i3,i4,i5,10)
                  if (nq >= 11) a11 = regs(i1,i2,i3,i4,i5,11)
                  if (nq >= 12) a12 = regs(i1,i2,i3,i4,i5,12)
                  if (nq >= 13) a13 = regs(i1,i2,i3,i4,i5,13)
                  if (nq > 0) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                     if (nq >= 7) a6 = a6 + a7
                     if (nq >= 6) a5 = a5 + a6
                     if (nq >= 5) a4 = a4 + a5
                     if (nq >= 4) a3 = a3 + a4
                     if (nq >= 3) a2 = a2 + a3
                     if (nq >= 2) a1 = a1 + a2
                     if (nq >= 1) a0 = a0 + a1
                  endif
                  if (nq > 1) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                     if (nq >= 7) a6 = a6 + a7
                     if (nq >= 6) a5 = a5 + a6
                     if (nq >= 5) a4 = a4 + a5
                     if (nq >= 4) a3 = a3 + a4
                     if (nq >= 3) a2 = a2 + a3
                     if (nq >= 2) a1 = a1 + a2
                  endif
                  if (nq > 2) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                     if (nq >= 7) a6 = a6 + a7
                     if (nq >= 6) a5 = a5 + a6
                     if (nq >= 5) a4 = a4 + a5
                     if (nq >= 4) a3 = a3 + a4
                     if (nq >= 3) a2 = a2 + a3
                  endif
                  if (nq > 3) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                     if (nq >= 7) a6 = a6 + a7
                     if (nq >= 6) a5 = a5 + a6
                     if (nq >= 5) a4 = a4 + a5
                     if (nq >= 4) a3 = a3 + a4
                  endif
                  if (nq > 4) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                     if (nq >= 7) a6 = a6 + a7
                     if (nq >= 6) a5 = a5 + a6
                     if (nq >= 5) a4 = a4 + a5
                  endif
                  if (nq > 5) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                     if (nq >= 7) a6 = a6 + a7
                     if (nq >= 6) a5 = a5 + a6
                  endif
                  if (nq > 6) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                     if (nq >= 7) a6 = a6 + a7
                  endif
                  if (nq > 7) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                     if (nq >= 8) a7 = a7 + a8
                  endif
                  if (nq > 8) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                     if (nq >= 9) a8 = a8 + a9
                  endif
                  if (nq > 9) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                     if (nq >= 10) a9 = a9 + a10
                  endif
                  if (nq > 10) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                     if (nq >= 11) a10 = a10 + a11
                  endif
                  if (nq > 11) then
                     if (nq >= 13) a12 = a12 + a13
                     if (nq >= 12) a11 = a11 + a12
                  endif
                  if (nq > 12) then
                     if (nq >= 13) a12 = a12 + a13
                  endif
                  if (nq >= 1) regs(i1,i2,i3,i4,i5,1) = a1
                  if (nq >= 2) regs(i1,i2,i3,i4,i5,2) = a2
                  if (nq >= 3) regs(i1,i2,i3,i4,i5,3) = a3
                  if (nq >= 4) regs(i1,i2,i3,i4,i5,4) = a4
                  if (nq >= 5) regs(i1,i2,i3,i4,i5,5) = a5
                  if (nq >= 6) regs(i1,i2,i3,i4,i5,6) = a6
                  if (nq >= 7) regs(i1,i2,i3,i4,i5,7) = a7
                  if (nq >= 8) regs(i1,i2,i3,i4,i5,8) = a8
                  if (nq >= 9) regs(i1,i2,i3,i4,i5,9) = a9
                  if (nq >= 10) regs(i1,i2,i3,i4,i5,10) = a10
                  if (nq >= 11) regs(i1,i2,i3,i4,i5,11) = a11
                  if (nq >= 12) regs(i1,i2,i3,i4,i5,12) = a12
                  if (nq >= 13) regs(i1,i2,i3,i4,i5,13) = a13
                  regs(i1,i2,i3,i4,i5,qmax+2) = a0
                  regs(i1,i2,i3,i4,i5,qmax+4) = a0 - l0 * a1
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_predict

   subroutine k_iterate(bx, gam, e, r, u)
   !< u = e + gam r.
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(in)    :: gam             !< gamma.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS) !< E.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS) !< R.
   real(R_P), intent(inout) :: u(SELAH_BOUNDS) !< State.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(e, r, u) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(e, r, u) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  u(i1,i2,i3,i4,i5) = e(i1,i2,i3,i4,i5) + gam * r(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_iterate

   subroutine k_correct(bx, nq, qmax, h, l, q, regs)
   !< Delta = h R - z_1; q = E + h l_0 R; z_j += l_j Delta (j = 1 .. nq); Delta kept (register qmax + 1).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: nq, qmax              !< Order, highest order.
   real(R_P),    intent(in)    :: h                     !< Step.
   real(R_P),    intent(in)    :: l(0:)                 !< l (device).
   real(R_P),    intent(inout) :: q(SELAH_BOUNDS)       !< Solution.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P)                   :: d, rr                 !< Delta, R.
   integer(I4P)                :: j                     !< Column.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(l, q, regs) private(d, rr, j) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(l, q, regs) private(d, rr, j) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, j, rr)
#endif
               do i1=lo1, hi1
                  rr = regs(i1,i2,i3,i4,i5,qmax+3)
                  d = h * rr - regs(i1,i2,i3,i4,i5,1)
                  q(i1,i2,i3,i4,i5) = regs(i1,i2,i3,i4,i5,qmax+4) + h * l(0) * rr
                  !$acc loop seq
                  do j=1, nq
                     regs(i1,i2,i3,i4,i5,j) = regs(i1,i2,i3,i4,i5,j) + l(j) * d
                  enddo
                  regs(i1,i2,i3,i4,i5,qmax+1) = d
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_correct

   subroutine k_retract(bx, nq, qmax, regs)
   !< The inverse Pascal matrix on z_1 .. z_nq (the prediction undone).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: nq, qmax              !< Order, highest order.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P)                   :: a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13 !< The cell's columns,
                                                        !< scalars (#15 3.2: registers, not a local array indexed by nq)
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(regs) &
   !$acc private(a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(regs) private(a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13)
#endif
               do i1=lo1, hi1
                  ! the inverse Pascal matrix unrolled, each update under its nq guard: the loops' order
                  if (nq >= 1) a1 = regs(i1,i2,i3,i4,i5,1)
                  if (nq >= 2) a2 = regs(i1,i2,i3,i4,i5,2)
                  if (nq >= 3) a3 = regs(i1,i2,i3,i4,i5,3)
                  if (nq >= 4) a4 = regs(i1,i2,i3,i4,i5,4)
                  if (nq >= 5) a5 = regs(i1,i2,i3,i4,i5,5)
                  if (nq >= 6) a6 = regs(i1,i2,i3,i4,i5,6)
                  if (nq >= 7) a7 = regs(i1,i2,i3,i4,i5,7)
                  if (nq >= 8) a8 = regs(i1,i2,i3,i4,i5,8)
                  if (nq >= 9) a9 = regs(i1,i2,i3,i4,i5,9)
                  if (nq >= 10) a10 = regs(i1,i2,i3,i4,i5,10)
                  if (nq >= 11) a11 = regs(i1,i2,i3,i4,i5,11)
                  if (nq >= 12) a12 = regs(i1,i2,i3,i4,i5,12)
                  if (nq >= 13) a13 = regs(i1,i2,i3,i4,i5,13)
                  if (nq > 12) then
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 11) then
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 10) then
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 9) then
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 8) then
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 7) then
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 6) then
                     if (nq >= 7) a6 = a6 - a7
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 5) then
                     if (nq >= 6) a5 = a5 - a6
                     if (nq >= 7) a6 = a6 - a7
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 4) then
                     if (nq >= 5) a4 = a4 - a5
                     if (nq >= 6) a5 = a5 - a6
                     if (nq >= 7) a6 = a6 - a7
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 3) then
                     if (nq >= 4) a3 = a3 - a4
                     if (nq >= 5) a4 = a4 - a5
                     if (nq >= 6) a5 = a5 - a6
                     if (nq >= 7) a6 = a6 - a7
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 2) then
                     if (nq >= 3) a2 = a2 - a3
                     if (nq >= 4) a3 = a3 - a4
                     if (nq >= 5) a4 = a4 - a5
                     if (nq >= 6) a5 = a5 - a6
                     if (nq >= 7) a6 = a6 - a7
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 1) then
                     if (nq >= 2) a1 = a1 - a2
                     if (nq >= 3) a2 = a2 - a3
                     if (nq >= 4) a3 = a3 - a4
                     if (nq >= 5) a4 = a4 - a5
                     if (nq >= 6) a5 = a5 - a6
                     if (nq >= 7) a6 = a6 - a7
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq > 0) then
                     if (nq >= 2) a1 = a1 - a2
                     if (nq >= 3) a2 = a2 - a3
                     if (nq >= 4) a3 = a3 - a4
                     if (nq >= 5) a4 = a4 - a5
                     if (nq >= 6) a5 = a5 - a6
                     if (nq >= 7) a6 = a6 - a7
                     if (nq >= 8) a7 = a7 - a8
                     if (nq >= 9) a8 = a8 - a9
                     if (nq >= 10) a9 = a9 - a10
                     if (nq >= 11) a10 = a10 - a11
                     if (nq >= 12) a11 = a11 - a12
                     if (nq >= 13) a12 = a12 - a13
                  endif
                  if (nq >= 1) regs(i1,i2,i3,i4,i5,1) = a1
                  if (nq >= 2) regs(i1,i2,i3,i4,i5,2) = a2
                  if (nq >= 3) regs(i1,i2,i3,i4,i5,3) = a3
                  if (nq >= 4) regs(i1,i2,i3,i4,i5,4) = a4
                  if (nq >= 5) regs(i1,i2,i3,i4,i5,5) = a5
                  if (nq >= 6) regs(i1,i2,i3,i4,i5,6) = a6
                  if (nq >= 7) regs(i1,i2,i3,i4,i5,7) = a7
                  if (nq >= 8) regs(i1,i2,i3,i4,i5,8) = a8
                  if (nq >= 9) regs(i1,i2,i3,i4,i5,9) = a9
                  if (nq >= 10) regs(i1,i2,i3,i4,i5,10) = a10
                  if (nq >= 11) regs(i1,i2,i3,i4,i5,11) = a11
                  if (nq >= 12) regs(i1,i2,i3,i4,i5,12) = a12
                  if (nq >= 13) regs(i1,i2,i3,i4,i5,13) = a13
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_retract

   subroutine k_rescale(bx, nq, qmax, eta, regs)
   !< z_j *= eta^j (j = 1 .. nq), Delta *= eta^(nq+1).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: nq, qmax              !< Order, highest order.
   real(R_P),    intent(in)    :: eta                   !< Step ratio.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P)                   :: f                     !< eta^j.
   integer(I4P)                :: j                     !< Column.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(regs) private(f, j) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(regs) private(f, j) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(f, j)
#endif
               do i1=lo1, hi1
                  f = 1._R_P
                  !$acc loop seq
                  do j=1, nq
                     f = f * eta
                     regs(i1,i2,i3,i4,i5,j) = f * regs(i1,i2,i3,i4,i5,j)
                  enddo
                  regs(i1,i2,i3,i4,i5,qmax+1) = f * eta * regs(i1,i2,i3,i4,i5,qmax+1)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_rescale

   subroutine k_order_up(bx, nq, qmax, c, regs)
   !< z_{nq+1} = c Delta.
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: nq, qmax              !< Order, highest order.
   real(R_P),    intent(in)    :: c                     !< l_q / (q + 1).
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(regs) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(regs) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  regs(i1,i2,i3,i4,i5,nq+1) = c * regs(i1,i2,i3,i4,i5,qmax+1)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_order_up

   subroutine k_zero(bx, z)
   !< z = 0 over the box.
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(inout) :: z(SELAH_BOUNDS) !< Column.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(z) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(z) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  z(i1,i2,i3,i4,i5) = 0._R_P
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_zero
endmodule selah_nordsieck
