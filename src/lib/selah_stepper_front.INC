   ! The rank-k fronts of the stepper (selah_stepper), included once per rank 1 to 4 with SELAH_FRONT_RANK, its
   ! assumed-shape dimensions SELAH_FRONT_DIMS, the specific names and SELAH_VIEW_BOUNDS. Each front checks that q has
   ! the field's rank and bounds, then passes q to the explicit-shape bridge: the field as the rank-5 array it is in
   ! memory, no copy when it is contiguous (selah_box: the dimensions as rank 5). A device build stops on a strided
   ! array instead (#15 D8): its copy-in at the bridge would be a host copy of device memory.
   subroutine SELAH_BEGIN_STEP(self, bx, q, mask, mask_comp)
   !< begin_step for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call begin_step_x(self, bx, ubq, q, ubm, mask, mask_comp)
   endsubroutine SELAH_BEGIN_STEP

   subroutine SELAH_BEGIN_ITERATION(self, it, bx, q, mask, mask_comp)
   !< begin_iteration for a field of rank k < 5 (a fully implicit scheme, #17).
   class(stepper), intent(inout)        :: self                    !< Stepper.
   integer(I4P),   intent(in)           :: it                      !< Window.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution u^n.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call begin_iteration_x(self, it, bx, ubq, q, ubm, mask, mask_comp)
   endsubroutine SELAH_BEGIN_ITERATION

   subroutine SELAH_BEGIN_STAGE(self, k, bx, dt, q, mask, mask_comp, decay)
   !< begin_stage for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   integer(I4P),   intent(in)           :: k                       !< Stage.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: dt                      !< Time step.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   real(R_P),      intent(in), optional :: decay(SELAH_FRONT_DIMS) !< Decay rate (q's shape).
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   if (present(decay)) then
      call check_contiguous(is_contiguous(decay))
      if (any(shape(decay) /= shape(q))) error stop 'selah stepper: decay must have the shape of q'
   endif
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call begin_stage_x(self, k, bx, dt, ubq, q, ubm, mask, mask_comp, decay)
   endsubroutine SELAH_BEGIN_STAGE

   subroutine SELAH_END_STAGE(self, k, bx, dt, q, mask, mask_comp)
   !< end_stage for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   integer(I4P),   intent(in)           :: k                       !< Stage.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: dt                      !< Time step.
   real(R_P),      intent(inout)        :: q(SELAH_FRONT_DIMS)     !< Solution.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call end_stage_x(self, k, bx, dt, ubq, q, ubm, mask, mask_comp)
   endsubroutine SELAH_END_STAGE

   subroutine SELAH_FINISH_STEP(self, bx, dt, q, dq, mask, mask_comp, decay)
   !< finish_step for a field of rank k < 5.
   class(stepper), intent(inout)           :: self                   !< Stepper.
   type(box),      intent(in)              :: bx                     !< Box of the field's rank.
   real(R_P),      intent(in)              :: dt                     !< Time step.
   real(R_P),      intent(inout)           :: q(SELAH_FRONT_DIMS)    !< Solution.
   real(R_P),      intent(inout), optional :: dq(SELAH_FRONT_DIMS)   !< Step residual (q's shape).
   real(R_P),      intent(in),    optional :: mask(SELAH_FRONT_DIMS) !< Mask (q's rank, its own components).
   integer(I4P),   intent(in),    optional :: mask_comp              !< Mask component.
   real(R_P),      intent(in),    optional :: decay(SELAH_FRONT_DIMS) !< Decay rate (q's shape).
   integer(I4P)                            :: ubq(5), ubm(5)         !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   if (present(dq)) then
      call check_contiguous(is_contiguous(dq))
      if (any(shape(dq) /= shape(q))) error stop 'selah stepper: dq must have the shape of q'
   endif
   if (present(decay)) then
      call check_contiguous(is_contiguous(decay))
      if (any(shape(decay) /= shape(q))) error stop 'selah stepper: decay must have the shape of q'
   endif
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call finish_step_x(self, bx, dt, ubq, q, dq, ubm, mask, mask_comp, decay)
   endsubroutine SELAH_FINISH_STEP

   subroutine SELAH_REJECT_STEP(self, bx, q, mask, mask_comp)
   !< reject_step for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(inout)        :: q(SELAH_FRONT_DIMS)     !< Solution, q^n again.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call reject_step_x(self, bx, ubq, q, ubm, mask, mask_comp)
   endsubroutine SELAH_REJECT_STEP

   subroutine SELAH_DENSE(self, theta, bx, dt, q, u, mask, mask_comp)
   !< dense_output for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   real(R_P),      intent(in)           :: theta                   !< Fraction of the step.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: dt                      !< The step just taken.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution, q^{n+1}.
   real(R_P),      intent(inout)        :: u(SELAH_FRONT_DIMS)     !< Output state (q's shape).
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   call check_contiguous(is_contiguous(u))
   if (any(shape(u) /= shape(q))) error stop 'selah stepper: u must have the shape of q'
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call dense_output_x(self, theta, bx, dt, ubq, q, u, ubm, mask, mask_comp)
   endsubroutine SELAH_DENSE

   subroutine SELAH_HERMITE(self, theta, bx, dt, q, u, r_end, mask, mask_comp)
   !< hermite_output for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   real(R_P),      intent(in)           :: theta                   !< Fraction of the step.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: dt                      !< The step just taken.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution, q^{n+1}.
   real(R_P),      intent(inout)        :: u(SELAH_FRONT_DIMS)     !< Output state (q's shape).
   real(R_P),      intent(in), optional :: r_end(SELAH_FRONT_DIMS) !< F at t^{n+1} (q's shape).
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   call check_contiguous(is_contiguous(u))
   if (any(shape(u) /= shape(q))) error stop 'selah stepper: u must have the shape of q'
   if (present(r_end)) then
      call check_contiguous(is_contiguous(r_end))
      if (any(shape(r_end) /= shape(q))) error stop 'selah stepper: r_end must have the shape of q'
   endif
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call hermite_output_x(self, theta, bx, dt, ubq, q, u, r_end, ubm, mask, mask_comp)
   endsubroutine SELAH_HERMITE

   subroutine SELAH_STEP_ERROR(self, bx, dt, q, atol, rtol, emax, esum, ncells, mask, mask_comp, second)
   !< step_error for a field of rank k < 5.
   class(stepper), intent(in)           :: self                    !< Stepper.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: dt                      !< Time step.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution (q^n).
   real(R_P),      intent(in)           :: atol, rtol              !< Tolerances.
   real(R_P),      intent(out)          :: emax, esum              !< Largest scaled error, sum of the squares.
   integer(I8P),   intent(out)          :: ncells                  !< Cells visited.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   logical,        intent(in), optional :: second                  !< The second estimate (b - b_hat2).
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call step_error_x(self, bx, dt, ubq, q, atol, rtol, emax, esum, ncells, ubm, mask, mask_comp, second)
   endsubroutine SELAH_STEP_ERROR

   subroutine SELAH_STEP_ERROR_TOL(self, bx, dt, q, atol, rtol, emax, esum, ncells, mask, mask_comp, second)
   !< step_error with a tolerance per component for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: dt                      !< Time step.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution (q^n).
   real(R_P),      intent(in)           :: atol(:), rtol(:)        !< Tolerances per component.
   real(R_P),      intent(out)          :: emax, esum              !< Largest scaled error, sum of the squares.
   integer(I8P),   intent(out)          :: ncells                  !< Cells visited.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   logical,        intent(in), optional :: second                  !< The second estimate (b - b_hat2).
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call step_error_tol_x(self, bx, dt, ubq, q, atol, rtol, emax, esum, ncells, ubm, mask, mask_comp, second)
   endsubroutine SELAH_STEP_ERROR_TOL

   subroutine SELAH_STEP_CONSTRAINT(self, bx, dt, q, constraints, ratio)
   !< step_constraint for a field of rank k < 5.
   class(stepper), intent(inout) :: self                 !< Stepper.
   type(box),      intent(in)    :: bx                   !< Box of the field's rank.
   real(R_P),      intent(in)    :: dt                   !< Time step.
   real(R_P),      intent(in)    :: q(SELAH_FRONT_DIMS)  !< Solution (q^n).
   integer(I4P),   intent(in)    :: constraints(:)       !< Constraint per component.
   real(R_P),      intent(out)   :: ratio                !< Smallest admissible ratio.
   integer(I4P)                  :: ubq(5)               !< Upper bounds of q, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   call step_constraint_x(self, bx, dt, ubq, q, constraints, ratio)
   endsubroutine SELAH_STEP_CONSTRAINT

   subroutine SELAH_INIT_NORMS(self, bx, q, atol, rtol, parts, ncells, mask, mask_comp)
   !< initial_step_norms for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution (q^0).
   real(R_P),      intent(in)           :: atol, rtol              !< Tolerances.
   real(R_P),      intent(out)          :: parts(4)                !< The parts of d0 and d1.
   integer(I8P),   intent(out)          :: ncells                  !< Cells visited.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call initial_step_norms_x(self, bx, ubq, q, atol, rtol, parts, ncells, ubm, mask, mask_comp)
   endsubroutine SELAH_INIT_NORMS

   subroutine SELAH_INIT_PROBE(self, bx, h0, q, mask, mask_comp)
   !< initial_step_probe for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: h0                      !< The probe's step.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution (q^0).
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call initial_step_probe_x(self, bx, h0, ubq, q, ubm, mask, mask_comp)
   endsubroutine SELAH_INIT_PROBE

   subroutine SELAH_INIT_DIFF(self, bx, h0, q, atol, rtol, dmax, dsum, ncells, mask, mask_comp)
   !< initial_step_difference for a field of rank k < 5.
   class(stepper), intent(inout)        :: self                    !< Stepper.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: h0                      !< The probe's step.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution (q^0).
   real(R_P),      intent(in)           :: atol, rtol              !< Tolerances.
   real(R_P),      intent(out)          :: dmax, dsum              !< The parts of d2.
   integer(I8P),   intent(out)          :: ncells                  !< Cells visited.
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call initial_step_difference_x(self, bx, h0, ubq, q, atol, rtol, dmax, dsum, ncells, ubm, mask, mask_comp)
   endsubroutine SELAH_INIT_DIFF

   subroutine SELAH_STATE_VIEW(self, u)
   !< The stage state of a field of rank k < 5, with the field's bounds: null when stage_state() is.
   class(stepper), intent(in)      :: self                 !< Stepper.
   real(R_P), pointer, intent(out) :: u(SELAH_FRONT_DIMS)  !< Stage state.
   integer(I4P)                    :: slot                 !< Register slot.
   integer(I4P)                    :: l(5), h(5)           !< Bounds of the field.

   u => null()
   l = self%lbk ; h = self%ubk
   if (self%rank /= SELAH_FRONT_RANK) error stop 'selah stepper: the view does not have the rank of the field'
   slot = state_slot(self)
   if (slot > 0_I4P) u(SELAH_VIEW_BOUNDS) => self%regs(:,:,:,:,:,slot)
   endsubroutine SELAH_STATE_VIEW

   subroutine SELAH_HISTORY_VIEW(self, h, level)
   !< A history level of a field of rank k < 5 (as history(level)), with the field's bounds: null outside the history
   !< forms and for a level the scheme does not keep.
   class(stepper), intent(in)           :: self                 !< Stepper.
   real(R_P), pointer, intent(out)      :: h(SELAH_FRONT_DIMS)  !< History.
   integer(I4P),   intent(in), optional :: level                !< Level (default 1).
   integer(I4P)                         :: l(5), u(5)           !< Bounds of the field.
   integer(I4P)                         :: slot                 !< Register slot.

   h => null()
   l = self%lbk ; u = self%ubk
   if (self%rank /= SELAH_FRONT_RANK) error stop 'selah stepper: the view does not have the rank of the field'
   slot = history_slot(self, level)
   if (slot > 0_I4P) h(SELAH_HISTORY_BOUNDS) => self%regs(:,:,:,:,:,slot)
   endsubroutine SELAH_HISTORY_VIEW

   subroutine SELAH_EXPLICIT_VIEW(self, e)
   !< The explicit part of an implicit multistep step, or of a DIRK's implicit stage, for a field of rank k < 5 (as
   !< explicit_part()), with the field's bounds: null for the explicit schemes.
   class(stepper), intent(in)      :: self                 !< Stepper.
   real(R_P), pointer, intent(out) :: e(SELAH_FRONT_DIMS)  !< Explicit part.
   integer(I4P)                    :: l(5), h(5)           !< Bounds of the field.

   e => null()
   l = self%lbk ; h = self%ubk
   if (self%rank /= SELAH_FRONT_RANK) error stop 'selah stepper: the view does not have the rank of the field'
   if (explicit_slot(self) > 0_I4P) e(SELAH_VIEW_BOUNDS) => self%regs(:,:,:,:,:,explicit_slot(self))
   endsubroutine SELAH_EXPLICIT_VIEW

   subroutine SELAH_RHS_VIEW(self, r)
   !< The residual register of a field of rank k < 5, with the field's bounds: null outside a stage window.
   class(stepper), intent(in)      :: self                 !< Stepper.
   real(R_P), pointer, intent(out) :: r(SELAH_FRONT_DIMS)  !< Residual register.
   integer(I4P)                    :: slot                 !< Register slot.
   integer(I4P)                    :: l(5), h(5)           !< Bounds of the field.

   r => null()
   l = self%lbk ; h = self%ubk
   if (self%rank /= SELAH_FRONT_RANK) error stop 'selah stepper: the view does not have the rank of the field'
   slot = rhs_slot(self)
   if (slot > 0_I4P) r(SELAH_VIEW_BOUNDS) => self%regs(:,:,:,:,:,slot)
   endsubroutine SELAH_RHS_VIEW

   subroutine SELAH_RHS_IM_VIEW(self, r)
   !< The implicit residual register of an IMEX pair for a field of rank k < 5, with the field's bounds: null outside a
   !< stage window and for every other scheme.
   class(stepper), intent(in)      :: self                 !< Stepper.
   real(R_P), pointer, intent(out) :: r(SELAH_FRONT_DIMS)  !< Implicit residual register.
   integer(I4P)                    :: slot                 !< Register slot.
   integer(I4P)                    :: l(5), h(5)           !< Bounds of the field.

   r => null()
   l = self%lbk ; h = self%ubk
   if (self%rank /= SELAH_FRONT_RANK) error stop 'selah stepper: the view does not have the rank of the field'
   slot = rhs_implicit_slot(self)
   if (slot > 0_I4P) r(SELAH_VIEW_BOUNDS) => self%regs(:,:,:,:,:,slot)
   endsubroutine SELAH_RHS_IM_VIEW

   subroutine SELAH_LOOKAHEAD(self, k, bx, dt, q, u, mask, mask_comp)
   !< lookahead for a field of rank k < 5.
   class(stepper), intent(in)           :: self                    !< Stepper.
   integer(I4P),   intent(in)           :: k                       !< Stage.
   type(box),      intent(in)           :: bx                      !< Box of the field's rank.
   real(R_P),      intent(in)           :: dt                      !< Time step.
   real(R_P),      intent(in)           :: q(SELAH_FRONT_DIMS)     !< Solution.
   real(R_P),      intent(inout)        :: u(SELAH_FRONT_DIMS)     !< Look-ahead state (q's shape).
   real(R_P),      intent(in), optional :: mask(SELAH_FRONT_DIMS)  !< Mask (q's rank, its own components).
   integer(I4P),   intent(in), optional :: mask_comp               !< Mask component.
   integer(I4P)                         :: ubq(5), ubm(5)          !< Upper bounds of q and of the mask, as rank 5.

   call check_front(self, bx, SELAH_FRONT_RANK, shape(q, kind=I4P), ubq, is_contiguous(q))
   call check_contiguous(is_contiguous(u))
   if (any(shape(u) /= shape(q))) error stop 'selah stepper: the look-ahead state must have the shape of q'
   ubm = ubq
   if (present(mask)) ubm = front_mask_ub(bx, shape(mask, kind=I4P), is_contiguous(mask))
   call lookahead_x(self, k, bx, dt, ubq, q, u, ubm, mask, mask_comp)
   endsubroutine SELAH_LOOKAHEAD
