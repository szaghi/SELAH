!< SELAH, L1: Newton's method for the implicit stages of pointwise stiff terms, diagonal or block-diagonal per cell.

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):

module selah_newton
!< SELAH, L1: Newton's method for the implicit stages of pointwise stiff terms, diagonal or block-diagonal per cell.
!<
!< An implicit stage solves U = E + gamma R(U) (a fixed-point stage of the stepper: `stage_gamma(k)`, gamma = dt
!< stage_gamma(k), E = `explicit_part()`). When the stiff part of R couples only the components of one cell (a
!< relaxation, a chemical source, a collision term), the Jacobian of R is block-diagonal: one ncomp x ncomp block per
!< cell. The Newton iteration U <- U - (I - gamma J)^{-1} (U - E - gamma R(U)) is then a small dense solve per cell,
!< independent of its neighbours: no linear solver across cells, no reduction but the convergence test.
!<
!< `newton_solver` is driven by its caller (the stepper's reverse-communication contract, decision D1 of #11): inside
!< a fixed-point stage, the caller evaluates R at the stage state, then calls `update`, which makes the Newton step in
!< place and returns the step's largest scaled correction on its box; the caller reduces it (a max over its boxes and
!< ranks) and asks `converged`. Two Jacobians:
!<
!<+ `NEWTON_BLOCK`: the caller writes the blocks, jac(cell, v, w) = dR_v/dy_w, an array shaped like the field with one
!<  more dimension of the components (as the stepper's registers): its LU with partial pivoting is made per cell;
!<+ `NEWTON_DIAGONAL`: each component depends on itself only (to the solver's accuracy), dR_v/dy_v by one difference
!<  quotient: `perturb` writes the state y + h (h = sqrt(eps) max(|y|, scale)), the caller evaluates R there too.
!<
!< The correction's scale is atol + rtol |y| per element; `converged(dmax)` is dmax <= 1, the caller's maximum of
!< `update`'s results. A converged iterate is the stage's state: the caller evaluates R there once more (the stage's
!< residual), and the stepper's update E + gamma R(U) returns U to the tolerance (with `iterations=2`, the stage the
!< last one). Every array is device resident in a device build; no mask (a masked cell's residual is the caller's).
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_schemes_firk_transform, only : FIRK_MAX_STAGES
use selah_box, only : box, component_dim, LAYOUT_V_LAST
implicit none
private
public :: newton_solver
public :: NEWTON_DIAGONAL, NEWTON_BLOCK, NEWTON_MAX_BLOCK
public :: newton_firk_update

integer(I4P), parameter :: NEWTON_DIAGONAL  = 1_I4P  !< dR_v/dy_v by a difference quotient.
integer(I4P), parameter :: NEWTON_BLOCK     = 2_I4P  !< The caller's ncomp x ncomp block per cell.
integer(I4P), parameter :: NEWTON_MAX_BLOCK = 16_I4P !< The largest block (components of the box).

type :: newton_solver
   !< Newton's method on U = E + gamma R(U), cell by cell.
   integer(I4P) :: jacobian = NEWTON_BLOCK     !< NEWTON_DIAGONAL or NEWTON_BLOCK.
   real(R_P)    :: atol = 1.e-12_R_P           !< Absolute part of the correction's scale.
   real(R_P)    :: rtol = 1.e-10_R_P           !< Relative part.
   real(R_P)    :: scale = 1._R_P              !< The diagonal form's typical |y| (the smallest perturbation's scale).
   integer(I4P) :: max_iterations = 10_I4P     !< Iterations before `converged` stops the run.
   integer(I4P) :: iterations = 0_I4P          !< Updates since `start`.
   contains
      procedure, pass(self) :: initialize !< Choose the Jacobian and the tolerances.
      procedure, pass(self) :: start      !< A new solve.
      procedure, pass(self) :: perturb    !< The diagonal form's perturbed state y + h.
      procedure, pass(self) :: update     !< One Newton step in place; the box's largest scaled correction.
      procedure, pass(self) :: converged  !< The reduced correction is within the tolerance.
endtype newton_solver

contains
   subroutine initialize(self, jacobian, atol, rtol, scale, max_iterations)
   !< The Jacobian's form and the tolerances (defaults: atol 1e-12, rtol 1e-10, scale 1, 10 iterations).
   class(newton_solver), intent(inout)        :: self           !< Solver.
   integer(I4P),         intent(in)           :: jacobian       !< NEWTON_DIAGONAL or NEWTON_BLOCK.
   real(R_P),            intent(in), optional :: atol           !< Absolute tolerance.
   real(R_P),            intent(in), optional :: rtol           !< Relative tolerance.
   real(R_P),            intent(in), optional :: scale          !< Typical |y| (diagonal form).
   integer(I4P),         intent(in), optional :: max_iterations !< Iterations allowed.

   if (jacobian /= NEWTON_DIAGONAL .and. jacobian /= NEWTON_BLOCK) error stop 'selah_newton: unknown Jacobian form'
   self%jacobian = jacobian
   self%atol = 1.e-12_R_P ; if (present(atol)) self%atol = atol
   self%rtol = 1.e-10_R_P ; if (present(rtol)) self%rtol = rtol
   self%scale = 1._R_P ; if (present(scale)) self%scale = scale
   self%max_iterations = 10_I4P ; if (present(max_iterations)) self%max_iterations = max_iterations
   if (self%atol <= 0._R_P .and. self%rtol <= 0._R_P) error stop 'selah_newton: a tolerance must be positive'
   self%iterations = 0_I4P
   endsubroutine initialize

   subroutine start(self)
   !< A new solve: the iterations counted from zero.
   class(newton_solver), intent(inout) :: self !< Solver.

   self%iterations = 0_I4P
   endsubroutine start

   subroutine perturb(self, bx, y, yp)
   !< The diagonal form's perturbed state over the box, yp = y + h, h = sqrt(eps) max(|y|, scale): the caller
   !< evaluates R(yp) into a register of its own and gives it to `update` with yp.
   class(newton_solver), intent(in)    :: self             !< Solver.
   type(box),            intent(in)    :: bx               !< Box.
   real(R_P),            intent(in)    :: y(SELAH_BOUNDS)  !< State.
   real(R_P),            intent(inout) :: yp(SELAH_BOUNDS) !< Perturbed state.
   real(R_P)                           :: sq, sc           !< sqrt(eps), scale.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   sq = sqrt(epsilon(1._R_P)) ; sc = self%scale
   !$acc parallel loop independent collapse(5) DEVICEVAR(y, yp) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(y, yp) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  yp(i1,i2,i3,i4,i5) = y(i1,i2,i3,i4,i5) + sq * max(abs(y(i1,i2,i3,i4,i5)), sc)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine perturb

   function update(self, bx, gam, e, r, y, jac, rp, yp) result(dmax)
   !< One Newton step over the box, in place: y = y - (I - gam J)^{-1} (y - e - gam r), r = R(y); J from jac
   !< (NEWTON_BLOCK) or from the difference quotient (rp - r)/(yp - y) (NEWTON_DIAGONAL, rp = R(yp), yp from
   !< `perturb`). Returns the box's largest |correction| / (atol + rtol |y|), for the caller to reduce.
   class(newton_solver), intent(inout)        :: self                   !< Solver.
   type(box),            intent(in)           :: bx                     !< Box.
   real(R_P),            intent(in)           :: gam                    !< gamma = dt stage_gamma(k).
   real(R_P),            intent(in)           :: e(SELAH_BOUNDS)        !< Explicit part E.
   real(R_P),            intent(in)           :: r(SELAH_BOUNDS)        !< R(y).
   real(R_P),            intent(inout)        :: y(SELAH_BOUNDS)        !< Iterate, updated.
   real(R_P),            intent(in), optional :: jac(SELAH_BOUNDS,1:)   !< Blocks dR_v/dy_w (NEWTON_BLOCK).
   real(R_P),            intent(in), optional :: rp(SELAH_BOUNDS)       !< R(yp) (NEWTON_DIAGONAL).
   real(R_P),            intent(in), optional :: yp(SELAH_BOUNDS)       !< Perturbed state (NEWTON_DIAGONAL).
   real(R_P)                                  :: dmax                   !< Largest scaled correction.

   self%iterations = self%iterations + 1_I4P
   if (self%jacobian == NEWTON_BLOCK) then
      if (.not. present(jac)) error stop 'selah_newton: update needs jac (NEWTON_BLOCK)'
      if (bx%layout == LAYOUT_V_LAST .and. bx%rank == 5_I4P) then
         dmax = update_block_last(bx, gam, self%atol, self%rtol, e, r, y, jac)
      else
         dmax = update_block_first(bx, gam, self%atol, self%rtol, e, r, y, jac)
      endif
   else
      if (.not. (present(rp) .and. present(yp))) error stop 'selah_newton: update needs rp and yp (NEWTON_DIAGONAL)'
      dmax = update_diagonal(bx, gam, self%atol, self%rtol, e, r, y, rp, yp)
   endif
   endfunction update

   function converged(self, dmax) result(yes)
   !< The caller's maximum of `update`'s results over its boxes and ranks is within the tolerance (dmax <= 1); an
   !< error stop past max_iterations.
   class(newton_solver), intent(in) :: self !< Solver.
   real(R_P),            intent(in) :: dmax !< Reduced largest scaled correction.
   logical                          :: yes  !< Converged.

   yes = dmax <= 1._R_P
   if (.not. yes .and. self%iterations >= self%max_iterations) &
      error stop 'selah_newton: no convergence within max_iterations'
   endfunction converged

   function update_diagonal(bx, gam, atol, rtol, e, r, y, rp, yp) result(dmax)
   !< The diagonal form's step: y = y - (y - e - gam r) / (1 - gam (rp - r)/(yp - y)).
   type(box), intent(in)    :: bx                !< Box.
   real(R_P), intent(in)    :: gam, atol, rtol   !< gamma, tolerances.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS)   !< Explicit part.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS)   !< R(y).
   real(R_P), intent(inout) :: y(SELAH_BOUNDS)   !< Iterate.
   real(R_P), intent(in)    :: rp(SELAH_BOUNDS)  !< R(yp).
   real(R_P), intent(in)    :: yp(SELAH_BOUNDS)  !< Perturbed state.
   real(R_P)                :: dmax              !< Largest scaled correction.
   real(R_P)                :: dj, d             !< Diagonal of the Jacobian, correction.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   dmax = 0._R_P
   !$acc parallel loop independent collapse(5) DEVICEVAR(e, r, y, rp, yp) private(dj, d) reduction(max:dmax) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(e, r, y, rp, yp) private(dj, d) reduction(max:dmax) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
                  dj = (rp(i1,i2,i3,i4,i5) - r(i1,i2,i3,i4,i5)) / (yp(i1,i2,i3,i4,i5) - y(i1,i2,i3,i4,i5))
                  d = (y(i1,i2,i3,i4,i5) - e(i1,i2,i3,i4,i5) - gam * r(i1,i2,i3,i4,i5)) / (1._R_P - gam * dj)
                  y(i1,i2,i3,i4,i5) = y(i1,i2,i3,i4,i5) - d
                  dmax = max(dmax, abs(d) / (atol + rtol * abs(y(i1,i2,i3,i4,i5))))
               enddo
            enddo
         enddo
      enddo
   enddo
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
   endfunction update_diagonal

   function update_block_first(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block form's step, the components first (v, i, j, k, b): the cells are (i, j, k, b); the kernel of the box's
   !< block width (#15 3.1, D5 = A: exact widths 1 to 14 since 2026-12-17, the class 16 for 15 and 16).
   type(box), intent(in)    :: bx                    !< Box.
   real(R_P), intent(in)    :: gam, atol, rtol       !< gamma, tolerances.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS)       !< Explicit part.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS)       !< R(y).
   real(R_P), intent(inout) :: y(SELAH_BOUNDS)       !< Iterate.
   real(R_P), intent(in)    :: jac(SELAH_BOUNDS,1:)  !< Blocks.
   real(R_P)                :: dmax                  !< Largest scaled correction.

   select case(bx%hi(1) - bx%lo(1) + 1_I4P)
   case(1) ; dmax = update_block_first_w1(bx, gam, atol, rtol, e, r, y, jac)
   case(2) ; dmax = update_block_first_w2(bx, gam, atol, rtol, e, r, y, jac)
   case(3) ; dmax = update_block_first_w3(bx, gam, atol, rtol, e, r, y, jac)
   case(4) ; dmax = update_block_first_w4(bx, gam, atol, rtol, e, r, y, jac)
   case(5) ; dmax = update_block_first_w5(bx, gam, atol, rtol, e, r, y, jac)
   case(6) ; dmax = update_block_first_w6(bx, gam, atol, rtol, e, r, y, jac)
   case(7) ; dmax = update_block_first_w7(bx, gam, atol, rtol, e, r, y, jac)
   case(8) ; dmax = update_block_first_w8(bx, gam, atol, rtol, e, r, y, jac)
   case(9) ; dmax = update_block_first_w9(bx, gam, atol, rtol, e, r, y, jac)
   case(10) ; dmax = update_block_first_w10(bx, gam, atol, rtol, e, r, y, jac)
   case(11) ; dmax = update_block_first_w11(bx, gam, atol, rtol, e, r, y, jac)
   case(12) ; dmax = update_block_first_w12(bx, gam, atol, rtol, e, r, y, jac)
   case(13) ; dmax = update_block_first_w13(bx, gam, atol, rtol, e, r, y, jac)
   case(14) ; dmax = update_block_first_w14(bx, gam, atol, rtol, e, r, y, jac)
   case default ; dmax = update_block_first_w16(bx, gam, atol, rtol, e, r, y, jac)
   endselect
   endfunction update_block_first

   function update_block_last(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block form's step, the components last (b, i, j, k, v): the cells are (b, i, j, k); the kernel of the box's
   !< block width (#15 3.1).
   type(box), intent(in)    :: bx                    !< Box.
   real(R_P), intent(in)    :: gam, atol, rtol       !< gamma, tolerances.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS)       !< Explicit part.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS)       !< R(y).
   real(R_P), intent(inout) :: y(SELAH_BOUNDS)       !< Iterate.
   real(R_P), intent(in)    :: jac(SELAH_BOUNDS,1:)  !< Blocks.
   real(R_P)                :: dmax                  !< Largest scaled correction.

   select case(bx%hi(5) - bx%lo(5) + 1_I4P)
   case(1) ; dmax = update_block_last_w1(bx, gam, atol, rtol, e, r, y, jac)
   case(2) ; dmax = update_block_last_w2(bx, gam, atol, rtol, e, r, y, jac)
   case(3) ; dmax = update_block_last_w3(bx, gam, atol, rtol, e, r, y, jac)
   case(4) ; dmax = update_block_last_w4(bx, gam, atol, rtol, e, r, y, jac)
   case(5) ; dmax = update_block_last_w5(bx, gam, atol, rtol, e, r, y, jac)
   case(6) ; dmax = update_block_last_w6(bx, gam, atol, rtol, e, r, y, jac)
   case(7) ; dmax = update_block_last_w7(bx, gam, atol, rtol, e, r, y, jac)
   case(8) ; dmax = update_block_last_w8(bx, gam, atol, rtol, e, r, y, jac)
   case(9) ; dmax = update_block_last_w9(bx, gam, atol, rtol, e, r, y, jac)
   case(10) ; dmax = update_block_last_w10(bx, gam, atol, rtol, e, r, y, jac)
   case(11) ; dmax = update_block_last_w11(bx, gam, atol, rtol, e, r, y, jac)
   case(12) ; dmax = update_block_last_w12(bx, gam, atol, rtol, e, r, y, jac)
   case(13) ; dmax = update_block_last_w13(bx, gam, atol, rtol, e, r, y, jac)
   case(14) ; dmax = update_block_last_w14(bx, gam, atol, rtol, e, r, y, jac)
   case default ; dmax = update_block_last_w16(bx, gam, atol, rtol, e, r, y, jac)
   endselect
   endfunction update_block_last

   function newton_firk_update(bx, s, dt, t, ti, gam, alp, bet, z, r, y, jac, atol, rtol) result(dmax)
   !< One simplified Newton step of the coupled stages of a fully implicit Runge–Kutta scheme over the box, in place
   !< (#17, 2.2): Z - dt (A x I) R(Y) = 0 with J frozen, through T^-1 A^-1 T = Lambda (firk_transformation): per cell
   !< one real (gam/dt I - J) and one complex ((alp - i bet)/dt I - J) m x m solve for s = 3, the complex one for s = 2,
   !< two complex ones, one per pair (alp(k) - i bet(k))/dt I - J, for s = 4 (#19 2.2).
   !< z, r and y hold the s stage increments Z_j, residuals R(Y_j) and states Y_j (one register each, the last
   !< dimension); jac(cell, v, w) = dR_v/dy_w, the caller's block (as NEWTON_BLOCK). Returns the box's largest
   !< |dZ| / (atol + rtol |Y|) (defaults 1e-12, 1e-10), for the caller to reduce over its boxes and ranks.
   type(box),    intent(in)           :: bx                   !< Box.
   integer(I4P), intent(in)           :: s                    !< Stages, 2, 3 or 4.
   real(R_P),    intent(in)           :: dt                   !< Time step.
   real(R_P),    intent(in)           :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES)  !< T (the leading s x s part).
   real(R_P),    intent(in)           :: ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES) !< T^-1 (the leading s x s part).
   real(R_P),    intent(in)           :: gam                  !< Lambda's real eigenvalue (s = 3).
   real(R_P),    intent(in)           :: alp(FIRK_MAX_STAGES/2), bet(FIRK_MAX_STAGES/2) !< Its complex pairs (s/2).
   real(R_P),    intent(inout)        :: z(SELAH_BOUNDS,1:)   !< Stage increments, updated.
   real(R_P),    intent(in)           :: r(SELAH_BOUNDS,1:)   !< Residuals R(Y_j).
   real(R_P),    intent(in)           :: y(SELAH_BOUNDS,1:)   !< Stage states Y_j.
   real(R_P),    intent(in)           :: jac(SELAH_BOUNDS,1:) !< Blocks dR_v/dy_w.
   real(R_P),    intent(in), optional :: atol                 !< Absolute part of the correction's scale.
   real(R_P),    intent(in), optional :: rtol                 !< Relative part.
   real(R_P)                          :: dmax                 !< Largest scaled correction.
   real(R_P)                          :: at, rt               !< Tolerances.

   at = 1.e-12_R_P ; if (present(atol)) at = atol
   rt = 1.e-10_R_P ; if (present(rtol)) rt = rtol
   if (s < 2_I4P .or. s > 4_I4P) error stop 'selah_newton: the fully implicit step has 2, 3 or 4 stages (#17, #19)'
   if (dt <= 0._R_P) error stop 'selah_newton: the fully implicit step needs dt > 0'
   if (bx%layout == LAYOUT_V_LAST .and. bx%rank == 5_I4P) then
      if (s == 2_I4P) then
         select case(bx%hi(5) - bx%lo(5) + 1_I4P)
         case(1) ; dmax = firk_last_s2_w1(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(2) ; dmax = firk_last_s2_w2(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(3) ; dmax = firk_last_s2_w3(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(4) ; dmax = firk_last_s2_w4(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(5) ; dmax = firk_last_s2_w5(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(6) ; dmax = firk_last_s2_w6(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(7) ; dmax = firk_last_s2_w7(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(8) ; dmax = firk_last_s2_w8(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(9) ; dmax = firk_last_s2_w9(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(10) ; dmax = firk_last_s2_w10(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(11) ; dmax = firk_last_s2_w11(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(12) ; dmax = firk_last_s2_w12(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(13) ; dmax = firk_last_s2_w13(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case default ; dmax = firk_last_s2_w16(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         endselect
      elseif (s == 3_I4P) then
         select case(bx%hi(5) - bx%lo(5) + 1_I4P)
         case(1) ; dmax = firk_last_s3_w1(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(2) ; dmax = firk_last_s3_w2(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(3) ; dmax = firk_last_s3_w3(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(4) ; dmax = firk_last_s3_w4(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(5) ; dmax = firk_last_s3_w5(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(6) ; dmax = firk_last_s3_w6(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(7) ; dmax = firk_last_s3_w7(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(8) ; dmax = firk_last_s3_w8(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(9) ; dmax = firk_last_s3_w9(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(10) ; dmax = firk_last_s3_w10(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(11) ; dmax = firk_last_s3_w11(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case default ; dmax = firk_last_s3_w16(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         endselect
      else
         select case(bx%hi(5) - bx%lo(5) + 1_I4P)
         case(1) ; dmax = firk_last_s4_w1(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(2) ; dmax = firk_last_s4_w2(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(3) ; dmax = firk_last_s4_w3(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(4) ; dmax = firk_last_s4_w4(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(5) ; dmax = firk_last_s4_w5(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(6) ; dmax = firk_last_s4_w6(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(7) ; dmax = firk_last_s4_w7(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(8) ; dmax = firk_last_s4_w8(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(9) ; dmax = firk_last_s4_w9(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(10) ; dmax = firk_last_s4_w10(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case default ; dmax = firk_last_s4_w16(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         endselect
      endif
   else
      if (s == 2_I4P) then
         select case(bx%hi(1) - bx%lo(1) + 1_I4P)
         case(1) ; dmax = firk_first_s2_w1(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(2) ; dmax = firk_first_s2_w2(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(3) ; dmax = firk_first_s2_w3(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(4) ; dmax = firk_first_s2_w4(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(5) ; dmax = firk_first_s2_w5(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(6) ; dmax = firk_first_s2_w6(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(7) ; dmax = firk_first_s2_w7(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(8) ; dmax = firk_first_s2_w8(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(9) ; dmax = firk_first_s2_w9(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(10) ; dmax = firk_first_s2_w10(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(11) ; dmax = firk_first_s2_w11(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(12) ; dmax = firk_first_s2_w12(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(13) ; dmax = firk_first_s2_w13(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case default ; dmax = firk_first_s2_w16(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         endselect
      elseif (s == 3_I4P) then
         select case(bx%hi(1) - bx%lo(1) + 1_I4P)
         case(1) ; dmax = firk_first_s3_w1(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(2) ; dmax = firk_first_s3_w2(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(3) ; dmax = firk_first_s3_w3(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(4) ; dmax = firk_first_s3_w4(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(5) ; dmax = firk_first_s3_w5(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(6) ; dmax = firk_first_s3_w6(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(7) ; dmax = firk_first_s3_w7(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(8) ; dmax = firk_first_s3_w8(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(9) ; dmax = firk_first_s3_w9(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(10) ; dmax = firk_first_s3_w10(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(11) ; dmax = firk_first_s3_w11(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case default ; dmax = firk_first_s3_w16(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         endselect
      else
         select case(bx%hi(1) - bx%lo(1) + 1_I4P)
         case(1) ; dmax = firk_first_s4_w1(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(2) ; dmax = firk_first_s4_w2(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(3) ; dmax = firk_first_s4_w3(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(4) ; dmax = firk_first_s4_w4(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(5) ; dmax = firk_first_s4_w5(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(6) ; dmax = firk_first_s4_w6(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(7) ; dmax = firk_first_s4_w7(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(8) ; dmax = firk_first_s4_w8(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(9) ; dmax = firk_first_s4_w9(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case(10) ; dmax = firk_first_s4_w10(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         case default ; dmax = firk_first_s4_w16(bx, dt, t, ti, gam, alp, bet, at, rt, z, r, y, jac)
         endselect
      endif
   endif
   endfunction newton_firk_update

   ! ---- the block kernels, one per layout and width (#15 3.1): each included once in a procedure of its own
   function update_block_first_w1(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 1 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w1

   function update_block_first_w2(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 2 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w2

   function update_block_first_w3(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 3 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w3

   function update_block_first_w4(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 4 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w4

   function update_block_first_w5(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 5 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w5

   function update_block_first_w6(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 6 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w6

   function update_block_first_w7(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 7 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w7

   function update_block_first_w8(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 8 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w8

   function update_block_first_w9(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 9 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w9

   function update_block_first_w10(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 10 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w10

   function update_block_first_w11(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 11 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 11
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w11

   function update_block_first_w12(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 12 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 12
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w12

   function update_block_first_w13(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 13 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 13
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w13

   function update_block_first_w14(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 14 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 14
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w14

   function update_block_first_w16(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components first, block width 16 (up to).
#define NW_CELL(v) v,ia,ib,ic,id
#define NW_W 16
#define NW_N nc
#include "selah_newton_block_proc.INC"
#undef NW_N
#undef NW_W
#undef NW_CELL
   endfunction update_block_first_w16

   function update_block_last_w1(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 1 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w1

   function update_block_last_w2(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 2 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w2

   function update_block_last_w3(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 3 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w3

   function update_block_last_w4(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 4 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w4

   function update_block_last_w5(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 5 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w5

   function update_block_last_w6(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 6 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w6

   function update_block_last_w7(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 7 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w7

   function update_block_last_w8(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 8 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w8

   function update_block_last_w9(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 9 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w9

   function update_block_last_w10(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 10 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w10

   function update_block_last_w11(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 11 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 11
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w11

   function update_block_last_w12(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 12 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 12
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w12

   function update_block_last_w13(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 13 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 13
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w13

   function update_block_last_w14(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 14 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 14
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_block_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w14

   function update_block_last_w16(bx, gam, atol, rtol, e, r, y, jac) result(dmax)
   !< The block step, components last, block width 16 (up to).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define NW_W 16
#define NW_N nc
#include "selah_newton_block_proc.INC"
#undef NW_N
#undef NW_W
#undef NW_LAST
#undef NW_CELL
   endfunction update_block_last_w16

   ! ---- the fully implicit kernels, one per layout, stage count and width (#17 2.2)
   function firk_first_s2_w1(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 1 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w1

   function firk_first_s2_w2(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 2 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w2

   function firk_first_s2_w3(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 3 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w3

   function firk_first_s2_w4(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 4 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w4

   function firk_first_s2_w5(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 5 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w5

   function firk_first_s2_w6(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 6 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w6

   function firk_first_s2_w7(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 7 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w7

   function firk_first_s2_w8(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 8 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w8

   function firk_first_s2_w9(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 9 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w9

   function firk_first_s2_w10(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 10 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w10

   function firk_first_s2_w11(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 11 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 11
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w11

   function firk_first_s2_w12(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 12 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 12
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w12

   function firk_first_s2_w13(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 13 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 13
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w13

   function firk_first_s2_w16(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 2 stages, block width 16 (up to).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 2
#define NW_W 16
#define NW_N nc
#include "selah_newton_firk_proc.INC"
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s2_w16

   function firk_first_s3_w1(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 1 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w1

   function firk_first_s3_w2(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 2 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w2

   function firk_first_s3_w3(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 3 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w3

   function firk_first_s3_w4(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 4 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w4

   function firk_first_s3_w5(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 5 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w5

   function firk_first_s3_w6(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 6 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w6

   function firk_first_s3_w7(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 7 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w7

   function firk_first_s3_w8(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 8 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w8

   function firk_first_s3_w9(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 9 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w9

   function firk_first_s3_w10(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 10 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w10

   function firk_first_s3_w11(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 11 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 11
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w11

   function firk_first_s3_w16(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 3 stages, block width 16 (up to).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 3
#define NW_W 16
#define NW_N nc
#include "selah_newton_firk_proc.INC"
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s3_w16

   function firk_first_s4_w1(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 1 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w1

   function firk_first_s4_w2(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 2 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w2

   function firk_first_s4_w3(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 3 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w3

   function firk_first_s4_w4(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 4 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w4

   function firk_first_s4_w5(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 5 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w5

   function firk_first_s4_w6(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 6 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w6

   function firk_first_s4_w7(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 7 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w7

   function firk_first_s4_w8(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 8 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w8

   function firk_first_s4_w9(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 9 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w9

   function firk_first_s4_w10(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 10 (exact).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w10

   function firk_first_s4_w16(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components first, 4 stages, block width 16 (up to).
#define NW_CELL(v) v,ia,ib,ic,id
#define FK_S 4
#define NW_W 16
#define NW_N nc
#include "selah_newton_firk_proc.INC"
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_CELL
   endfunction firk_first_s4_w16

   function firk_last_s2_w1(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 1 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w1

   function firk_last_s2_w2(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 2 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w2

   function firk_last_s2_w3(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 3 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w3

   function firk_last_s2_w4(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 4 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w4

   function firk_last_s2_w5(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 5 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w5

   function firk_last_s2_w6(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 6 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w6

   function firk_last_s2_w7(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 7 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w7

   function firk_last_s2_w8(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 8 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w8

   function firk_last_s2_w9(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 9 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w9

   function firk_last_s2_w10(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 10 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w10

   function firk_last_s2_w11(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 11 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 11
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w11

   function firk_last_s2_w12(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 12 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 12
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w12

   function firk_last_s2_w13(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 13 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 13
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w13

   function firk_last_s2_w16(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 2 stages, block width 16 (up to).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 2
#define NW_W 16
#define NW_N nc
#include "selah_newton_firk_proc.INC"
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s2_w16

   function firk_last_s3_w1(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 1 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w1

   function firk_last_s3_w2(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 2 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w2

   function firk_last_s3_w3(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 3 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w3

   function firk_last_s3_w4(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 4 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w4

   function firk_last_s3_w5(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 5 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w5

   function firk_last_s3_w6(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 6 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w6

   function firk_last_s3_w7(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 7 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w7

   function firk_last_s3_w8(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 8 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w8

   function firk_last_s3_w9(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 9 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w9

   function firk_last_s3_w10(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 10 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w10

   function firk_last_s3_w11(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 11 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 11
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w11

   function firk_last_s3_w16(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 3 stages, block width 16 (up to).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 3
#define NW_W 16
#define NW_N nc
#include "selah_newton_firk_proc.INC"
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s3_w16

   function firk_last_s4_w1(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 1 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 1
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w1

   function firk_last_s4_w2(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 2 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 2
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w2

   function firk_last_s4_w3(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 3 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 3
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w3

   function firk_last_s4_w4(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 4 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 4
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w4

   function firk_last_s4_w5(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 5 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 5
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w5

   function firk_last_s4_w6(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 6 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 6
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w6

   function firk_last_s4_w7(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 7 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 7
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w7

   function firk_last_s4_w8(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 8 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 8
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w8

   function firk_last_s4_w9(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 9 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 9
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w9

   function firk_last_s4_w10(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 10 (exact).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 10
#define NW_EXACT
#define NW_N NW_W
#include "selah_newton_firk_proc.INC"
#undef NW_EXACT
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w10

   function firk_last_s4_w16(bx, dt, t, ti, gam, alp, bet, atol, rtol, z, r, y, jac) result(dmax)
   !< The fully implicit step, components last, 4 stages, block width 16 (up to).
#define NW_CELL(v) ia,ib,ic,id,v
#define NW_LAST
#define FK_S 4
#define NW_W 16
#define NW_N nc
#include "selah_newton_firk_proc.INC"
#undef NW_N
#undef NW_W
#undef FK_S
#undef NW_LAST
#undef NW_CELL
   endfunction firk_last_s4_w16
endmodule selah_newton
