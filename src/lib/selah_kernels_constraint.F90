!< SELAH, L1: the box kernel of the inequality constraints on a step's result.

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):

module selah_kernels_constraint
!< SELAH, L1: the box kernel of the inequality constraints on a step's result.
!<
!< A component may have to stay non-negative (a density, a concentration), positive, non-positive or negative. After
!< the stages of a step, before `finish_step`, the kernel reads the step's result u = q + dt sum_k b_k R_k at each
!< cell (q and the residual registers only read, nothing written) and returns the smallest ratio r of the step that
!< keeps every constrained component admissible, the solution moving along u(r) = q + r (u - q):
!<
!<+ admissible: 1;
!<+ u past the bound and q inside it: q / (q - u), where the straight path crosses the bound;
!<+ u = 0 for a strict constraint (> 0, < 0): 1/2 (no crossing to locate);
!<+ q itself not admissible: 0.
!<
!< The caller reduces it (a min over its boxes and ranks), rejects the step when it is below 1 and redoes it with dt
!< times the ratio times a safety factor below 1 (the step's path is not straight). The constraint of component v is
!< cons(v) = CONSTRAINT_NONE (0), CONSTRAINT_NONNEGATIVE (1), CONSTRAINT_POSITIVE (2), CONSTRAINT_NONPOSITIVE (-1)
!< or CONSTRAINT_NEGATIVE (-2), v counted from the field's first component; cons is device resident. No mask.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_box, only : box, component_dim
implicit none
private
public :: step_constraint_box
public :: CONSTRAINT_NONE, CONSTRAINT_NONNEGATIVE, CONSTRAINT_POSITIVE, CONSTRAINT_NONPOSITIVE, CONSTRAINT_NEGATIVE

integer(I4P), parameter :: CONSTRAINT_NONE        =  0_I4P !< No constraint.
integer(I4P), parameter :: CONSTRAINT_NONNEGATIVE =  1_I4P !< u >= 0.
integer(I4P), parameter :: CONSTRAINT_POSITIVE    =  2_I4P !< u > 0.
integer(I4P), parameter :: CONSTRAINT_NONPOSITIVE = -1_I4P !< u <= 0.
integer(I4P), parameter :: CONSTRAINT_NEGATIVE    = -2_I4P !< u < 0.

contains
   subroutine step_constraint_box(bx, n, dt, coef, regs, q, cons, ratio)
   !< The smallest admissible ratio of the step over the box, u = q + dt sum_{k=1..n} coef(k) regs(k).
   type(box),    intent(in)  :: bx                    !< Box.
   integer(I4P), intent(in)  :: n                     !< Registers summed.
   real(R_P),    intent(in)  :: dt                    !< Time step.
   real(R_P),    intent(in)  :: coef(1:)              !< The weights b [n or more].
   real(R_P),    intent(in)  :: regs(SELAH_BOUNDS,1:) !< Residual registers [..., n or more].
   real(R_P),    intent(in)  :: q(SELAH_BOUNDS)       !< Solution, q^n.
   integer(I4P), intent(in)  :: cons(1:)              !< Constraint per component.
   real(R_P),    intent(out) :: ratio                 !< Smallest admissible ratio (1: every cell admissible).
   real(R_P)                 :: d, u, qq, r           !< Sum, result, q, the cell's ratio.
   integer(I4P)              :: k, c, vl, off         !< Counter, constraint, component map iv = i1 + (i5 - i1) vl + off.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   vl = merge(1_I4P, 0_I4P, component_dim(bx) == 5_I4P)
   off = 1_I4P - bx%lb(component_dim(bx))
   ratio = 1._R_P
   !$acc parallel loop collapse(5) DEVICEVAR(coef, regs, q, cons) private(d, u, qq, r, c, k) reduction(min:ratio) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(coef, regs, q, cons) private(d, u, qq, r, c, k) reduction(min:ratio) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
                  c = cons(i1 + (i5 - i1) * vl + off)
                  if (c /= CONSTRAINT_NONE) then
                     d = 0._R_P
                     !$acc loop seq
                     do k=1, n
                        d = d + coef(k) * regs(i1,i2,i3,i4,i5,k)
                     enddo
                     qq = q(i1,i2,i3,i4,i5)
                     u = qq + dt * d
                     r = 1._R_P
                     if (c > 0_I4P) then ! the bound 0 from above
                        if (u < 0._R_P .or. (c == CONSTRAINT_POSITIVE .and. u == 0._R_P)) then
                           if (qq < 0._R_P .or. (c == CONSTRAINT_POSITIVE .and. qq == 0._R_P)) then
                              r = 0._R_P
                           elseif (u == 0._R_P) then
                              r = 0.5_R_P
                           else
                              r = qq / (qq - u)
                           endif
                        endif
                     else                ! from below
                        if (u > 0._R_P .or. (c == CONSTRAINT_NEGATIVE .and. u == 0._R_P)) then
                           if (qq > 0._R_P .or. (c == CONSTRAINT_NEGATIVE .and. qq == 0._R_P)) then
                              r = 0._R_P
                           elseif (u == 0._R_P) then
                              r = 0.5_R_P
                           else
                              r = qq / (qq - u)
                           endif
                        endif
                     endif
                     ratio = min(ratio, r)
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
   endsubroutine step_constraint_box
endmodule selah_kernels_constraint
