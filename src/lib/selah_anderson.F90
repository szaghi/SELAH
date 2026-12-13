!< SELAH, L1: Anderson acceleration of the fixed-point iteration of an implicit stage.

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):

module selah_anderson
!< SELAH, L1: Anderson acceleration of the fixed-point iteration of an implicit stage.
!<
!< The implicit stage U = E + gamma R(U) is the fixed point of G(U) = E + gamma R(U); the plain iteration U <- G(U)
!< contracts only where |gamma lambda| < 1. Anderson's acceleration (Anderson 1965; Walker & Ni 2011, Algorithm AA)
!< mixes the last m iterates instead: with f_k = G(x_k) - x_k and the differences dF_i = f_{i+1} - f_i,
!< dG_i = G(x_{i+1}) - G(x_i) of the last m_k = min(m, k) iterations,
!<
!<    x_{k+1} = G(x_k) - sum_i c_i dG_i,  c = argmin || f_k - sum_i c_i dF_i ||_2.
!<
!< On a linear residual it is a Krylov method (GMRES's iterates, Walker & Ni 2011, with m at least the iterations), so
!< it converges where the plain iteration diverges, with no Jacobian.
!<
!< `anderson_mixing` is driven by its caller inside the stage (D1 of #11): with the stage state x and R(x) in the
!< stage's register, `residual` makes G(x), f and the new differences, and returns the partial sums of the iteration
!< (f.f, G.G, dF_i.dF_new, dF_i.f) over its box; the caller sums them over its boxes and ranks (one reduction per
!< iteration) and asks `converged(sums)`; if not, `mix(bx, x, sums)` writes x_{k+1} into the stage state, by the
!< least-squares solve on the host (the normal equations of the m_k x m_k Gram matrix, by Cholesky; the oldest
!< differences dropped while it is not positive definite to rounding). Its registers (2 m + 2 of the field's size) are
!< allocated at the first `residual`, from the field's bounds, on the device in a device build. Converged means
!< ||f|| <= atol + rtol ||G(x)|| (2-norms over the whole field): then R(x) is the stage's residual, and the stepper's
!< update E + gamma R(x) = G(x).
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_box, only : box, box_wait, box_wait_all, box_device_only
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device
implicit none
private
public :: anderson_mixing, ANDERSON_MAX_DEPTH

integer(I4P), parameter :: ANDERSON_MAX_DEPTH = 16_I4P !< The largest depth m.

type :: anderson_mixing
   !< Anderson acceleration of depth m.
   integer(I4P)           :: m = 0_I4P                 !< Depth.
   real(R_P)              :: atol = 0._R_P             !< Absolute tolerance on ||f||.
   real(R_P)              :: rtol = 1.e-12_R_P         !< Relative tolerance, of ||G(x)||.
   integer(I4P)           :: max_iterations = 100_I4P  !< Iterations before `converged` stops the run.
   integer(I4P)           :: iterations = 0_I4P        !< `residual` calls since `start`.
   integer(I4P)           :: mk = 0_I4P                !< Differences held.
   integer(I4P)           :: newest = 0_I4P            !< The ring slot of the newest difference.
   real(R_P), allocatable :: gram(:,:)                 !< dF_i.dF_j, by ring slot.
   real(R_P), allocatable :: coef(:)                   !< The mixing coefficients, by ring slot (host).
   real(R_P), pointer, contiguous :: coef_d(:) => null()       !< Their device copy.
   real(R_P), pointer, contiguous :: regs(:,:,:,:,:,:) => null() !< f, G(x), then dF and dG by ring slot.
   integer(I4P)           :: lbr(5) = 0_I4P, ubr(5) = -1_I4P !< The registers' bounds.
   contains
      procedure, pass(self) :: initialize !< Depth and tolerances.
      procedure, pass(self) :: destroy    !< Free the registers.
      procedure, pass(self) :: start      !< A new solve.
      procedure, pass(self) :: sums_size  !< The number of partial sums (2 m + 2).
      procedure, pass(self) :: residual   !< G(x), f, the differences; the partial sums of the box.
      procedure, pass(self) :: converged  !< ||f|| within the tolerance, from the reduced sums.
      procedure, pass(self) :: mix        !< x_{k+1} into the stage state.
endtype anderson_mixing

contains
   subroutine initialize(self, m, atol, rtol, max_iterations)
   !< Depth m (1 .. ANDERSON_MAX_DEPTH) and the tolerances (defaults: atol 0, rtol 1e-12, 100 iterations).
   class(anderson_mixing), intent(inout)        :: self           !< Mixing.
   integer(I4P),           intent(in)           :: m              !< Depth.
   real(R_P),              intent(in), optional :: atol           !< Absolute tolerance.
   real(R_P),              intent(in), optional :: rtol           !< Relative tolerance.
   integer(I4P),           intent(in), optional :: max_iterations !< Iterations allowed.
   integer(I4P)                                 :: ierr           !< Status.

   if (m < 1_I4P .or. m > ANDERSON_MAX_DEPTH) error stop 'selah_anderson: depth 1 .. ANDERSON_MAX_DEPTH'
   call self%destroy
   self%m = m
   self%atol = 0._R_P ; if (present(atol)) self%atol = atol
   self%rtol = 1.e-12_R_P ; if (present(rtol)) self%rtol = rtol
   self%max_iterations = 100_I4P ; if (present(max_iterations)) self%max_iterations = max_iterations
   allocate(self%gram(m,m), self%coef(m))
   call dev_alloc(fptr_dev=self%coef_d, ubounds=[m], lbounds=[1_I4P], ierr=ierr)
   call self%start
   endsubroutine initialize

   subroutine destroy(self)
   !< Free the registers.
   class(anderson_mixing), intent(inout) :: self !< Mixing.

   call box_wait_all() ! no queue may still read what is freed (#15 D7)
   if (associated(self%regs)) call dev_free(self%regs)
   if (associated(self%coef_d)) call dev_free(self%coef_d)
   self%regs => null() ; self%coef_d => null()
   if (allocated(self%gram)) deallocate(self%gram, self%coef)
   self%lbr = 0_I4P ; self%ubr = -1_I4P ; self%m = 0_I4P
   endsubroutine destroy

   subroutine start(self)
   !< A new solve: no differences held.
   class(anderson_mixing), intent(inout) :: self !< Mixing.

   self%iterations = 0_I4P ; self%mk = 0_I4P ; self%newest = 0_I4P
   if (allocated(self%gram)) then
      self%gram = 0._R_P ; self%coef = 0._R_P
   endif
   endsubroutine start

   pure function sums_size(self) result(n)
   !< The partial sums `residual` returns: f.f, G.G, then dF_i.dF_new and dF_i.f for the m ring slots.
   class(anderson_mixing), intent(in) :: self !< Mixing.
   integer(I4P)                       :: n    !< Sums.

   n = 2_I4P * self%m + 2_I4P
   endfunction sums_size

   subroutine residual(self, bx, gam, e, r, x, sums)
   !< With r = R(x): G(x) = e + gam r, f = G(x) - x, the new differences dF = f - f_prev, dG = G(x) - G_prev (from the
   !< second call of a solve), and the box's partial sums: sums(1) = f.f, sums(2) = G.G, sums(2 + i) = dF_i.dF_new,
   !< sums(2 + m + i) = dF_i.f (ring slot i; 0 for an empty slot). The caller sums them over its boxes and ranks.
   class(anderson_mixing), intent(inout) :: self             !< Mixing.
   type(box),              intent(in)    :: bx               !< Box.
   real(R_P),              intent(in)    :: gam              !< gamma = dt stage_gamma(k).
   real(R_P),              intent(in)    :: e(SELAH_BOUNDS)  !< Explicit part E.
   real(R_P),              intent(in)    :: r(SELAH_BOUNDS)  !< R(x).
   real(R_P),              intent(in)    :: x(SELAH_BOUNDS)  !< The iterate (the stage state).
   real(R_P),              intent(out)   :: sums(:)          !< Partial sums [2 m + 2].
   integer(I4P)                          :: ierr, i, s       !< Status, counters.
   logical                               :: diff             !< A new difference.

   call box_device_only(bx, 'selah_anderson')
   if (self%m < 1_I4P) error stop 'selah_anderson: initialize first'
   if (size(sums) < self%sums_size()) error stop 'selah_anderson: sums needs sums_size() elements'
   if (any(lbound(x) /= self%lbr) .or. any(ubound(x) /= self%ubr)) then ! the registers, of the field's bounds
      call box_wait_all() ! the old registers may still be read (#15 D7)
      if (associated(self%regs)) call dev_free(self%regs)
      self%lbr = lbound(x) ; self%ubr = ubound(x)
      call dev_alloc(fptr_dev=self%regs, ubounds=[self%ubr, 2_I4P * self%m + 2_I4P], lbounds=[self%lbr, 1_I4P], &
                     ierr=ierr)
      if (self%iterations > 0_I4P) error stop 'selah_anderson: the field changed within a solve'
   endif
   self%iterations = self%iterations + 1_I4P
   diff = self%iterations > 1_I4P
   s = 0_I4P
   if (diff) then
      s = mod(self%newest, self%m) + 1_I4P ! the slot of the new difference (the oldest one when the ring is full)
      self%newest = s
      self%mk = min(self%mk + 1_I4P, self%m)
   endif
   call iterate_kernel(bx, gam, e, r, x, self%regs, self%m, s)
   sums = 0._R_P
   sums(1) = dot(bx, self%regs(:,:,:,:,:,1), self%regs(:,:,:,:,:,1))
   sums(2) = dot(bx, self%regs(:,:,:,:,:,2), self%regs(:,:,:,:,:,2))
   do i=1, self%m
      if (.not. held(self, i)) cycle
      if (diff) sums(2 + i) = dot(bx, self%regs(:,:,:,:,:,2 + i), self%regs(:,:,:,:,:,2 + s))
      sums(2 + self%m + i) = dot(bx, self%regs(:,:,:,:,:,2 + i), self%regs(:,:,:,:,:,1))
   enddo
   endsubroutine residual

   function converged(self, sums) result(yes)
   !< ||f|| <= atol + rtol ||G(x)||, from the caller's reduced sums; an error stop past max_iterations, or when a sum
   !< is not finite (the iteration diverged: Anderson converges for a contractive map, and beyond only with depth
   !< enough for the spectrum).
   class(anderson_mixing), intent(in) :: self    !< Mixing.
   real(R_P),              intent(in) :: sums(:) !< Reduced sums.
   logical                            :: yes     !< Converged.

   if (.not. (sums(1) <= huge(1._R_P) .and. sums(2) <= huge(1._R_P))) & ! NaN or overflow: never converged
      error stop 'selah_anderson: the iteration diverged (a sum is not finite)'
   yes = sqrt(sums(1)) <= self%atol + self%rtol * sqrt(sums(2))
   if (.not. yes .and. self%iterations >= self%max_iterations) &
      error stop 'selah_anderson: no convergence within max_iterations'
   endfunction converged

   subroutine mix(self, bx, x, sums)
   !< x_{k+1} = G(x_k) - sum_i c_i dG_i into the stage state, c from the reduced sums (the plain iteration G(x_k) at
   !< the first call of a solve).
   class(anderson_mixing), intent(inout) :: self            !< Mixing.
   type(box),              intent(in)    :: bx              !< Box.
   real(R_P),              intent(inout) :: x(SELAH_BOUNDS) !< The stage state, x_{k+1} out.
   real(R_P),              intent(in)    :: sums(:)         !< Reduced sums.
   integer(I4P)                          :: i               !< Counter.

   call box_device_only(bx, 'selah_anderson')
   if (self%mk > 0_I4P) then ! the Gram matrix's new row and column
      do i=1, self%m
         if (.not. held(self, i)) cycle
         self%gram(i,self%newest) = sums(2 + i) ; self%gram(self%newest,i) = sums(2 + i)
      enddo
   endif
   call least_squares(self, sums(3 + self%m:2 + 2 * self%m))
   call box_wait(bx) ! the queue may still read the buffer (#15 D7)
   call dev_memcpy_to_device(dst=self%coef_d, src=self%coef)
   call mix_kernel(bx, x, self%regs, self%coef_d, self%m)
   endsubroutine mix

   pure function held(self, i) result(yes)
   !< Ring slot i holds a difference.
   class(anderson_mixing), intent(in) :: self !< Mixing.
   integer(I4P),           intent(in) :: i    !< Slot.
   logical                            :: yes  !< Held.

   ! the mk newest slots: newest, newest - 1, .. (cyclically)
   yes = mod(self%newest - i + self%m, self%m) < self%mk
   endfunction held

   subroutine least_squares(self, b)
   !< The coefficients c (by ring slot) of min ||f - sum c_i dF_i||: the normal equations gram c = b by Cholesky over
   !< the slots held, newest first; while a pivot is not above 1e-13 of its diagonal entry (the differences dependent
   !< to rounding), the oldest slot is dropped.
   class(anderson_mixing), intent(inout) :: self !< Mixing.
   real(R_P),              intent(in)    :: b(:) !< dF_i.f by ring slot.
   real(R_P)                             :: l(ANDERSON_MAX_DEPTH,ANDERSON_MAX_DEPTH), y(ANDERSON_MAX_DEPTH)
   integer(I4P)                          :: idx(ANDERSON_MAX_DEPTH) !< The slots used, newest first.
   integer(I4P)                          :: n, i, j, k             !< Size, counters.
   logical                               :: ok                     !< Positive definite.

   self%coef = 0._R_P
   n = self%mk
   do i=1, n
      idx(i) = mod(self%newest - i + self%m, self%m) + 1_I4P
   enddo
   do while (n > 0_I4P)
      ok = .true.
      l = 0._R_P
      do j=1, n
         l(j,j) = self%gram(idx(j),idx(j)) - sum(l(j,1:j-1)**2)
         if (l(j,j) <= 1.e-13_R_P * self%gram(idx(j),idx(j)) .or. self%gram(idx(j),idx(j)) <= 0._R_P) then
            ok = .false. ; exit
         endif
         l(j,j) = sqrt(l(j,j))
         do i=j + 1, n
            l(i,j) = (self%gram(idx(i),idx(j)) - sum(l(i,1:j-1) * l(j,1:j-1))) / l(j,j)
         enddo
      enddo
      if (ok) exit
      n = n - 1_I4P ! drop the oldest
   enddo
   self%mk = n
   if (n == 0_I4P) return
   do i=1, n ! L y = b, then L^T c = y
      y(i) = (b(idx(i)) - sum(l(i,1:i-1) * y(1:i-1))) / l(i,i)
   enddo
   do i=n, 1, -1
      k = idx(i)
      self%coef(k) = (y(i) - sum([(l(j,i) * self%coef(idx(j)), j=i + 1, n)])) / l(i,i)
   enddo
   endsubroutine least_squares

   subroutine iterate_kernel(bx, gam, e, r, x, regs, m, s)
   !< g = e + gam r, f = g - x; with s > 0 the differences dF(s) = f - f_prev, dG(s) = g - g_prev first; then f and
   !< g into registers 1 and 2.
   type(box),    intent(in)    :: bx                    !< Box.
   real(R_P),    intent(in)    :: gam                   !< gamma.
   real(R_P),    intent(in)    :: e(SELAH_BOUNDS)       !< E.
   real(R_P),    intent(in)    :: r(SELAH_BOUNDS)       !< R(x).
   real(R_P),    intent(in)    :: x(SELAH_BOUNDS)       !< x.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< f, g, dF(1:m), dG(1:m).
   integer(I4P), intent(in)    :: m, s                  !< Depth, the new difference's slot (0: none).
   real(R_P)                   :: g, f                  !< G(x), f.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(e, r, x, regs) private(g, f) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(e, r, x, regs) private(g, f) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(f, g)
#endif
               do i1=lo1, hi1
                  g = e(i1,i2,i3,i4,i5) + gam * r(i1,i2,i3,i4,i5)
                  f = g - x(i1,i2,i3,i4,i5)
                  if (s > 0) then
                     regs(i1,i2,i3,i4,i5,2+s) = f - regs(i1,i2,i3,i4,i5,1)
                     regs(i1,i2,i3,i4,i5,2+m+s) = g - regs(i1,i2,i3,i4,i5,2)
                  endif
                  regs(i1,i2,i3,i4,i5,1) = f
                  regs(i1,i2,i3,i4,i5,2) = g
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine iterate_kernel

   subroutine mix_kernel(bx, x, regs, coef, m)
   !< x = g - sum_i coef(i) dG(i), the slots of coefficient 0 skipped (an empty slot is never read).
   type(box),    intent(in)    :: bx                    !< Box.
   real(R_P),    intent(inout) :: x(SELAH_BOUNDS)       !< x_{k+1}.
   real(R_P),    intent(in)    :: regs(SELAH_BOUNDS,1:) !< f, g, dF, dG.
   real(R_P),    intent(in)    :: coef(1:)              !< Coefficients by slot.
   integer(I4P), intent(in)    :: m                     !< Depth.
   real(R_P)                   :: d                     !< Sum.
   integer(I4P)                :: j                     !< Slot.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(x, regs, coef) private(d, j) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(x, regs, coef) private(d, j) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, j)
#endif
               do i1=lo1, hi1
                  d = regs(i1,i2,i3,i4,i5,2)
                  !$acc loop seq
                  do j=1, m
                     if (coef(j) /= 0._R_P) d = d - coef(j) * regs(i1,i2,i3,i4,i5,2+m+j)
                  enddo
                  x(i1,i2,i3,i4,i5) = d
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine mix_kernel

   function dot(bx, a, b) result(s)
   !< sum a b over the box.
   type(box), intent(in) :: bx              !< Box.
   real(R_P), intent(in) :: a(SELAH_BOUNDS) !< First field.
   real(R_P), intent(in) :: b(SELAH_BOUNDS) !< Second field.
   real(R_P)             :: s               !< Sum.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   s = 0._R_P
   !$acc parallel loop collapse(5) DEVICEVAR(a, b) reduction(+:s) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(a, b) reduction(+:s) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
                  s = s + a(i1,i2,i3,i4,i5) * b(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
   endfunction dot
endmodule selah_anderson
