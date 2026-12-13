!< SELAH, L1: matrix-free Newton–GMRES for an implicit stage whose stiff part couples the cells.

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):

module selah_newton_krylov
!< SELAH, L1: matrix-free Newton–GMRES for an implicit stage whose stiff part couples the cells.
!<
!< The implicit stage solves F(U) = U - E - gamma R(U) = 0. When the stiff part of R couples the cells (diffusion, a
!< pressure), its Jacobian is a sparse operator SELAH never sees: Newton's step J d = -F is solved by restarted GMRES
!< (Saad & Schultz 1986) on products J z = z - gamma (R(U + eps z) - R(U)) / eps, one residual of the caller's per
!< Krylov iteration (Knoll & Keyes 2004, eps = sqrt(eps_mach) (1 + ||U||) / ||z||). Each GMRES cycle of at most m
!< iterations (m <= 16) is one Newton step: then the true F at the new iterate is evaluated, and a cycle stops early
!< when its residual estimate is below `forcing` times ||F||. On a linear R this is restarted GMRES itself.
!<
!< The orthogonalisation is classical Gram–Schmidt, the j + 1 inner products of the new vector w with the basis and
!< w.w one fused reduction per iteration; the new vector's norm follows from Pythagoras, and when it kept less than
!< a tenth of ||w|| (where Pythagoras loses two digits) a second pass, one more reduction, reorthogonalises it. A right
!< preconditioner M is the caller's: GMRES solves J M^{-1} y = -F, and d = M^{-1} V y.
!<
!< `newton_krylov` is driven by its caller inside the implicit stage (reverse communication, D1 of #11): `start` takes
!< the stage's views (E, the iterate U: the stage state, the stage's residual register); then, while `request()` is not
!< NK_DONE, the caller does what it asks and calls `advance`:
!<
!<+ NK_RESIDUAL: R at `state_view()` into `residual_view()` (the stage state and register, or the perturbed state and
!<  the solver's own register);
!<+ NK_REDUCE: sum `sums(1:nsums)` over the boxes and ranks (nothing to do with one box on one rank);
!<+ NK_PRECONDITION: `precondition_out() = M^{-1} precondition_in()` (asked only with `preconditioned=.true.`).
!<
!< At NK_DONE ||F(U)|| <= atol + rtol ||U|| (2-norms over the field): the stage state is U, the stage's register
!< R(U), and the stepper's update E + gamma R(U) returns U. Its registers (m + 4 of the field's size, on the device in
!< a device build) are allocated at the first `start`, from the field's bounds.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_box, only : box, box_wait, box_wait_all, box_device_only
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device
implicit none
private
public :: newton_krylov, NK_MAX_RESTART
public :: NK_DONE, NK_RESIDUAL, NK_REDUCE, NK_PRECONDITION

integer(I4P), parameter :: NK_MAX_RESTART  = 16_I4P !< The longest GMRES cycle m.
integer(I4P), parameter :: NK_DONE         = 0_I4P  !< Converged.
integer(I4P), parameter :: NK_RESIDUAL     = 1_I4P  !< Evaluate R at state_view() into residual_view().
integer(I4P), parameter :: NK_REDUCE       = 2_I4P  !< Sum sums(1:nsums) over the boxes and ranks.
integer(I4P), parameter :: NK_PRECONDITION = 3_I4P  !< precondition_out() = M^{-1} precondition_in().

! the solver's states (what the pending request is for)
integer(I4P), parameter :: S_OUTER_RES = 1_I4P, S_OUTER_NORM = 2_I4P, S_PREC = 3_I4P, S_PREC_NORM = 4_I4P, &
                           S_KRYLOV_RES = 5_I4P, S_CGS1 = 6_I4P, S_CGS2 = 7_I4P, S_UPDATE_PREC = 8_I4P, &
                           S_DONE = 0_I4P

type :: newton_krylov
   !< Matrix-free Newton–GMRES on U = E + gamma R(U).
   integer(I4P)           :: m = 16_I4P                  !< GMRES cycle (restart) length.
   real(R_P)              :: atol = 0._R_P               !< Absolute tolerance on ||F||.
   real(R_P)              :: rtol = 1.e-10_R_P           !< Relative tolerance, of ||U||.
   real(R_P)              :: forcing = 1.e-4_R_P         !< A cycle stops at forcing ||F||.
   logical                :: preconditioned = .false.    !< The caller applies M^{-1}.
   integer(I4P)           :: max_newton = 50_I4P         !< Newton steps (cycles) allowed.
   integer(I4P)           :: newton = 0_I4P              !< Newton steps of this solve.
   integer(I4P)           :: krylov = 0_I4P              !< Krylov iterations of this solve.
   integer(I4P)           :: reductions = 0_I4P          !< Reductions asked in the Krylov iterations.
   integer(I4P)           :: reorthogonalisations = 0_I4P !< Second Gram–Schmidt passes.
   integer(I4P)           :: residuals = 0_I4P           !< Residuals asked.
   real(R_P)              :: sums(NK_MAX_RESTART + 2) = 0._R_P !< The partial sums to reduce.
   integer(I4P)           :: nsums = 0_I4P               !< How many.
   integer(I4P)           :: req = NK_DONE               !< The pending request.
   ! private state
   integer(I4P)           :: state = S_DONE              !< What the pending request is for.
   integer(I4P)           :: j = 0_I4P                   !< The Krylov iteration within the cycle.
   real(R_P)              :: gam = 0._R_P                !< gamma.
   real(R_P)              :: beta = 0._R_P               !< ||F|| at the cycle's start.
   real(R_P)              :: ynorm = 0._R_P              !< ||U||.
   real(R_P)              :: eps = 0._R_P                !< The difference quotient's step.
   real(R_P)              :: ww = 0._R_P                 !< w.w of the current iteration.
   real(R_P)              :: h(NK_MAX_RESTART + 1,NK_MAX_RESTART) = 0._R_P !< Hessenberg matrix, rotated.
   real(R_P)              :: g(NK_MAX_RESTART + 1) = 0._R_P !< The rotated right-hand side.
   real(R_P)              :: cs(NK_MAX_RESTART) = 0._R_P, sn(NK_MAX_RESTART) = 0._R_P !< Givens rotations.
   real(R_P), pointer, contiguous :: coef_d(:) => null()         !< Coefficients for the device kernels.
   real(R_P), pointer, contiguous :: regs(:,:,:,:,:,:) => null() !< V(1 .. m + 1), Z, U + eps z, R(U + eps z).
   integer(I4P)           :: lbr(5) = 0_I4P, ubr(5) = -1_I4P !< The registers' bounds.
   real(R_P), pointer, contiguous :: e(:,:,:,:,:) => null()      !< E (the stage's).
   real(R_P), pointer, contiguous :: y(:,:,:,:,:) => null()      !< U (the stage state).
   real(R_P), pointer, contiguous :: r(:,:,:,:,:) => null()      !< R(U) (the stage's register).
   contains
      procedure, pass(self) :: initialize       !< Cycle length, tolerances, preconditioning.
      procedure, pass(self) :: destroy          !< Free the registers.
      procedure, pass(self) :: start            !< A new solve in the stage.
      procedure, pass(self) :: request          !< The pending request.
      procedure, pass(self) :: advance          !< The request done: on to the next.
      procedure, pass(self) :: state_view       !< Where R is evaluated (NK_RESIDUAL).
      procedure, pass(self) :: residual_view    !< Where R is written (NK_RESIDUAL).
      procedure, pass(self) :: precondition_in  !< M^{-1}'s argument (NK_PRECONDITION).
      procedure, pass(self) :: precondition_out !< M^{-1}'s result (NK_PRECONDITION).
endtype newton_krylov

contains
   subroutine initialize(self, m, atol, rtol, forcing, preconditioned, max_newton)
   !< GMRES cycle m (1 .. NK_MAX_RESTART, default 16); tolerances (defaults: atol 0, rtol 1e-10, forcing 1e-4);
   !< preconditioned (default .false.); Newton steps allowed (default 50).
   class(newton_krylov), intent(inout)        :: self           !< Solver.
   integer(I4P),         intent(in), optional :: m              !< Cycle length.
   real(R_P),            intent(in), optional :: atol, rtol     !< Tolerances on ||F||.
   real(R_P),            intent(in), optional :: forcing        !< A cycle's relative tolerance.
   logical,              intent(in), optional :: preconditioned !< The caller applies M^{-1}.
   integer(I4P),         intent(in), optional :: max_newton     !< Newton steps allowed.
   integer(I4P)                               :: ierr           !< Status.

   call self%destroy
   self%m = 16_I4P ; if (present(m)) self%m = m
   if (self%m < 1_I4P .or. self%m > NK_MAX_RESTART) error stop 'selah_newton_krylov: m in 1 .. NK_MAX_RESTART'
   self%atol = 0._R_P ; if (present(atol)) self%atol = atol
   self%rtol = 1.e-10_R_P ; if (present(rtol)) self%rtol = rtol
   self%forcing = 1.e-4_R_P ; if (present(forcing)) self%forcing = forcing
   self%preconditioned = .false. ; if (present(preconditioned)) self%preconditioned = preconditioned
   self%max_newton = 50_I4P ; if (present(max_newton)) self%max_newton = max_newton
   call dev_alloc(fptr_dev=self%coef_d, ubounds=[NK_MAX_RESTART + 1_I4P], lbounds=[1_I4P], ierr=ierr)
   endsubroutine initialize

   subroutine destroy(self)
   !< Free the registers.
   class(newton_krylov), intent(inout) :: self !< Solver.

   call box_wait_all() ! no queue may still read what is freed (#15 D7)
   if (associated(self%regs)) call dev_free(self%regs)
   if (associated(self%coef_d)) call dev_free(self%coef_d)
   self%regs => null() ; self%coef_d => null()
   self%lbr = 0_I4P ; self%ubr = -1_I4P
   self%e => null() ; self%y => null() ; self%r => null()
   self%req = NK_DONE ; self%state = S_DONE
   endsubroutine destroy

   subroutine start(self, gam, e, y, r)
   !< A new solve of U = e + gam R(U) from the iterate in y (the stage state), r the stage's residual register: the
   !< first request is R(U) into r.
   class(newton_krylov), intent(inout)      :: self              !< Solver.
   real(R_P),            intent(in)         :: gam               !< gamma = dt stage_gamma(k).
   real(R_P), pointer,   intent(in)         :: e(:,:,:,:,:)      !< E (the stepper's view, its bounds).
   real(R_P), pointer,   intent(in)         :: y(:,:,:,:,:)      !< U.
   real(R_P), pointer,   intent(in)         :: r(:,:,:,:,:)      !< R(U).
   integer(I4P)                             :: ierr              !< Status.

   if (.not. associated(self%coef_d)) error stop 'selah_newton_krylov: initialize first'
   self%gam = gam
   self%e => e ; self%y => y ; self%r => r
   if (any(lbound(y) /= self%lbr) .or. any(ubound(y) /= self%ubr)) then
      call box_wait_all() ! the old registers may still be read (#15 D7)
      if (associated(self%regs)) call dev_free(self%regs)
      self%lbr = lbound(y) ; self%ubr = ubound(y)
      call dev_alloc(fptr_dev=self%regs, ubounds=[self%ubr, self%m + 4_I4P], lbounds=[self%lbr, 1_I4P], ierr=ierr)
   endif
   self%newton = 0_I4P ; self%krylov = 0_I4P ; self%reductions = 0_I4P ; self%reorthogonalisations = 0_I4P
   self%residuals = 1_I4P
   self%state = S_OUTER_RES ; self%req = NK_RESIDUAL
   endsubroutine start

   pure function request(self) result(req)
   !< The pending request: NK_RESIDUAL, NK_REDUCE, NK_PRECONDITION or NK_DONE.
   class(newton_krylov), intent(in) :: self !< Solver.
   integer(I4P)                     :: req  !< Request.

   req = self%req
   endfunction request

   function state_view(self) result(u)
   !< Where NK_RESIDUAL evaluates R: the iterate U (the stage state) or the perturbed state U + eps z.
   class(newton_krylov), intent(in), target :: self         !< Solver.
   real(R_P), pointer                       :: u(:,:,:,:,:) !< State.

   if (self%state == S_KRYLOV_RES) then
      u(self%lbr(1):,self%lbr(2):,self%lbr(3):,self%lbr(4):,self%lbr(5):) => self%regs(:,:,:,:,:,self%m + 3)
   else
      u => self%y
   endif
   endfunction state_view

   function residual_view(self) result(u)
   !< Where NK_RESIDUAL writes R: the stage's register, or the solver's own for the perturbed state.
   class(newton_krylov), intent(in), target :: self         !< Solver.
   real(R_P), pointer                       :: u(:,:,:,:,:) !< Residual.

   if (self%state == S_KRYLOV_RES) then
      u(self%lbr(1):,self%lbr(2):,self%lbr(3):,self%lbr(4):,self%lbr(5):) => self%regs(:,:,:,:,:,self%m + 4)
   else
      u => self%r
   endif
   endfunction residual_view

   function precondition_in(self) result(u)
   !< M^{-1}'s argument: the basis vector v_j, or the cycle's combination V y.
   class(newton_krylov), intent(in), target :: self         !< Solver.
   real(R_P), pointer                       :: u(:,:,:,:,:) !< Argument.
   integer(I4P)                             :: s            !< Slot.

   s = self%j ; if (self%state == S_UPDATE_PREC) s = self%m + 4
   u(self%lbr(1):,self%lbr(2):,self%lbr(3):,self%lbr(4):,self%lbr(5):) => self%regs(:,:,:,:,:,s)
   endfunction precondition_in

   function precondition_out(self) result(u)
   !< M^{-1}'s result: the register Z.
   class(newton_krylov), intent(in), target :: self         !< Solver.
   real(R_P), pointer                       :: u(:,:,:,:,:) !< Result.

   u(self%lbr(1):,self%lbr(2):,self%lbr(3):,self%lbr(4):,self%lbr(5):) => self%regs(:,:,:,:,:,self%m + 2)
   endfunction precondition_out

   subroutine advance(self, bx)
   !< The pending request done (by the caller): the solver's next step, up to its next request.
   class(newton_krylov), intent(inout) :: self !< Solver.
   type(box),            intent(in)    :: bx   !< Box.
   integer(I4P)                        :: i, jj, nz !< Counters, Z's slot.
   real(R_P)                           :: hs        !< ||v_{j+1}||^2.

   call box_device_only(bx, 'selah_newton_krylov')
   nz = self%m + 2_I4P
   select case(self%state)
   case(S_OUTER_RES) ! R(U) in r: F = U - E - gam R(U) into V_1; ||F||^2, ||U||^2
      call k_residual(bx, self%gam, self%e, self%r, self%y, self%regs(:,:,:,:,:,1))
      self%sums(1) = k_dot(bx, self%regs(:,:,:,:,:,1), self%regs(:,:,:,:,:,1))
      self%sums(2) = k_dot(bx, self%y, self%y)
      call ask_reduce(self, 2_I4P, S_OUTER_NORM)
   case(S_OUTER_NORM)
      if (.not. (self%sums(1) <= huge(1._R_P) .and. self%sums(2) <= huge(1._R_P))) &
         error stop 'selah_newton_krylov: the iteration diverged (a sum is not finite)'
      self%beta = sqrt(self%sums(1)) ; self%ynorm = sqrt(self%sums(2))
      if (self%beta <= self%atol + self%rtol * self%ynorm) then
         self%state = S_DONE ; self%req = NK_DONE
         return
      endif
      self%newton = self%newton + 1_I4P
      if (self%newton > self%max_newton) error stop 'selah_newton_krylov: no convergence within max_newton'
      call k_scale(bx, -1._R_P / self%beta, self%regs(:,:,:,:,:,1)) ! v_1 = -F/||F||
      self%g = 0._R_P ; self%g(1) = self%beta ; self%h = 0._R_P
      self%j = 1_I4P
      call krylov_begin(self, bx)
   case(S_PREC) ! z = M^{-1} v_j in Z: its norm
      self%sums(1) = k_dot(bx, self%regs(:,:,:,:,:,nz), self%regs(:,:,:,:,:,nz))
      call ask_reduce(self, 1_I4P, S_PREC_NORM)
      self%reductions = self%reductions + 1_I4P
   case(S_PREC_NORM)
      call krylov_perturb(self, bx, nz, sqrt(self%sums(1)))
   case(S_KRYLOV_RES) ! R(U + eps z): w = J z into V_{j+1}; the fused reduction (V_i.w, w.w)
      jj = self%j
      if (self%preconditioned) then
         call k_jv(bx, self%gam / self%eps, self%regs(:,:,:,:,:,nz), self%regs(:,:,:,:,:,self%m + 4), self%r, &
                   self%regs(:,:,:,:,:,jj + 1))
      else
         call k_jv(bx, self%gam / self%eps, self%regs(:,:,:,:,:,jj), self%regs(:,:,:,:,:,self%m + 4), self%r, &
                   self%regs(:,:,:,:,:,jj + 1))
      endif
      do i=1, jj
         self%sums(i) = k_dot(bx, self%regs(:,:,:,:,:,i), self%regs(:,:,:,:,:,jj + 1))
      enddo
      self%sums(jj + 1) = k_dot(bx, self%regs(:,:,:,:,:,jj + 1), self%regs(:,:,:,:,:,jj + 1))
      call ask_reduce(self, jj + 1_I4P, S_CGS1)
      self%reductions = self%reductions + 1_I4P
   case(S_CGS1) ! v = w - sum h_i v_i; Pythagoras, or a second pass on cancellation
      jj = self%j
      self%h(1:jj,jj) = self%sums(1:jj) ; self%ww = self%sums(jj + 1)
      call k_subtract(self, bx, jj, self%sums(1:jj), jj + 1_I4P)
      hs = self%ww - sum(self%sums(1:jj)**2)
      if (hs < 1.e-2_R_P * self%ww) then ! ||v|| < ||w||/10: Pythagoras loses 2 digits, reorthogonalise
         do i=1, jj
            self%sums(i) = k_dot(bx, self%regs(:,:,:,:,:,i), self%regs(:,:,:,:,:,jj + 1))
         enddo
         self%sums(jj + 1) = k_dot(bx, self%regs(:,:,:,:,:,jj + 1), self%regs(:,:,:,:,:,jj + 1))
         self%reorthogonalisations = self%reorthogonalisations + 1_I4P
         self%reductions = self%reductions + 1_I4P
         call ask_reduce(self, jj + 1_I4P, S_CGS2)
         return
      endif
      call krylov_end(self, bx, sqrt(hs))
   case(S_CGS2)
      jj = self%j
      self%h(1:jj,jj) = self%h(1:jj,jj) + self%sums(1:jj)
      call k_subtract(self, bx, jj, self%sums(1:jj), jj + 1_I4P)
      call krylov_end(self, bx, sqrt(max(self%sums(jj + 1) - sum(self%sums(1:jj)**2), 0._R_P)))
   case(S_UPDATE_PREC) ! d = M^{-1} (V y) in Z: U = U + d
      call k_axpy(bx, 1._R_P, self%regs(:,:,:,:,:,nz), self%y)
      call ask_residual(self)
   case default
      error stop 'selah_newton_krylov: advance without a request (call start)'
   endselect
   contains
      subroutine krylov_end(self, bx, hnext)
      !< h_{j+1,j}, v_{j+1} normalised, the Givens rotations; the cycle ends (the Newton update) or goes on.
      class(newton_krylov), intent(inout) :: self  !< Solver.
      type(box),            intent(in)    :: bx    !< Box.
      real(R_P),            intent(in)    :: hnext !< ||v_{j+1}||.
      integer(I4P)                        :: i, jj !< Counters.
      real(R_P)                           :: t, d  !< Rotation.

      jj = self%j
      self%krylov = self%krylov + 1_I4P
      self%h(jj + 1,jj) = hnext
      if (hnext > 0._R_P) call k_scale(bx, 1._R_P / hnext, self%regs(:,:,:,:,:,jj + 1))
      do i=1, jj - 1 ! the earlier rotations on the new column
         t = self%cs(i) * self%h(i,jj) + self%sn(i) * self%h(i + 1,jj)
         self%h(i + 1,jj) = -self%sn(i) * self%h(i,jj) + self%cs(i) * self%h(i + 1,jj)
         self%h(i,jj) = t
      enddo
      d = sqrt(self%h(jj,jj)**2 + self%h(jj + 1,jj)**2)
      self%cs(jj) = self%h(jj,jj) / d ; self%sn(jj) = self%h(jj + 1,jj) / d
      self%h(jj,jj) = d ; self%h(jj + 1,jj) = 0._R_P
      self%g(jj + 1) = -self%sn(jj) * self%g(jj) ; self%g(jj) = self%cs(jj) * self%g(jj)
      if (abs(self%g(jj + 1)) <= self%forcing * self%beta .or. jj == self%m .or. hnext == 0._R_P) then
         call cycle_update(self, bx)
      else
         self%j = jj + 1_I4P
         call krylov_begin(self, bx)
      endif
      endsubroutine krylov_end
   endsubroutine advance

   subroutine krylov_begin(self, bx)
   !< Iteration j: z = v_j, or M^{-1} v_j (asked of the caller, then its norm reduced).
   class(newton_krylov), intent(inout) :: self !< Solver.
   type(box),            intent(in)    :: bx   !< Box.

   call box_device_only(bx, 'selah_newton_krylov')
   if (self%preconditioned) then
      self%state = S_PREC ; self%req = NK_PRECONDITION
   else
      call krylov_perturb(self, bx, self%j, 1._R_P)
   endif
   endsubroutine krylov_begin

   subroutine krylov_perturb(self, bx, slot, znorm)
   !< U + eps z into its register, eps = sqrt(eps_mach) (1 + ||U||) / ||z||: R there is asked.
   class(newton_krylov), intent(inout) :: self  !< Solver.
   type(box),            intent(in)    :: bx    !< Box.
   integer(I4P),         intent(in)    :: slot  !< z's register.
   real(R_P),            intent(in)    :: znorm !< ||z||.

   call box_device_only(bx, 'selah_newton_krylov')
   self%eps = sqrt(epsilon(1._R_P)) * (1._R_P + self%ynorm) / max(znorm, tiny(1._R_P))
   call k_perturb(bx, self%eps, self%y, self%regs(:,:,:,:,:,slot), self%regs(:,:,:,:,:,self%m + 3))
   self%state = S_KRYLOV_RES ; self%req = NK_RESIDUAL
   self%residuals = self%residuals + 1_I4P
   endsubroutine krylov_perturb

   subroutine cycle_update(self, bx)
   !< The cycle's least-squares solution (H y = g, triangular), d = V y (M^{-1} V y), U = U + d; then the new F.
   class(newton_krylov), intent(inout) :: self !< Solver.
   type(box),            intent(in)    :: bx   !< Box.
   real(R_P)                           :: c(NK_MAX_RESTART) !< y.
   integer(I4P)                        :: i, n !< Counters.

   call box_device_only(bx, 'selah_newton_krylov')
   n = self%j
   do i=n, 1, -1
      c(i) = (self%g(i) - sum(self%h(i,i + 1:n) * c(i + 1:n))) / self%h(i,i)
   enddo
   if (self%preconditioned) then ! V y into the perturbed residual's register, then M^{-1} of it
      call k_combine(self, bx, n, c(1:n), self%m + 4_I4P)
      self%state = S_UPDATE_PREC ; self%req = NK_PRECONDITION
   else
      call k_combine(self, bx, n, c(1:n), self%m + 2_I4P)
      call k_axpy(bx, 1._R_P, self%regs(:,:,:,:,:,self%m + 2), self%y)
      call ask_residual(self)
   endif
   endsubroutine cycle_update

   subroutine ask_residual(self)
   !< The new iterate's F: R(U) into the stage's register.
   class(newton_krylov), intent(inout) :: self !< Solver.

   self%state = S_OUTER_RES ; self%req = NK_RESIDUAL
   self%residuals = self%residuals + 1_I4P
   endsubroutine ask_residual

   subroutine ask_reduce(self, n, next)
   !< sums(1:n) to the caller, for its reduction.
   class(newton_krylov), intent(inout) :: self !< Solver.
   integer(I4P),         intent(in)    :: n    !< Sums.
   integer(I4P),         intent(in)    :: next !< The state after it.

   self%nsums = n ; self%state = next ; self%req = NK_REDUCE
   endsubroutine ask_reduce

   subroutine k_subtract(self, bx, n, c, slot)
   !< regs(slot) = regs(slot) - sum_{i<=n} c_i v_i.
   class(newton_krylov), intent(inout) :: self !< Solver.
   type(box),            intent(in)    :: bx   !< Box.
   integer(I4P),         intent(in)    :: n    !< Vectors.
   real(R_P),            intent(in)    :: c(:) !< Coefficients.
   integer(I4P),         intent(in)    :: slot !< Target.
   real(R_P)                           :: cc(NK_MAX_RESTART + 1) !< The coefficients, padded.

   call box_device_only(bx, 'selah_newton_krylov')
   cc = 0._R_P ; cc(1:n) = c(1:n)
   call box_wait(bx) ! the queue may still read the coefficients (#15 D7)
   call dev_memcpy_to_device(dst=self%coef_d, src=cc)
   call k_lincomb(bx, n, self%coef_d, self%regs, slot, .true.)
   endsubroutine k_subtract

   subroutine k_combine(self, bx, n, c, slot)
   !< regs(slot) = sum_{i<=n} c_i v_i.
   class(newton_krylov), intent(inout) :: self !< Solver.
   type(box),            intent(in)    :: bx   !< Box.
   integer(I4P),         intent(in)    :: n    !< Vectors.
   real(R_P),            intent(in)    :: c(:) !< Coefficients.
   integer(I4P),         intent(in)    :: slot !< Target.
   real(R_P)                           :: cc(NK_MAX_RESTART + 1) !< The coefficients, padded.

   call box_device_only(bx, 'selah_newton_krylov')
   cc = 0._R_P ; cc(1:n) = c(1:n)
   call box_wait(bx) ! the queue may still read the coefficients (#15 D7)
   call dev_memcpy_to_device(dst=self%coef_d, src=cc)
   call k_lincomb(bx, n, self%coef_d, self%regs, slot, .false.)
   endsubroutine k_combine

   subroutine k_lincomb(bx, n, coef, regs, slot, subtract)
   !< regs(slot) = regs(slot) - sum c_i regs(i) (subtract), or sum c_i regs(i).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: n                     !< Vectors.
   real(R_P),    intent(in)    :: coef(1:)              !< Coefficients (device).
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   integer(I4P), intent(in)    :: slot                  !< Target.
   logical,      intent(in)    :: subtract              !< From the target, or into it.
   real(R_P)                   :: d, s0                 !< Sum, the target's weight.
   integer(I4P)                :: i                     !< Vector.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   s0 = merge(1._R_P, 0._R_P, subtract)
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, regs) private(d, i) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, regs) private(d, i) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, i)
#endif
               do i1=lo1, hi1
                  d = 0._R_P
                  !$acc loop seq
                  do i=1, n
                     d = d + coef(i) * regs(i1,i2,i3,i4,i5,i)
                  enddo
                  if (subtract) then
                     regs(i1,i2,i3,i4,i5,slot) = s0 * regs(i1,i2,i3,i4,i5,slot) - d
                  else
                     regs(i1,i2,i3,i4,i5,slot) = d
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_lincomb

   subroutine k_residual(bx, gam, e, r, y, f)
   !< f = y - e - gam r.
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(in)    :: gam             !< gamma.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS) !< E.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS) !< R(U).
   real(R_P), intent(in)    :: y(SELAH_BOUNDS) !< U.
   real(R_P), intent(inout) :: f(SELAH_BOUNDS) !< F.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(e, r, y, f) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(e, r, y, f) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  f(i1,i2,i3,i4,i5) = y(i1,i2,i3,i4,i5) - e(i1,i2,i3,i4,i5) - gam * r(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_residual

   subroutine k_jv(bx, c, z, rp, r, w)
   !< w = z - c (rp - r), c = gamma / eps: the Jacobian-vector product J z by difference quotient.
   type(box), intent(in)    :: bx               !< Box.
   real(R_P), intent(in)    :: c                !< gamma / eps.
   real(R_P), intent(in)    :: z(SELAH_BOUNDS)  !< z.
   real(R_P), intent(in)    :: rp(SELAH_BOUNDS) !< R(U + eps z).
   real(R_P), intent(in)    :: r(SELAH_BOUNDS)  !< R(U).
   real(R_P), intent(inout) :: w(SELAH_BOUNDS)  !< J z.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(z, rp, r, w) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(z, rp, r, w) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  w(i1,i2,i3,i4,i5) = z(i1,i2,i3,i4,i5) - c * (rp(i1,i2,i3,i4,i5) - r(i1,i2,i3,i4,i5))
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_jv

   subroutine k_perturb(bx, eps, y, z, yp)
   !< yp = y + eps z.
   type(box), intent(in)    :: bx               !< Box.
   real(R_P), intent(in)    :: eps              !< Step.
   real(R_P), intent(in)    :: y(SELAH_BOUNDS)  !< U.
   real(R_P), intent(in)    :: z(SELAH_BOUNDS)  !< Direction.
   real(R_P), intent(inout) :: yp(SELAH_BOUNDS) !< U + eps z.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(y, z, yp) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(y, z, yp) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  yp(i1,i2,i3,i4,i5) = y(i1,i2,i3,i4,i5) + eps * z(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_perturb

   subroutine k_axpy(bx, a, x, y)
   !< y = y + a x.
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(in)    :: a               !< Coefficient.
   real(R_P), intent(in)    :: x(SELAH_BOUNDS) !< Increment.
   real(R_P), intent(inout) :: y(SELAH_BOUNDS) !< Updated.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(x, y) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(x, y) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  y(i1,i2,i3,i4,i5) = y(i1,i2,i3,i4,i5) + a * x(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_axpy

   subroutine k_scale(bx, a, x)
   !< x = a x.
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(in)    :: a               !< Factor.
   real(R_P), intent(inout) :: x(SELAH_BOUNDS) !< Scaled.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(x) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(x) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  x(i1,i2,i3,i4,i5) = a * x(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_scale

   function k_dot(bx, a, b) result(s)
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
   endfunction k_dot
endmodule selah_newton_krylov
