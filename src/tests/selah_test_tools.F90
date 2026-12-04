!< SELAH tests: shared tools (a quad kind, the order conditions, a scalar integrator for observed orders).
module selah_test_tools
!< SELAH tests: shared tools (a quad kind, the order conditions, a scalar integrator for observed orders).
!<
!< The order conditions are evaluated in QP, quadruple precision where the compiler has it (gfortran, ifx) and R8P
!< where it does not (nvfortran 26.9): the residual is then the tableau's, not the arithmetic's. The tolerances are
!< tied to the epsilon of R_P, the kind the coefficients are stored in.
use penf, only : I4P, R8P
use selah_kind_parameters, only : R_P
use selah_tableaux, only : butcher_tableau
implicit none
private
public :: QP
public :: TOL_COEF
public :: order_residuals
public :: order_scales
public :: tree_residuals
public :: coef_scale
public :: check_high_order
public :: max_order_residual
public :: conditions_number
public :: integrate_scalar
public :: observed_orders
public :: check
public :: failures

integer, parameter :: QP_CANDIDATE = selected_real_kind(33, 4931)                    !< Quad kind, negative if none.
integer, parameter :: QP = merge(QP_CANDIDATE, R8P, QP_CANDIDATE > 0)                 !< Quad kind, else R8P.
real(R8P), parameter :: TOL_COEF = 64._R8P * real(epsilon(1._R_P), R8P)              !< Coefficient tolerance.
integer(I4P), parameter :: CONDITIONS_UP_TO(4) = [1_I4P, 2_I4P, 4_I4P, 8_I4P]          !< Conditions up to order p.
integer(I4P), save :: failures = 0_I4P                                               !< Failed checks.

contains
   pure function conditions_number(p) result(n)
   !< Number of the order conditions up to order p (1 <= p <= 4): 1, 2, 4, 8.
   integer(I4P), intent(in) :: p !< Order.
   integer(I4P)             :: n !< Conditions number.

   n = CONDITIONS_UP_TO(p)
   endfunction conditions_number

   pure function order_residuals(bt) result(res)
   !< The eight order conditions up to order 4 (rooted trees of 1..4 nodes), evaluated in QP on the stored coefficients.
   !<
   !< 1: b·1 = 1; 2: b·c = 1/2; 3: b·c² = 1/3; 4: b·Ac = 1/6; 5: b·c³ = 1/4; 6: b·(c∘Ac) = 1/8; 7: b·Ac² = 1/12;
   !< 8: b·A²c = 1/24. The stored c is used: c = A·1 is checked apart.
   type(butcher_tableau), intent(in) :: bt     !< Butcher tableau.
   real(R8P)                         :: res(8) !< |residual| of each condition.
   real(QP), allocatable             :: a(:,:), b(:), c(:), ac(:), ac2(:), aac(:) !< QP copies and products.

   a = real(bt%a, QP)
   b = real(bt%b, QP)
   c = real(bt%c, QP)
   ac  = matmul(a, c)
   ac2 = matmul(a, c*c)
   aac = matmul(a, ac)
   res(1) = real(abs(sum(b)           - 1._QP        ), R8P)
   res(2) = real(abs(sum(b*c)         - 1._QP/2._QP  ), R8P)
   res(3) = real(abs(sum(b*c*c)       - 1._QP/3._QP  ), R8P)
   res(4) = real(abs(sum(b*ac)        - 1._QP/6._QP  ), R8P)
   res(5) = real(abs(sum(b*c*c*c)     - 1._QP/4._QP  ), R8P)
   res(6) = real(abs(sum(b*c*ac)      - 1._QP/8._QP  ), R8P)
   res(7) = real(abs(sum(b*ac2)       - 1._QP/12._QP ), R8P)
   res(8) = real(abs(sum(b*aac)       - 1._QP/24._QP ), R8P)
   endfunction order_residuals

   pure function order_scales(bt) result(sc)
   !< The eight sums of order_residuals with every coefficient replaced by its absolute value.
   !<
   !< The rounding of a condition evaluated on R_P coefficients (a tableau derived from another form in R_P, or typed
   !< in it) is bounded by epsilon times this sum: a scheme with weights of both signs and large magnitudes (lsrk-144:
   !< b_14 = 5.5, a_14 = -7.1 in its 2N form) has larger sums than 1/gamma, so a tolerance on its residuals scales with
   !< them. For a scheme with non-negative coefficients the sums are the exact values, at most 1.
   type(butcher_tableau), intent(in) :: bt    !< Butcher tableau.
   real(R8P)                         :: sc(8) !< Absolute sums of the conditions.
   real(QP), allocatable             :: a(:,:), b(:), c(:), ac(:), ac2(:), aac(:) !< Absolute QP copies and products.

   a = abs(real(bt%a, QP))
   b = abs(real(bt%b, QP))
   c = abs(real(bt%c, QP))
   ac  = matmul(a, c)
   ac2 = matmul(a, c*c)
   aac = matmul(a, ac)
   sc = real([sum(b), sum(b*c), sum(b*c*c), sum(b*ac), sum(b*c*c*c), sum(b*c*ac), sum(b*ac2), sum(b*aac)], R8P)
   endfunction order_scales

   subroutine check_high_order(err, p, tag)
   !< The observed order of a scheme of order p >= 5 in a program whose grids were drawn for order 4 at most.
   !<
   !< Such a program checks that the stage machinery carries the scheme's order (a wiring defect gives order 1 or 2),
   !< not the order itself, which selah_test_schemes checks in QP. On its grids an order above 4 meets the R8P floor
   !< (about 1e-14) at the fine end and is pre-asymptotic at the coarse one, so: the finest pair of consecutive errors
   !< both above 1e-13 must show at least p - 0.5 (order 5 or 6), or some pair above the floor p - 1: an optimised pair's
   !< error constant may change sign on these grids, or its error reach the floor of a field of many cells at once
   !< (tsit-pap-64 on the rank-3 Riccati field: 11.0, then 2.6), while a wiring defect shows 1 or 2 at every pair;
   !< for p >= 7 (feagin-108, order 10) no pair of these
   !< grids is both asymptotic and above the floor, and the check is skipped with a message (the order conditions of
   !< selah_test_schemes and the polynomial exactness of selah_test_nonautonomous cover it).
   real(R_P),    intent(in) :: err(:) !< Errors at halved steps, coarse to fine.
   integer(I4P), intent(in) :: p      !< Declared order (>= 5).
   character(*), intent(in) :: tag    !< Check label.
   integer                  :: i
   real(R8P)                :: o, ofine, omax

   if (p >= 7) then
      print '(A)', '  skip  '//tag//': observed order (order 10 is not measurable on these grids in R8P)'
      return
   endif
   omax = -huge(1._R8P) ; ofine = -huge(1._R8P)
   do i=size(err)-1, 1, -1
      if (min(err(i), err(i+1)) >= 1.e-13_R_P) then
         o = log(real(err(i), R8P) / real(err(i+1), R8P)) / log(2._R8P)
         if (ofine == -huge(1._R8P)) ofine = o
         omax = max(omax, o)
      endif
   enddo
   if (ofine == -huge(1._R8P)) then
      call check(.false., tag//': observed order (no pair of errors above 1e-13)')
      return
   endif
   print '(A,2F7.3)', '        '//tag//': the finest pair above the R8P floor, the best one show the orders', ofine, omax
   call check(ofine >= real(p, R8P) - 0.5_R8P .or. omax >= real(p, R8P) - 1._R8P, &
              tag//': observed order (order >= 5: the finest pair above 1e-13 shows p - 0.5, or some pair p - 1)')
   endsubroutine check_high_order

   pure function coef_scale(bt) result(s)
   !< The scale of a tableau's rounding: max(1, the largest sum of |a_ij| over a row, the sum of |b_k|). A stage state or
   !< a step sums R_P-rounded terms of that total magnitude, so a check that compares it with another way of computing
   !< the same value (c = A.1, stage_time, an equilibrium kept) allows 64 eps times this scale: 1 for most schemes, 371
   !< for tsitouras-98, 2310 for verner-89 (issue #11: high-order tableaux with entries of both signs in the hundreds).
   type(butcher_tableau), intent(in) :: bt !< Butcher tableau.
   real(R_P)                         :: s  !< Scale.

   s = max(1._R_P, maxval(sum(abs(bt%a), dim=2)), sum(abs(bt%b)))
   endfunction coef_scale

   pure function tree_residuals(bt, w, pmax, absolute, relative) result(res)
   !< The order conditions of the weights w on the tableau's A, over every rooted tree of 1..pmax nodes (1, 1, 2, 4,
   !< 9, 20, 48, 115, 286, 719 trees for orders 1..10): res(n) = max over the trees of n nodes of |w . Phi(t) - 1/gamma(t)|,
   !< in QP. With absolute, res(n) is instead the largest w . Phi(t) with |w| and |A|: the size of the terms each
   !< condition sums, which bounds its rounding (a tolerance scales with it where it exceeds 1). With relative, the
   !< residual relative to its target, |gamma(t) w . Phi(t) - 1|: the measure of a condition that fails (the targets of
   !< order 10 reach 1/10!, so a pair tuned for a small error misses them by 6e-8 absolute, 0.03 relative).
   !<
   !< The trees are generated as level sequences by Beyer & Hedetniemi's successor rule (SIAM J. Comput. 9 (1980) 706):
   !< from the path 0, 1, ..., n-1, p the last node above level 1, q its parent, the levels from p on copied from q on;
   !< the sequence ends at the star. Phi(t) is built from the leaves up, each node the product of A Phi(child) over
   !< its children; gamma(t) is the product of the subtree sizes.
   type(butcher_tableau), intent(in) :: bt       !< Butcher tableau (its A).
   real(R_P),             intent(in) :: w(:)     !< Weights (b, or b_hat).
   integer(I4P),          intent(in) :: pmax     !< Largest order (number of nodes), at most 12.
   logical,               intent(in) :: absolute !< The absolute sums instead of the residuals.
   logical, optional,     intent(in) :: relative !< The residuals relative to their targets.
   real(R8P)                         :: res(pmax) !< Per order.
   real(QP), allocatable             :: a(:,:), ww(:), v(:,:) !< QP copies; v(:,i): the product at node i.
   integer(I4P)                      :: lev(12), par(12), sz(12) !< Levels, parents, subtree sizes.
   integer(I4P)                      :: n, i, j, p, q, s
   real(QP)                          :: gam, r

   a = real(bt%a, QP) ; ww = real(w, QP)
   if (absolute) then
      a = abs(a) ; ww = abs(ww)
   endif
   s = size(ww)
   allocate(v(s, 12))
   res = 0._R8P
   do n=1, pmax
      lev(1:n) = [(i - 1, i=1, n)]
      do
         ! the tree of the level sequence lev(1:n): parents, sizes, Phi, gamma
         do i=2, n
            do j=i-1, 1, -1
               if (lev(j) == lev(i) - 1) then
                  par(i) = j ; exit
               endif
            enddo
         enddo
         v(:, 1:n) = 1._QP ; sz(1:n) = 1
         do i=n, 2, -1
            v(:, par(i)) = v(:, par(i)) * matmul(a, v(:, i))
            sz(par(i)) = sz(par(i)) + sz(i)
         enddo
         gam = product(real(sz(1:n), QP))
         if (absolute) then
            r = sum(ww * v(:, 1))
         elseif (present(relative)) then
            r = abs(sum(ww * v(:, 1)) - 1._QP / gam)
            if (relative) r = r * gam
         else
            r = abs(sum(ww * v(:, 1)) - 1._QP / gam)
         endif
         res(n) = max(res(n), real(r, R8P))
         ! the successor
         p = 0
         do i=n, 1, -1
            if (lev(i) > 1) then
               p = i ; exit
            endif
         enddo
         if (p == 0) exit
         do i=p-1, 1, -1
            if (lev(i) == lev(p) - 1) then
               q = i ; exit
            endif
         enddo
         do i=p, n
            lev(i) = lev(i - (p - q))
         enddo
      enddo
   enddo
   endfunction tree_residuals

   pure function max_order_residual(bt, p) result(r)
   !< Largest residual among the order conditions up to order p (1 <= p <= 4).
   type(butcher_tableau), intent(in) :: bt !< Butcher tableau.
   integer(I4P),          intent(in) :: p  !< Order.
   real(R8P)                         :: r  !< Largest residual.
   real(R8P)                         :: res(8) !< All residuals.

   res = order_residuals(bt)
   r = maxval(res(1:CONDITIONS_UP_TO(p)))
   endfunction max_order_residual

   pure function rhs(problem, y) result(f)
   !< Right-hand side of the scalar test problems: 1, y' = -y; 2, y' = -y².
   integer(I4P), intent(in) :: problem !< Problem.
   real(QP),     intent(in) :: y       !< State.
   real(QP)                 :: f       !< y'.

   select case(problem)
   case(1)
      f = -y
   case default
      f = -y * y
   endselect
   endfunction rhs

   pure function exact(problem, t) result(y)
   !< Exact solutions from y(0) = 1: e^{-t} and 1/(1 + t).
   integer(I4P), intent(in) :: problem !< Problem.
   real(QP),     intent(in) :: t       !< Time.
   real(QP)                 :: y       !< y(t).

   select case(problem)
   case(1)
      y = exp(-t)
   case default
      y = 1._QP / (1._QP + t)
   endselect
   endfunction exact

   pure function integrate_scalar(bt, problem, n) result(err)
   !< |error| at t = 1 of n steps of the explicit tableau on a scalar problem, in QP (coefficients converted from R_P).
   type(butcher_tableau), intent(in) :: bt      !< Explicit Butcher tableau.
   integer(I4P),          intent(in) :: problem !< Problem (see rhs).
   integer(I4P),          intent(in) :: n       !< Steps.
   real(R8P)                         :: err     !< |y_n - y(1)|.
   real(QP), allocatable             :: a(:,:), b(:), k(:) !< QP coefficients and stage residuals.
   real(QP)                          :: y, ys, dt          !< State, stage state, step.
   integer(I4P)                      :: step, i, j         !< Counters.

   a = real(bt%a, QP)
   b = real(bt%b, QP)
   allocate(k(bt%stages))
   dt = 1._QP / real(n, QP)
   y = 1._QP
   do step=1, n
      do i=1, bt%stages
         ys = y
         do j=1, i-1
            ys = ys + dt * a(i,j) * k(j)
         enddo
         k(i) = rhs(problem, ys)
      enddo
      do i=1, bt%stages
         y = y + dt * b(i) * k(i)
      enddo
   enddo
   err = real(abs(y - exact(problem, 1._QP)), R8P)
   endfunction integrate_scalar

   pure function observed_orders(errors) result(orders)
   !< Observed orders log2(e_k / e_{k+1}) of a sequence of errors at halved steps.
   real(R8P), intent(in) :: errors(:)                 !< Errors at n, 2n, 4n, ...
   real(R8P)             :: orders(size(errors) - 1)  !< Observed orders.

   orders = log(errors(1:size(errors)-1) / errors(2:)) / log(2._R8P)
   endfunction observed_orders

   subroutine check(condition, label)
   !< Print PASS/FAIL for a check and count the failures.
   logical,      intent(in) :: condition !< Check result.
   character(*), intent(in) :: label     !< What is checked.

   if (condition) then
      print '(A)', '  pass  '//label
   else
      print '(A)', '  FAIL  '//label
      failures = failures + 1_I4P
   endif
   endsubroutine check
endmodule selah_test_tools
