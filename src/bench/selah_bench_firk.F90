!< SELAH benchmark (#17 2.4, #19 2.4): the fully implicit schemes with SELAH's per-cell solve against the DIRKs.

#include "fundal.H"

program selah_bench_firk
!< SELAH benchmark (#17 2.4, #19 2.4): the fully implicit schemes with SELAH's per-cell solve against the DIRKs.
!<
!< Work-precision on two stiff problems on a LAYOUT_V_LAST field of NB x NI cells (no ghosts), every cell's stiff part local:
!<+ **van der Pol** (m = 2): y1' = y2, y2' = ((1 - y1^2) y2 - y1)/eps, eps = 1e-6, y(0) = (2, -2/3 + 10 eps/81) in
!<  every cell, t in [0, 1/2]; NB x NI = 256 x 4096 cells (16.8 MB per field). The error is |y1 - ref| on the
!<  differential variable, ref radau-iia-3 at 20480 steps on one cell.
!<+ **heat with a stiff source** (m = 1): u' = D (u_{i+1} - 2 u_i + u_{i-1})/dx^2 - K (u - cos(t + x_i)), periodic in i
!<  within each of NB blocks of NI = 64 cells (x_i = (i - 1/2)/64, dx = 1/64), D = 1e-4, K = 1e4, u(0) = 1, t in [0, 1];
!<  NB = 16384 (1M cells). The Jacobian the solvers get is the source's alone, -K per cell (the diffusion, D dt/dx^2 <=
!<  0.21 at dt = 1/2, is left to the iteration). The error is the largest over the cells, ref radau-iia-3 at 8192 steps
!<  on one block.
!< Schemes: radau-iia-3, gauss-3 and the four-stage radau-iia-4 and gauss-4 (#19) in FORM_FULLY_IMPLICIT with SELAH's
!< solve (iterations=30: the block J at (t^n, u^n) once per step, solve_iteration per window, until dmax <= 1); and the
!< DIRKs of #13 wso-744, wso-1255 and kc-esdirk-5 in the Butcher form, every implicit stage solved by newton_solver's
!< NEWTON_BLOCK from E_i with the same J (the updates until dmax <= 1, at most 30). Both with atol = rtol = 1e-12.
!< Per scheme and problem: the step counts n = round(2^(j/4)) from 2, each run timed (the whole integration, residuals
!< and Jacobians included, `!$acc wait` before the clock: the median of PASSES runs) and its error measured, until the
!< error is below 1e-12; the smallest n at each target (1e-6, 1e-9 and, #19 2.4, 1e-12, where order 7 or 8 may pay),
!< and the time to reach it by log-log interpolation of (error, time) between the bracketing runs; the mean windows (or
!< Newton updates per implicit stage) per step there.
!< The target's n is the first of the ladder whose error is below it: an error that is not monotone in n (a scheme
!< whose R(infinity) is not 0, on a stiff problem) can cross it early, so every run's (n, error, time) is printed under
!< the table.
!<
!< Usage: selah_bench_firk [PASSES [SHRINK]]   (default 3, 1: NB divided by SHRINK, a smoke test on the host)
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use penf, only : I4P, I8P, R8P
use selah
implicit none
integer(I4P), parameter :: P_VDP = 1, P_HEAT = 2
integer(I4P), parameter :: NSCH = 7, NTGT = 3
character(SCHEME_NAME_LEN), parameter :: SCHEMES(NSCH) = [character(SCHEME_NAME_LEN) :: 'radau-iia-3', 'gauss-3', &
                                                          'radau-iia-4', 'gauss-4', 'wso-744', 'wso-1255', &
                                                          'kc-esdirk-5']
real(R8P),    parameter :: TARGETS(NTGT) = [1.e-6_R8P, 1.e-9_R8P, 1.e-12_R8P]
real(R8P),    parameter :: EPS = 1.e-6_R8P, DIF = 1.e-4_R8P, KAP = 1.e4_R8P, TOL = 1.e-12_R8P
integer(I4P), parameter :: MAXIT = 30_I4P
real(R8P), allocatable  :: ref(:,:)        !< The reference of the current problem: ref(i, v) over one block.
integer(I4P)            :: passes, p, shrink
character(16)           :: arg

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
passes = 3 ; shrink = 1
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg) ; read(arg, *) passes
endif
if (command_argument_count() >= 2) then
   call get_command_argument(2, arg) ; read(arg, *) shrink
endif
do p=P_VDP, P_HEAT
   call problem(p)
enddo

contains
   subroutine problem(prob)
   !< The work-precision table of one problem.
   integer(I4P), intent(in) :: prob
   real(R8P)                :: tend, err, eprev, tprev, ms, msp, tstar(NTGT), wps(NTGT)
   real(R8P), allocatable   :: tt(:)
   integer(I4P)             :: nb, ni, m, s, j, n, nprev, g, ntg(NTGT), pp, nl
   integer(I4P)             :: ln(NSCH,64)
   real(R8P)                :: le(NSCH,64), lt(NSCH,64)
   real(R8P)                :: wpstep
   logical                  :: ok

   call sizes(prob, nb, ni, m, tend)
   allocate(tt(passes))
   ! the reference, one block (one cell for van der Pol)
   if (allocated(ref)) deallocate(ref)
   allocate(ref(ni,m))
   call integrate('radau-iia-3', prob, 1_I4P, merge(1_I4P, ni, prob == P_VDP), m, tend, &
                  merge(20480_I4P, 8192_I4P, prob == P_VDP), ms, wpstep, ok, yref=ref)
   if (prob == P_VDP) ref(:,1) = ref(1,1)
   print '(A)', ''
   if (prob == P_VDP) then
      print '(A,I0,A,I0,A)', 'van der Pol, eps = 1e-6, t in [0, 1/2], ', nb, ' x ', ni, ' cells (#17 2.4); error on y1'
   else
      print '(A,I0,A,I0,A)', 'heat with a stiff source, D = 1e-4, K = 1e4, t in [0, 1], ', nb, ' x ', ni, ' cells'
   endif
   print '(A)', '| scheme | stages | n (1e-6) | time [ms] | windows or updates per step | n (1e-9) | time [ms] | ' // &
                'windows or updates per step | n (1e-12) | time [ms] | windows or updates per step |'
   print '(A)', '|---|---|---|---|---|---|---|---|---|---|---|'
   do s=1, NSCH
      ntg = 0 ; tstar = 0._R8P ; wps = 0._R8P ; nprev = 0 ; eprev = huge(1._R8P) ; tprev = 0._R8P ; nl = 0
      ln(s,:) = 0
      do j=4, 64 ! n = round(2^(j/4)): 2 .. 65536
         n = nint(2._R8P**(j / 4._R8P), I4P)
         if (n == nprev) cycle
         do pp=1, passes
            call integrate(trim(SCHEMES(s)), prob, nb, ni, m, tend, n, tt(pp), wpstep, ok, err=err)
         enddo
         msp = median(tt)
         if (.not. ok) err = huge(1._R8P) ! a solve that did not converge: not a point of the curve
         nl = nl + 1 ; ln(s,nl) = n ; le(s,nl) = err ; lt(s,nl) = msp
         do g=1, NTGT
            if (ntg(g) == 0 .and. err <= TARGETS(g)) then
               ntg(g) = n ; wps(g) = wpstep
               if (nprev > 0 .and. eprev < huge(1._R8P) .and. eprev > err) then ! log-log between the bracket
                  tstar(g) = tprev * exp(log(msp / tprev) * log(eprev / TARGETS(g)) / log(eprev / err))
               else
                  tstar(g) = msp
               endif
            endif
         enddo
         nprev = n ; eprev = err ; tprev = msp
         if (all(ntg > 0)) exit
      enddo
      print '(A,I0,3(A,I0,A,F10.2,A,F6.2),A)', '| '//trim(SCHEMES(s))//' | ', stages_of(trim(SCHEMES(s))), &
            (' | ', ntg(g), ' | ', tstar(g), ' | ', wps(g), g=1, NTGT), ' |'
   enddo
   do s=1, NSCH ! every run: n, error (huge: a solve that did not converge), time [ms]
      write(*, '(2X,A)', advance='no') trim(SCHEMES(s))//':'
      do j=1, count(ln(s,:) > 0)
         write(*, '(1X,I0,1X,ES8.1,1X,F0.2)', advance='no') ln(s,j), le(s,j), lt(s,j)
      enddo
      write(*, '(A)') ''
   enddo
   endsubroutine problem

   subroutine sizes(prob, nb, ni, m, tend)
   integer(I4P), intent(in)  :: prob
   integer(I4P), intent(out) :: nb, ni, m
   real(R8P),    intent(out) :: tend
   if (prob == P_VDP) then
      nb = 256 ; ni = 4096 ; m = 2 ; tend = 0.5_R8P
   else
      nb = 16384 ; ni = 64 ; m = 1 ; tend = 1._R8P
   endif
   nb = max(1_I4P, nb / shrink)
   endsubroutine sizes

   integer(I4P) function stages_of(scheme)
   character(*), intent(in) :: scheme
   type(butcher_tableau)    :: bt
   bt = butcher(scheme)
   stages_of = bt%stages
   endfunction stages_of

   subroutine integrate(scheme, prob, nb, ni, m, tend, n, ms, wpstep, ok, err, yref)
   !< n steps over [0, tend] on nb x ni cells: the time [ms] of the whole integration, the windows (FIRK) or the Newton
   !< updates per implicit stage (DIRK) per step, whether every solve converged, and the error against ref (err) or the
   !< final state of block 1 (yref).
   character(*), intent(in)            :: scheme
   integer(I4P), intent(in)            :: prob, nb, ni, m, n
   real(R8P),    intent(in)            :: tend
   real(R8P),    intent(out)           :: ms, wpstep
   logical,      intent(out)           :: ok
   real(R8P),    intent(out), optional :: err
   real(R8P),    intent(out), optional :: yref(:,:)
   type(stepper)                       :: st
   type(newton_solver)                 :: nw
   type(box)                           :: bx
   real(R8P), pointer                  :: q(:,:,:,:,:)=>null(), rt(:,:,:,:,:)=>null(), jac(:,:,:,:,:,:)=>null()
   real(R8P), pointer                  :: y(:,:,:,:,:), e(:,:,:,:,:)
   real(R8P), allocatable              :: hq(:,:,:,:,:)
   real(R8P)                           :: h, t, tk, dmax
   integer(I8P)                        :: c0, c1, rate, work
   integer(I4P)                        :: ierr, k, it, ii, l, nimpl
   logical                             :: firk

   bx = box_interior(LAYOUT_V_LAST, m, ni, 1_I4P, 1_I4P, 0_I4P, nb)
   call dev_alloc(fptr_dev=q, ubounds=[nb, ni, 1_I4P, 1_I4P, m], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=rt, ubounds=[nb, ni, 1_I4P, 1_I4P, m], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[nb, ni, 1_I4P, 1_I4P, m, m], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], &
                  ierr=ierr)
   firk = any(scheme == FIRK_SCHEMES)
   if (firk) then
      call st%initialize(scheme, FORM_FULLY_IMPLICIT, lb=lbound(q), ub=ubound(q), iterations=MAXIT)
   else
      call st%initialize(scheme, FORM_BUTCHER, lb=lbound(q), ub=ubound(q), iterations=0_I4P)
      call nw%initialize(NEWTON_BLOCK, atol=TOL, rtol=TOL, max_iterations=MAXIT + 1_I4P)
   endif
   call initial(prob, q)
   h = tend / n ; ok = .true. ; work = 0_I8P ; nimpl = 0
   !$acc wait
   call system_clock(c0, rate)
   t = 0._R8P
   do l=1, n
      call st%begin_step(bx, q)
      call jacobian(prob, q, jac)                       ! J at (t^n, u^n), frozen for the step
      if (firk) then
         do it=1, MAXIT
            call st%begin_iteration(it, bx, q)
            do ii=1, st%stages()
               call residual(prob, t + st%stage_time(ii) * h, st%stage_state(ii), st%rhs_register(ii))
            enddo
            call st%solve_iteration(bx, h, jac, dmax, atol=TOL, rtol=TOL)
            call st%end_iteration(it)
            work = work + 1_I8P
            if (dmax <= 1._R8P) exit
         enddo
         if (dmax > 1._R8P) ok = .false.
      else
         do k=1, st%stages()
            call st%begin_stage(k, bx, h, q)
            tk = t + st%stage_time(k) * h
            if (st%stage_state_is_q(k)) then
               y => q
            else
               y => st%stage_state()
            endif
            if (st%stage_needs_residual(k)) then         ! an explicit row: its residual on its state
               call residual(prob, tk, y, st%rhs_register())
            else                                         ! an implicit row: U = E + gam R(U) in place, from U = E
               e => st%explicit_part()
               if (l == 1) nimpl = nimpl + 1
               call nw%start
               do it=1, MAXIT
                  call residual(prob, tk, y, rt)
                  dmax = nw%update(bx, h * st%stage_gamma(k), e, rt, y, jac=jac)
                  work = work + 1_I8P
                  if (dmax <= 1._R8P) exit
               enddo
               if (dmax > 1._R8P) ok = .false.
            endif
            call st%end_stage(k, bx, h, q)
         enddo
      endif
      call st%finish_step(bx, h, q)
      t = t + h
   enddo
   !$acc wait
   call system_clock(c1)
   ms = real(c1 - c0, R8P) / real(rate, R8P) * 1.e3_R8P
   wpstep = real(work, R8P) / n
   if (.not. firk .and. nimpl > 0) wpstep = wpstep / nimpl ! updates per implicit stage
   allocate(hq(nb, ni, 1, 1, m))
   call dev_memcpy_from_device(dst=hq, src=q)
   if (present(err)) err = maxval(abs(hq(:,:,1,1,1) - spread(ref(:,1), 1, nb)))
   if (present(yref)) yref(1:ni,1:m) = hq(1,1:ni,1,1,1:m)
   call st%destroy
   call dev_free(q) ; call dev_free(rt) ; call dev_free(jac)
   endsubroutine integrate

   subroutine initial(prob, q)
   integer(I4P), intent(in)    :: prob
   real(R8P),    intent(inout) :: q(:,:,:,:,:)
   integer(I4P)                :: b, i

   !$acc parallel loop collapse(2) DEVICEVAR(q)
   do i=1, size(q, 2)
      do b=1, size(q, 1)
         if (prob == P_VDP) then
            q(b,i,1,1,1) = 2._R8P ; q(b,i,1,1,2) = -2._R8P / 3._R8P + 10._R8P / 81._R8P * EPS
         else
            q(b,i,1,1,1) = 1._R8P
         endif
      enddo
   enddo
   endsubroutine initial

   subroutine residual(prob, t, u, r)
   !< r = R(t, u).
   integer(I4P), intent(in)    :: prob
   real(R8P),    intent(in)    :: t
   real(R8P),    intent(in)    :: u(:,:,:,:,:)
   real(R8P),    intent(inout) :: r(:,:,:,:,:)
   real(R8P)                   :: idx2, x
   integer(I4P)                :: b, i, ni, ip, im

   ni = size(u, 2)
   idx2 = real(ni, R8P)**2
   !$acc parallel loop collapse(2) DEVICEVAR(u, r) private(ip, im, x)
   do i=1, ni
      do b=1, size(u, 1)
         if (prob == P_VDP) then
            r(b,i,1,1,1) = u(b,i,1,1,2)
            r(b,i,1,1,2) = ((1._R8P - u(b,i,1,1,1)**2) * u(b,i,1,1,2) - u(b,i,1,1,1)) / EPS
         else
            ip = merge(1_I4P, i + 1_I4P, i == ni) ; im = merge(ni, i - 1_I4P, i == 1)
            x = (real(i, R8P) - 0.5_R8P) / ni
            r(b,i,1,1,1) = DIF * idx2 * (u(b,ip,1,1,1) - 2._R8P * u(b,i,1,1,1) + u(b,im,1,1,1)) - &
                           KAP * (u(b,i,1,1,1) - cos(t + x))
         endif
      enddo
   enddo
   endsubroutine residual

   subroutine jacobian(prob, u, jac)
   !< The block of the cell's stiff part, jac(cell, v, w) = dR_v/du_w (heat: the source's -K alone).
   integer(I4P), intent(in)    :: prob
   real(R8P),    intent(in)    :: u(:,:,:,:,:)
   real(R8P),    intent(inout) :: jac(:,:,:,:,:,:)
   integer(I4P)                :: b, i

   !$acc parallel loop collapse(2) DEVICEVAR(u, jac)
   do i=1, size(u, 2)
      do b=1, size(u, 1)
         if (prob == P_VDP) then
            jac(b,i,1,1,1,1) = 0._R8P ; jac(b,i,1,1,1,2) = 1._R8P
            jac(b,i,1,1,2,1) = (-2._R8P * u(b,i,1,1,1) * u(b,i,1,1,2) - 1._R8P) / EPS
            jac(b,i,1,1,2,2) = (1._R8P - u(b,i,1,1,1)**2) / EPS
         else
            jac(b,i,1,1,1,1) = -KAP
         endif
      enddo
   enddo
   endsubroutine jacobian

   pure function median(x) result(m)
   real(R8P), intent(in) :: x(:)
   real(R8P)             :: m, s(size(x)), tmp
   integer(I4P)          :: i, j

   s = x
   do i=2, size(s)
      tmp = s(i) ; j = i - 1
      do while (j >= 1)
         if (s(j) <= tmp) exit
         s(j+1) = s(j) ; j = j - 1
      enddo
      s(j+1) = tmp
   enddo
   m = s((size(s)+1)/2)
   endfunction median
endprogram selah_bench_firk
