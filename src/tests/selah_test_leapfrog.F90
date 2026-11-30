!< SELAH test: the leapfrog form and its Robert–Asselin–Williams filter (SELAH #3), on the host or the device.

#include "fundal.H"
program selah_test_leapfrog
!< SELAH test: the leapfrog form and its Robert–Asselin–Williams filter (SELAH #3), on the host or the device.
!<
!<+ **Storage.** `registers_needed` is 2 for both leapfrog schemes in the leapfrog form, -1 elsewhere.
!<+ **Kernel.** `selah_leapfrog_step` over a box with ghosts, both layouts, masked and not, filtered and not, against
!<  the four formulas evaluated on the host: active cells to 4 eps (bitwise unfiltered: h = q, q = h + 2 dt r), masked
!<  and ghost cells bitwise untouched; the flat kernel bitwise the box kernel.
!<+ **Filter on sequences.** A constant and a linear sequence are left unchanged (d = 0); ADAM's filter, nu/2 (U^n -
!<  U^{n+1}), is not 0 on the linear one (szaghi/adam#134, the defect not ported).
!<+ **Stepper.** A rotation X' = -w Y, Y' = w X through the stepper (start-up, then leapfrog steps, the history kept
!<  across `finish_step`), against the same arithmetic on the host, for `leapfrog`, `leapfrog-raw` and a custom filter;
!<  a companion stepped with the field is bitwise the field (it takes the field's filter, not the scheme's default).
!<+ **Start-up, restart, checkpoint** (#3 D2-D4). The first step is bitwise one `ssp-22` step in the two-register form,
!<  after which the history holds U^0 bitwise; `restart_history()` mid-run continues bitwise as a fresh stepper started
!<  from the same state (and accepts a new dt); a checkpoint of q and `history_view` written back into a new stepper
!<  with `resume_history(dt)` continues bitwise as the uninterrupted run; `history()` is null outside the leapfrog form.
!<  A dt change without restart stops: `selah_test_xfail_leapfrog_dt`.
!<+ **Queries** (#3 3.3, D5). stage_time 0, stage_weight 0, stage_partition 0, stage_euler_fraction 0 (1 on the start-up's
!<  stages), ssp_coefficient 0, stage_state_is_q and state_aliases_q true, stage_current_admissible false; the axis
!<  bounds those of the filter, against the 80-digit values of notes/integrators-adam-move-check.txt (1e-9, R8P; 5e-3,
!<  R4P, where the shallow crossing of |A| = 1 moves by the 64 eps tolerance divided by its slope, and 0.53 rounds): 1 and 0 unfiltered, 0.4371414817 and 0.1988071571 for leapfrog-raw, 0.9045340337 and 0.1818181818 for RA
!<  (nu = 0.2, alpha = 1), 0 on the imaginary axis for alpha = 1/2. `decay=` stops: `selah_test_xfail_leapfrog_decay`.
use penf, only : I4P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
real(R_P), parameter :: TOL = 4._R_P * epsilon(1._R_P) !< Kernel tolerance, relative to max(|value|, 1).

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
print '(A)', 'device build'
#endif
call storage_counts
call kernel_cases
call filter_sequences
call stepper_rotation(SCHEME_LEAPFROG, -1._R_P, -1._R_P)
call stepper_rotation(SCHEME_LEAPFROG_RAW, -1._R_P, -1._R_P)
call stepper_rotation(SCHEME_LEAPFROG_RAW, 0.1_R_P, 1._R_P)
call companion_case
call startup_case
call restart_case
call checkpoint_case
call queries_case
if (failures > 0) error stop 'selah_test_leapfrog: failed'
print '(A)', 'selah_test_leapfrog: ok'

contains
   subroutine storage_counts()
   !< registers_needed of the leapfrog form.
   type(leapfrog_filter) :: f

   call check(registers_needed(SCHEME_LEAPFROG, FORM_LEAPFROG) == 2, 'registers_needed(leapfrog, leapfrog) = 2')
   call check(registers_needed(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG) == 2, 'registers_needed(leapfrog-raw, leapfrog) = 2')
   call check(registers_needed(SCHEME_RK4, FORM_LEAPFROG) == -1, 'registers_needed(rk4, leapfrog) = -1')
   call check(registers_needed(SCHEME_LEAPFROG, FORM_BUTCHER) == -1, 'registers_needed(leapfrog, butcher) = -1')
   f = leapfrog('no-such-scheme')
   call check(f%nu < 0._R_P, 'unknown leapfrog name: nu < 0')
   endsubroutine storage_counts

   pure function val(i1, i2, i3, i4, i5, seed) result(v)
   !< A dyadic test value in [-2, 2).
   integer(I4P), intent(in) :: i1, i2, i3, i4, i5, seed
   real(R_P)                :: v

   v = real(mod(17*i1 + 31*i2 + 7*i3 + 3*i4 + 11*i5 + 13*seed + 640, 64), R_P) / 16._R_P - 2._R_P
   endfunction val

   subroutine kernel_cases()
   !< Both layouts, masked or not, nu = 0 or the defaults.
   integer(I4P) :: layout, m, f
   character(5) :: ltag(2) = ['first', 'last ']

   do layout=1, 2
      do m=0, 1
         do f=0, 1
            call kernel_case(merge(LAYOUT_V_FIRST, LAYOUT_V_LAST, layout == 1), m == 1, f == 1, trim(ltag(layout)))
         enddo
      enddo
   enddo
   endsubroutine kernel_cases

   subroutine kernel_case(layout, masked, filtered, ltag)
   !< One kernel variant against the host evaluation.
   integer(I4P), intent(in) :: layout
   logical,      intent(in) :: masked, filtered
   character(*), intent(in) :: ltag
   type(box)                :: bx
   real(R_P), pointer       :: h(:,:,:,:,:)=>null(), r(:,:,:,:,:)=>null(), q(:,:,:,:,:)=>null(), mk(:,:,:,:,:)=>null()
   real(R_P), allocatable   :: h0(:,:,:,:,:), r0(:,:,:,:,:), q0(:,:,:,:,:), m0(:,:,:,:,:), h1(:,:,:,:,:), q1(:,:,:,:,:)
   real(R_P), pointer       :: hf(:)=>null(), rf(:)=>null(), qf(:)=>null()
   real(R_P), allocatable   :: hf1(:), qf1(:)
   real(R_P)                :: nu, alpha, dt, w, d, eh, eq
   integer(I4P)             :: ub(5), i1, i2, i3, i4, i5, mc, ierr, cdim
   logical                  :: active, inside, untouched
   character(:), allocatable :: tag

   tag = 'kernel, layout '//ltag//merge(', masked  ', ', unmasked', masked)//merge(', filtered  ', ', unfiltered', filtered)
   dt = 0.375_R_P
   nu = merge(0.2_R_P, 0._R_P, filtered) ; alpha = 0.53_R_P
   bx = box_interior(layout, 3_I4P, 4_I4P, 3_I4P, 2_I4P, 1_I4P, 2_I4P)
   ub = bx%hi ; ub(2:4) = ub(2:4) + 1_I4P
   cdim = component_dim(bx) ; mc = ub(cdim)
   allocate(h0(bx%lb(1):ub(1),bx%lb(2):ub(2),bx%lb(3):ub(3),bx%lb(4):ub(4),bx%lb(5):ub(5)))
   allocate(r0, q0, m0, h1, q1, mold=h0)
   do i5=bx%lb(5), ub(5) ; do i4=bx%lb(4), ub(4) ; do i3=bx%lb(3), ub(3) ; do i2=bx%lb(2), ub(2) ; do i1=bx%lb(1), ub(1)
      h0(i1,i2,i3,i4,i5) = val(i1,i2,i3,i4,i5,1_I4P)
      r0(i1,i2,i3,i4,i5) = val(i1,i2,i3,i4,i5,2_I4P)
      q0(i1,i2,i3,i4,i5) = val(i1,i2,i3,i4,i5,3_I4P)
      m0(i1,i2,i3,i4,i5) = merge(-1._R_P, 1._R_P, mod(i2 + i3 + i4, 3_I4P) /= 0_I4P)
   enddo ; enddo ; enddo ; enddo ; enddo
   call dev_alloc(fptr_dev=h, ubounds=ub, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=r, ubounds=ub, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=q, ubounds=ub, lbounds=bx%lb, ierr=ierr)
   call dev_alloc(fptr_dev=mk, ubounds=ub, lbounds=bx%lb, ierr=ierr)
   call dev_memcpy_to_device(dst=h, src=h0) ; call dev_memcpy_to_device(dst=r, src=r0)
   call dev_memcpy_to_device(dst=q, src=q0) ; call dev_memcpy_to_device(dst=mk, src=m0)
   if (masked) then
      call selah_leapfrog_step(bx, dt, nu, alpha, h, r, q, mk)
   else
      call selah_leapfrog_step(bx, dt, nu, alpha, h, r, q)
   endif
   call dev_memcpy_from_device(dst=h1, src=h) ; call dev_memcpy_from_device(dst=q1, src=q)
   eh = 0._R_P ; eq = 0._R_P ; untouched = .true.
   do i5=bx%lb(5), ub(5) ; do i4=bx%lb(4), ub(4) ; do i3=bx%lb(3), ub(3) ; do i2=bx%lb(2), ub(2) ; do i1=bx%lb(1), ub(1)
      inside = all([i1, i2, i3, i4, i5] >= bx%lo) .and. all([i1, i2, i3, i4, i5] <= bx%hi)
      if (layout == LAYOUT_V_FIRST) then
         active = inside .and. (.not. masked .or. m0(mc,i2,i3,i4,i5) < 0._R_P)
      else
         active = inside .and. (.not. masked .or. m0(i1,i2,i3,i4,mc) < 0._R_P)
      endif
      if (active) then
         w = h0(i1,i2,i3,i4,i5) + 2._R_P * dt * r0(i1,i2,i3,i4,i5)
         if (filtered) then
            d = 0.5_R_P * nu * (h0(i1,i2,i3,i4,i5) - 2._R_P * q0(i1,i2,i3,i4,i5) + w)
            eh = max(eh, abs(h1(i1,i2,i3,i4,i5) - (q0(i1,i2,i3,i4,i5) + alpha * d)) / &
                         max(abs(q0(i1,i2,i3,i4,i5) + alpha * d), 1._R_P))
            eq = max(eq, abs(q1(i1,i2,i3,i4,i5) - (w + (alpha - 1._R_P) * d)) / max(abs(w + (alpha - 1._R_P) * d), 1._R_P))
         else ! bitwise
            if (h1(i1,i2,i3,i4,i5) /= q0(i1,i2,i3,i4,i5)) eh = huge(1._R_P)
            if (q1(i1,i2,i3,i4,i5) /= w) eq = huge(1._R_P)
         endif
      else
         untouched = untouched .and. h1(i1,i2,i3,i4,i5) == h0(i1,i2,i3,i4,i5) .and. &
                     q1(i1,i2,i3,i4,i5) == q0(i1,i2,i3,i4,i5)
      endif
   enddo ; enddo ; enddo ; enddo ; enddo
   call check(eh <= TOL .and. eq <= TOL, tag//': active cells as the formulas'//merge(' (to 4 eps)', ' (bitwise) ', filtered))
   call check(untouched, tag//': ghost and masked cells untouched, bitwise')
   if (.not. masked .and. layout == LAYOUT_V_FIRST) then ! the flat kernel on the same data, bitwise the box kernel
      call dev_alloc(fptr_dev=hf, ubounds=[size(h0, kind=I4P)], lbounds=[1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=rf, ubounds=[size(h0, kind=I4P)], lbounds=[1_I4P], ierr=ierr)
      call dev_alloc(fptr_dev=qf, ubounds=[size(h0, kind=I4P)], lbounds=[1_I4P], ierr=ierr)
      call dev_memcpy_to_device(dst=hf, src=reshape(h0, [size(h0)]))
      call dev_memcpy_to_device(dst=rf, src=reshape(r0, [size(h0)]))
      call dev_memcpy_to_device(dst=qf, src=reshape(q0, [size(h0)]))
      call selah_leapfrog_step(dt, nu, alpha, hf, rf, qf)
      allocate(hf1(size(h0)), qf1(size(h0)))
      call dev_memcpy_from_device(dst=hf1, src=hf) ; call dev_memcpy_from_device(dst=qf1, src=qf)
      ! the flat kernel updates every element (ghosts too): compare the box's cells only
      call check(all(pack(reshape(hf1, shape(h0), order=[1,2,3,4,5]), inbox(bx, ub)) == pack(h1, inbox(bx, ub))) .and. &
                 all(pack(reshape(qf1, shape(h0), order=[1,2,3,4,5]), inbox(bx, ub)) == pack(q1, inbox(bx, ub))), &
                 tag//': the flat kernel bitwise the box kernel')
      call dev_free(hf) ; call dev_free(rf) ; call dev_free(qf)
   endif
   call dev_free(h) ; call dev_free(r) ; call dev_free(q) ; call dev_free(mk)
   endsubroutine kernel_case

   function inbox(bx, ub) result(m)
   !< The cells of the box, as a logical array of the field's shape.
   type(box),    intent(in) :: bx
   integer(I4P), intent(in) :: ub(5)
   logical, allocatable     :: m(:,:,:,:,:)
   integer(I4P)             :: i1, i2, i3, i4, i5

   allocate(m(bx%lb(1):ub(1),bx%lb(2):ub(2),bx%lb(3):ub(3),bx%lb(4):ub(4),bx%lb(5):ub(5)))
   do i5=bx%lb(5), ub(5) ; do i4=bx%lb(4), ub(4) ; do i3=bx%lb(3), ub(3) ; do i2=bx%lb(2), ub(2) ; do i1=bx%lb(1), ub(1)
      m(i1,i2,i3,i4,i5) = all([i1, i2, i3, i4, i5] >= bx%lo) .and. all([i1, i2, i3, i4, i5] <= bx%hi)
   enddo ; enddo ; enddo ; enddo ; enddo
   endfunction inbox

   subroutine filter_sequences()
   !< A constant and a linear sequence through one filtered step: unchanged. ADAM's filter on the linear one: not 0.
   real(R_P), pointer :: h(:)=>null(), r(:)=>null(), q(:)=>null()
   real(R_P)          :: hh(1), qq(1), dt, nu, d_adam
   integer(I4P)       :: ierr

   call dev_alloc(fptr_dev=h, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=r, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P], lbounds=[1_I4P], ierr=ierr)
   dt = 0.5_R_P ; nu = 0.2_R_P
   ! constant 3, 3, 3: r = 0
   call dev_memcpy_to_device(dst=h, src=[3._R_P]) ; call dev_memcpy_to_device(dst=q, src=[3._R_P])
   call dev_memcpy_to_device(dst=r, src=[0._R_P])
   call selah_leapfrog_step(dt, nu, 0.53_R_P, h, r, q)
   call dev_memcpy_from_device(dst=hh, src=h) ; call dev_memcpy_from_device(dst=qq, src=q)
   call check(hh(1) == 3._R_P .and. qq(1) == 3._R_P, 'filter: the constant sequence 3, 3, 3 unchanged')
   ! linear 1, 2, 3: U^{n+1} = U^{n-1} + 2 dt r = 3 with r = 2
   call dev_memcpy_to_device(dst=h, src=[1._R_P]) ; call dev_memcpy_to_device(dst=q, src=[2._R_P])
   call dev_memcpy_to_device(dst=r, src=[2._R_P])
   call selah_leapfrog_step(dt, nu, 0.53_R_P, h, r, q)
   call dev_memcpy_from_device(dst=hh, src=h) ; call dev_memcpy_from_device(dst=qq, src=q)
   call check(hh(1) == 2._R_P .and. qq(1) == 3._R_P, 'filter: the linear sequence 1, 2, 3 unchanged')
   d_adam = 0.5_R_P * nu * (2._R_P - 3._R_P) ! ADAM: nu/2 (U^n - 2 U^{n+1} + U^{n+1})
   call check(d_adam /= 0._R_P, 'filter: ADAM''s displacement on the linear sequence is not 0 (the defect not ported)')
   call dev_free(h) ; call dev_free(r) ; call dev_free(q)
   endsubroutine filter_sequences

   subroutine rotation_residual(w, q, r)
   !< r(1,:) = -w q(2,:), r(2,:) = w q(1,:).
   real(R_P), intent(in)    :: w
   real(R_P), intent(in)    :: q(1:,1:)
   real(R_P), intent(inout) :: r(1:,1:)
   integer(I4P)             :: i

   !$acc parallel loop independent DEVICEVAR(q, r)
   !$omp OMPLOOP DEVICEPTR(q, r)
   do i=1, size(q, 2)
      r(1,i) = -w * q(2,i)
      r(2,i) =  w * q(1,i)
   enddo
   endsubroutine rotation_residual

   subroutine host_reference(nu, alpha, w, dt, nsteps, y)
   !< The same steps in host arithmetic: one ssp-22 step (two-register form), then leapfrog + filter.
   real(R_P),    intent(in)    :: nu, alpha, w, dt
   integer(I4P), intent(in)    :: nsteps
   real(R_P),    intent(inout) :: y(2)
   real(R_P)                   :: u0(2), hh(2), r(2), wn(2), d(2)
   integer(I4P)                :: step

   u0 = y
   r = [-w * y(2), w * y(1)] ; y = 0._R_P * u0 + 1._R_P * y + dt * 1._R_P * r
   r = [-w * y(2), w * y(1)] ; y = 0.5_R_P * u0 + 0.5_R_P * y + dt * 0.5_R_P * r
   hh = u0
   do step=2, nsteps
      r = [-w * y(2), w * y(1)]
      wn = hh + 2._R_P * dt * r
      if (nu == 0._R_P) then
         hh = y ; y = wn
      else
         d = 0.5_R_P * nu * (hh - 2._R_P * y + wn)
         hh = y + alpha * d ; y = wn + (alpha - 1._R_P) * d
      endif
   enddo
   endsubroutine host_reference

   subroutine run_stepper(st, q, w, dt, nsteps)
   !< nsteps steps of the stepper st on q (rank 2, (2, n)).
   type(stepper), intent(inout) :: st
   real(R_P),     intent(inout) :: q(:,:)
   real(R_P),     intent(in)    :: w, dt
   integer(I4P),  intent(in)    :: nsteps
   type(box)                    :: bx
   real(R_P), pointer           :: r(:,:)
   integer(I4P)                 :: step, k

   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[2_I4P, size(q, 2, kind=I4P)], ngc=0_I4P, components=.true.)
   do step=1, nsteps
      call st%begin_step(bx, q)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, q)
         call st%rhs_register_view(r)
         call rotation_residual(w, q, r)
         call st%end_stage(k, bx, dt, q)
      enddo
      call st%finish_step(bx, dt, q)
   enddo
   endsubroutine run_stepper

   subroutine stepper_rotation(name, nu, alpha)
   !< 6 steps of the rotation through the stepper, 3 identical cells, against host_reference.
   character(*), intent(in) :: name
   real(R_P),    intent(in) :: nu, alpha !< < 0: the scheme's default.
   type(stepper)            :: st
   type(leapfrog_filter)    :: f
   real(R_P), pointer       :: q(:,:)=>null()
   real(R_P)                :: y(2), qh(2,3), w, dt, err
   integer(I4P)             :: ierr
   character(:), allocatable :: tag

   w = 1.5_R_P ; dt = 0.125_R_P
   f = leapfrog(name)
   if (nu >= 0._R_P) f = leapfrog_filter(nu=nu, alpha=alpha)
   tag = 'stepper, '//name
   if (nu >= 0._R_P) tag = tag//' (nu = 0.1, alpha = 1)'
   call dev_alloc(fptr_dev=q, ubounds=[2_I4P, 3_I4P], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   qh = spread([1._R_P, 0._R_P], 2, 3)
   call dev_memcpy_to_device(dst=q, src=qh)
   if (nu >= 0._R_P) then
      call st%initialize(name, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true., nu=nu, alpha=alpha)
   else
      call st%initialize(name, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   endif
   call check(st%stages() == 2 .and. .not. st%history_is_ready(), tag//': the first step is the 2-stage start-up')
   call run_stepper(st, q, w, dt, 1_I4P)
   call check(st%stages() == 1 .and. st%history_is_ready(), tag//': after it, 1 stage and the history ready')
   call run_stepper(st, q, w, dt, 5_I4P)
   call dev_memcpy_from_device(dst=qh, src=q)
   y = [1._R_P, 0._R_P]
   call host_reference(f%nu, f%alpha, w, dt, 6_I4P, y)
   err = maxval(abs(qh - spread(y, 2, 3)))
   print '(A,ES10.2)', '        '//tag//': difference from the host arithmetic', err
   call check(err <= 16._R_P * epsilon(1._R_P), tag//': 6 steps as the host arithmetic (16 eps)')
   call st%destroy
   call dev_free(q)
   endsubroutine stepper_rotation

   subroutine companion_case()
   !< A leapfrog-raw field with nu = 0.1, alpha = 0.6 and its companion, on the same state: bitwise equal.
   type(stepper)      :: st, cp
   real(R_P), pointer :: q(:,:)=>null(), p(:,:)=>null()
   real(R_P)          :: qh(2,3), ph(2,3)
   integer(I4P)       :: ierr

   call dev_alloc(fptr_dev=q, ubounds=[2_I4P, 3_I4P], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=p, ubounds=[2_I4P, 3_I4P], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   qh = spread([1._R_P, 0._R_P], 2, 3)
   call dev_memcpy_to_device(dst=q, src=qh) ; call dev_memcpy_to_device(dst=p, src=qh)
   call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true., &
                      nu=0.1_R_P, alpha=0.6_R_P)
   call cp%initialize_companion(st, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call run_both(st, cp, q, p, 7_I4P)
   call dev_memcpy_from_device(dst=qh, src=q) ; call dev_memcpy_from_device(dst=ph, src=p)
   call check(all(qh == ph), 'companion of a leapfrog-raw field with its own filter: bitwise the field')
   call check(cp%imag_axis_bound() == st%imag_axis_bound(), 'companion: the field''s filter (its imaginary-axis bound)')
   call st%destroy ; call cp%destroy
   call dev_free(q) ; call dev_free(p)
   endsubroutine companion_case

   subroutine run_both(st, cp, q, p, nsteps)
   !< nsteps steps of a field stepper and its companion, driven together.
   type(stepper), intent(inout) :: st, cp
   real(R_P),     intent(inout) :: q(:,:), p(:,:)
   integer(I4P),  intent(in)    :: nsteps
   type(box)                    :: bx
   real(R_P), pointer           :: r(:,:), s(:,:)
   integer(I4P)                 :: step, k

   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], ngc=0_I4P, components=.true.)
   do step=1, nsteps
      call st%begin_step(bx, q) ; call cp%begin_step(bx, p)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.125_R_P, q) ; call cp%begin_stage(k, bx, 0.125_R_P, p)
         call st%rhs_register_view(r) ; call cp%rhs_register_view(s)
         call rotation_residual(1.5_R_P, q, r) ; call rotation_residual(1.5_R_P, p, s)
         call st%end_stage(k, bx, 0.125_R_P, q) ; call cp%end_stage(k, bx, 0.125_R_P, p)
      enddo
      call st%finish_step(bx, 0.125_R_P, q) ; call cp%finish_step(bx, 0.125_R_P, p)
   enddo
   endsubroutine run_both
   subroutine new_state(q, n)
   !< q (2, n) = (1, 0) per cell, device memory.
   real(R_P), pointer, intent(inout) :: q(:,:)
   integer(I4P),       intent(in)    :: n
   integer(I4P)                      :: ierr

   call dev_alloc(fptr_dev=q, ubounds=[2_I4P, n], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=q, src=spread([1._R_P, 0._R_P], 2, n))
   endsubroutine new_state

   subroutine startup_case()
   !< The first leapfrog step against ssp-22 in the two-register form; the history after it.
   type(stepper)      :: st, s22
   real(R_P), pointer :: q(:,:)=>null(), p(:,:)=>null(), h(:,:)
   real(R_P)          :: qh(2,3), ph(2,3), hh(2,3)

   call new_state(q, 3_I4P) ; call new_state(p, 3_I4P)
   call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call s22%initialize(SCHEME_SSP_22, FORM_SHU_OSHER_2R, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call check(abs(st%stage_time(2) - 1._R_P) == 0._R_P .and. st%stage_time(1) == 0._R_P, &
              'start-up: stage times 0 and 1 (ssp-22)')
   call run_stepper(st, q, 1.5_R_P, 0.125_R_P, 1_I4P)
   call run_stepper(s22, p, 1.5_R_P, 0.125_R_P, 1_I4P)
   call dev_memcpy_from_device(dst=qh, src=q) ; call dev_memcpy_from_device(dst=ph, src=p)
   call check(all(qh == ph), 'start-up: bitwise one ssp-22 step in the two-register form')
   call st%history_view(h)
   call dev_memcpy_from_device(dst=hh, src=h)
   call check(all(hh == spread([1._R_P, 0._R_P], 2, 3)), 'start-up: the history is U^0, bitwise')
   call check(st%stage_time(1) == 0._R_P, 'after the start-up: stage time 0 (t^n)')
   call s22%history_view(h)
   call check(.not. associated(h) .and. .not. associated(s22%history()) .and. .not. s22%history_is_ready(), &
              'history() and history_view(h) are null outside the leapfrog form')
   call st%destroy ; call s22%destroy ; call dev_free(q) ; call dev_free(p)
   endsubroutine startup_case

   subroutine restart_case()
   !< 4 steps, restart_history, 5 steps with a new dt == a fresh stepper from the state after 4 steps, 5 steps.
   type(stepper)      :: a, b
   real(R_P), pointer :: q(:,:)=>null(), p(:,:)=>null()
   real(R_P)          :: qh(2,3), ph(2,3)

   call new_state(q, 3_I4P)
   call a%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call run_stepper(a, q, 1.5_R_P, 0.125_R_P, 4_I4P)
   call dev_memcpy_from_device(dst=qh, src=q)
   call new_state(p, 3_I4P) ; call dev_memcpy_to_device(dst=p, src=qh)
   call a%restart_history
   call check(.not. a%history_is_ready() .and. a%stages() == 2, 'restart_history: the next step is the start-up')
   call run_stepper(a, q, 1.5_R_P, 0.0625_R_P, 5_I4P) ! a new dt is accepted after the restart
   call b%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call run_stepper(b, p, 1.5_R_P, 0.0625_R_P, 5_I4P)
   call dev_memcpy_from_device(dst=qh, src=q) ; call dev_memcpy_from_device(dst=ph, src=p)
   call check(all(qh == ph), 'restart_history mid-run, new dt: bitwise a fresh stepper from the same state')
   call a%destroy ; call b%destroy ; call dev_free(q) ; call dev_free(p)
   endsubroutine restart_case

   subroutine checkpoint_case()
   !< 3 steps, a checkpoint (q, history), 6 more steps; a new stepper restarted from the checkpoint: the same 6 steps.
   type(stepper)      :: a, b
   real(R_P), pointer :: q(:,:)=>null(), p(:,:)=>null(), h(:,:)
   real(R_P)          :: qh(2,3), ph(2,3), qc(2,3), hc(2,3)

   call new_state(q, 3_I4P)
   call a%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call run_stepper(a, q, 1.5_R_P, 0.125_R_P, 3_I4P)
   call a%history_view(h)
   call dev_memcpy_from_device(dst=qc, src=q) ; call dev_memcpy_from_device(dst=hc, src=h)   ! the checkpoint
   call run_stepper(a, q, 1.5_R_P, 0.125_R_P, 6_I4P)
   call new_state(p, 3_I4P) ; call dev_memcpy_to_device(dst=p, src=qc)
   call b%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call b%history_view(h)
   call dev_memcpy_to_device(dst=h, src=hc)
   call b%resume_history(0.125_R_P)
   call check(b%history_is_ready() .and. b%stages() == 1, 'resume_history: the next step is a leapfrog step')
   call run_stepper(b, p, 1.5_R_P, 0.125_R_P, 6_I4P)
   call dev_memcpy_from_device(dst=qh, src=q) ; call dev_memcpy_from_device(dst=ph, src=p)
   call check(all(qh == ph), 'checkpoint of q and the history, resume_history: bitwise the uninterrupted run')
   call a%destroy ; call b%destroy ; call dev_free(q) ; call dev_free(p)
   endsubroutine checkpoint_case
   subroutine queries_case()
   !< The stepper's queries for the leapfrog form, and the axis bounds against the 80-digit values.
   type(stepper)      :: st
   real(R_P), pointer :: q(:,:)=>null()
   real(R_P)          :: tol
   logical            :: start_ok

   tol = merge(5.e-3_R_P, 1.e-9_R_P, epsilon(1._R_P) > 1.e-10_R_P)
   call new_state(q, 3_I4P)
   call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   start_ok = st%stage_euler_fraction(1) == 1._R_P .and. st%stage_euler_fraction(2) == 1._R_P
   call check(start_ok, 'queries: the start-up''s stages are forward-Euler steps of the whole dt (ssp-22)')
   call run_stepper(st, q, 1.5_R_P, 0.125_R_P, 2_I4P)
   call check(st%stage_time(1) == 0._R_P .and. st%stage_weight(1) == 0._R_P .and. st%stage_partition(1) == 0 .and. &
              st%stage_euler_fraction(1) == 0._R_P .and. st%ssp_coefficient() == 0._R_P, &
              'queries: stage_time 0, stage_weight 0, partition 0, Euler fraction 0, SSP 0')
   call check(st%stage_state_is_q(1) .and. st%state_aliases_q() .and. .not. st%stage_current_admissible(), &
              'queries: the stage is on q, no stage currents')
   call check(abs(st%imag_axis_bound() - 0.4371414817_R_P) <= tol .and. &
              abs(st%real_axis_bound() - 0.1988071571_R_P) <= tol, 'queries: leapfrog-raw bounds 0.4371414817, 0.1988071571')
   call st%destroy
   call st%initialize(SCHEME_LEAPFROG, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true.)
   call check(abs(st%imag_axis_bound() - 1._R_P) <= tol .and. st%real_axis_bound() <= tol, &
              'queries: leapfrog bounds 1 and 0')
   call st%destroy
   call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true., &
                      nu=0.2_R_P, alpha=1._R_P)
   call check(abs(st%imag_axis_bound() - 0.9045340337_R_P) <= tol .and. &
              abs(st%real_axis_bound() - 0.1818181818_R_P) <= tol, 'queries: RA (nu = 0.2) bounds 0.9045340337, 0.1818181818')
   call st%destroy
   call st%initialize(SCHEME_LEAPFROG_RAW, FORM_LEAPFROG, lb=[1_I4P, 1_I4P], ub=[2_I4P, 3_I4P], components=.true., &
                      nu=0.2_R_P, alpha=0.5_R_P)
   call check(st%imag_axis_bound() <= tol .and. abs(st%real_axis_bound() - 0.2_R_P) <= tol, &
              'queries: alpha = 1/2 unconditionally unstable on the imaginary axis (0), real bound 0.2')
   call st%destroy
   call dev_free(q)
   endsubroutine queries_case
endprogram selah_test_leapfrog
