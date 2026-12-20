!< SELAH regression C4 on the device: the golden file's stepper and Newton cases computed with device fields.

#include "fundal.H"
program selah_test_golden_device
!< SELAH regression C4 on the device: the golden file's stepper and Newton cases computed with device fields.
!<
!< selah_test_golden passes host arrays to the stepper and the kernels, so the device builds leave it out. This program
!< computes the golden file's lines that run through the device kernels, with every field in FUNDAL's dev_alloc memory
!< (device memory in a device build, host memory in a host build), and compares them with the same golden file, by
!< label, to the same tolerance (1000 eps(R_P), relative to max(|value|, 1)):
!<+ `rk <scheme> <form>`, every Runge-Kutta scheme in every form the file has, and `dirk <scheme> fixed-point`: the
!<  stepper's kernels on y' = L y (selah_test_golden's rk_run), 3 steps of 1/16. The caller's residual is computed on the
!<  host, as in selah_test_golden: the stage state copied out, the residual copied in (the stepper's kernels run on the
!<  device, the residual's arithmetic is the host program's);
!<+ `firk <scheme> solve`: SELAH's solve of the fully implicit stages (selah_test_golden's firk_solve_run), the frozen
!<  block in device memory;
!<+ `newton block ...` and `newton firk ...`: the per-cell Newton kernels, selah_golden_newton.INC, the code of
!<  selah_test_golden itself.
!< Every line of those kinds in the file is computed (the program reads the labels from the file): none is skipped. In a
!< host build the values are selah_test_golden's, bit for bit.
!<
!< Usage: selah_test_golden_device   from the source root, or with SELAH_SRC set
use penf, only : I4P, R8P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
use gideon, only : gideon_fd_d2_c2
implicit none
integer(I4P), parameter :: N=32
real(R_P),    parameter :: TOL = 1000._R_P * epsilon(1._R_P)
character(*), parameter :: GOLDEN_R8 = 'src/tests/golden/selah_golden_v21.txt'
character(*), parameter :: GOLDEN_R4 = 'src/tests/golden/selah_golden_r4_v21.txt'
integer,      parameter :: MAXREC=400
character(64)           :: labels(MAXREC) ! the Newton cases, computed first (selah_golden_newton.INC's record)
real(R_P)               :: values(N,MAXREC)
integer                 :: nrec = 0

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call newton_v21
if (R_P == R8P) then
   call compare_golden(locate(GOLDEN_R8))
else
   call compare_golden(locate(GOLDEN_R4))
endif
if (failures > 0) error stop 'selah_test_golden_device: failed'
print '(A)', 'selah_test_golden_device: ok'

contains
   subroutine record(label, v)
   !< Keep one line of N values (the Newton cases).
   character(*), intent(in) :: label
   real(R_P),    intent(in) :: v(:)

   if (nrec == MAXREC) error stop 'selah_test_golden_device: raise MAXREC'
   nrec = nrec + 1
   labels(nrec) = label
   values(:, nrec) = 0._R_P
   values(1:size(v), nrec) = v
   endsubroutine record

   pure function dyadic(i, seed) result(v)
   !< selah_test_golden's dyadic values: (((i * 37 + seed * 11) mod 61) - 30) / 32.
   integer, intent(in) :: i, seed
   real(R_P)           :: v
   v = real(modulo(i * 37 + seed * 11, 61) - 30, R_P) / 32._R_P
   endfunction dyadic

   pure function str(i) result(c)
   !< An integer as text.
   integer, intent(in) :: i
   character(12)       :: c
   write(c, '(I0)') i
   endfunction str

#include "selah_golden_newton.INC"

   function rk_run(name, form) result(v)
   !< selah_test_golden's rk_run with device fields: 3 steps of y' = L y, L periodic tridiagonal (1/4, -1/2 + 1/8, 1/4),
   !< dt = 1/16, y0 dyadic; the residual on the host from the stage state copied out, then copied into the register.
   character(*), intent(in) :: name, form
   real(R_P)                :: v(N)
   real(R_P), pointer       :: y(:,:,:,:,:)=>null(), u(:,:,:,:,:)=>null(), r(:,:,:,:,:)=>null()
   real(R_P), allocatable   :: hy(:,:,:,:,:), hu(:,:,:,:,:), hr(:,:,:,:,:)
   real(R_P)                :: d
   type(stepper)            :: st
   type(box)                :: bx
   integer(I4P)             :: step, k, i, ierr, lb5(5), ub5(5)

   allocate(hy(1:1, 0:N+1, 0:2, 0:2, 1:1)) ; hy = 0._R_P
   hy(1,1:N,1,1,1) = [(dyadic(int(i), 1), i=1, N)]
   allocate(hu, mold=hy) ; allocate(hr, mold=hy)
   lb5 = lbound(hy) ; ub5 = ubound(hy) ! named arrays: LFortran's UBOUND to an explicit-shape dummy (lfortran#18495)
   call dev_alloc(fptr_dev=y, ubounds=ub5, lbounds=lb5, ierr=ierr)
   call dev_memcpy_to_device(dst=y, src=hy)
   bx = box_interior(LAYOUT_V_FIRST, 1_I4P, N, 1_I4P, 1_I4P, 1_I4P, 1_I4P)
   call st%initialize(name, form, lb=lb5, ub=ub5)
   do step=1, 3
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, 0.0625_R_P, y)
         if (st%stage_state_is_q(k)) then ; u => y ; else ; u => st%stage_state() ; endif
         r => st%rhs_register()
         call dev_memcpy_from_device(dst=hu, src=u) ; call dev_memcpy_from_device(dst=hr, src=r)
         hu(1,0,1,1,1) = hu(1,N,1,1,1) ; hu(1,N+1,1,1,1) = hu(1,1,1,1,1)
         do i=1, N                                ! 0.25 d2u/dx2 (GIDEON's centred FD, dx = 1) + 0.125 u
            call gideon_fd_d2_c2([hu(1,i-1,1,1,1), hu(1,i,1,1,1), hu(1,i+1,1,1,1)], 1._R_P, d)
            hr(1,i,1,1,1) = 0.25_R_P * d + 0.125_R_P * hu(1,i,1,1,1)
         enddo
         call dev_memcpy_to_device(dst=u, src=hu) ; call dev_memcpy_to_device(dst=r, src=hr)
         call st%end_stage(k, bx, 0.0625_R_P, y)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
   enddo
   call dev_memcpy_from_device(dst=hy, src=y)
   v = hy(1,1:N,1,1,1)
   call st%destroy
   call dev_free(y)
   endfunction rk_run

   function firk_solve_run(name) result(v)
   !< selah_test_golden's firk_solve_run with device fields: y' = B_i y on 16 cells of 2 components, B_i = [[-1/8, 1/4 +
   !< i/64], [-1/4, -1/16]], 3 steps of 1/16 by SELAH's solve (iterations=2), the residual on the host as in rk_run.
   character(*), intent(in) :: name
   real(R_P)                :: v(N)
   real(R_P), pointer       :: y(:,:,:,:,:)=>null(), jac(:,:,:,:,:,:)=>null(), u(:,:,:,:,:)=>null()
   real(R_P), pointer       :: r(:,:,:,:,:)=>null()
   real(R_P), allocatable   :: hy(:,:,:,:,:), hj(:,:,:,:,:,:), hu(:,:,:,:,:), hr(:,:,:,:,:)
   type(stepper)            :: st
   type(box)                :: bx
   real(R_P)                :: dmax
   integer(I4P)             :: step, it, k, i, ierr, lb5(5), ub5(5)

   allocate(hy(1:2, 1:N/2, 1:1, 1:1, 1:1), hj(1:2, 1:N/2, 1:1, 1:1, 1:1, 1:2))
   hy(1,:,1,1,1) = [(dyadic(int(i), 8), i=1, N/2)] ; hy(2,:,1,1,1) = [(dyadic(int(i), 9), i=1, N/2)]
   do i=1, N/2
      hj(1,i,1,1,1,1) = -0.125_R_P ; hj(1,i,1,1,1,2) = 0.25_R_P + real(i, R_P) / 64._R_P
      hj(2,i,1,1,1,1) = -0.25_R_P  ; hj(2,i,1,1,1,2) = -0.0625_R_P
   enddo
   allocate(hu, mold=hy) ; allocate(hr, mold=hy)
   lb5 = lbound(hy) ; ub5 = ubound(hy) ! named arrays: LFortran's UBOUND to an explicit-shape dummy (lfortran#18495)
   call dev_alloc(fptr_dev=y, ubounds=ub5, lbounds=lb5, ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[ub5, 2_I4P], lbounds=[lb5, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=y, src=hy) ; call dev_memcpy_to_device(dst=jac, src=hj)
   bx = box_interior(LAYOUT_V_FIRST, 2_I4P, int(N/2, I4P), 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   call st%initialize(name, FORM_FULLY_IMPLICIT, lb=lb5, ub=ub5, iterations=2_I4P)
   do step=1, 3
      call st%begin_step(bx, y)
      do it=1, 2
         call st%begin_iteration(it, bx, y)
         do k=1, st%stages()
            u => st%stage_state(k) ; r => st%rhs_register(k)
            call dev_memcpy_from_device(dst=hu, src=u)
            hr(1,:,1,1,1) = hj(1,:,1,1,1,1) * hu(1,:,1,1,1) + hj(1,:,1,1,1,2) * hu(2,:,1,1,1)
            hr(2,:,1,1,1) = hj(2,:,1,1,1,1) * hu(1,:,1,1,1) + hj(2,:,1,1,1,2) * hu(2,:,1,1,1)
            call dev_memcpy_to_device(dst=r, src=hr)
         enddo
         call st%solve_iteration(bx, 0.0625_R_P, jac, dmax)
         call st%end_iteration(it)
      enddo
      call st%finish_step(bx, 0.0625_R_P, y)
   enddo
   call dev_memcpy_from_device(dst=hy, src=y)
   v(1:N/2) = hy(1,:,1,1,1) ; v(N/2+1:N) = hy(2,:,1,1,1)
   call st%destroy
   call dev_free(y) ; call dev_free(jac)
   endfunction firk_solve_run

   function locate(rel) result(p)
   !< The golden file: rel from the working directory, else from $SELAH_SRC.
   character(*), intent(in)  :: rel
   character(:), allocatable :: p
   character(512)            :: src
   integer                   :: l, st
   logical                   :: there

   p = rel
   inquire(file=p, exist=there)
   if (there) return
   call get_environment_variable('SELAH_SRC', src, l, st)
   if (st == 0 .and. l > 0) p = trim(src)//'/'//rel
   endfunction locate

   subroutine compare_golden(file)
   !< Every line of the kinds above, computed and compared with the file's.
   character(*), intent(in) :: file
   character(64)            :: lab, w1, w2, w3
   character(4096)          :: line
   real(R_P)                :: ref(N), v(N), worst
   integer                  :: u, ios, l, nbit, nval, nrk, ndirk, nfirk, nnewton, nmiss
   logical                  :: there

   inquire(file=file, exist=there)
   if (.not. there) error stop 'selah_test_golden_device: golden file not found (run from the source root, or set SELAH_SRC)'
   open(newunit=u, file=file, status='old', action='read')
   nbit = 0 ; nval = 0 ; nrk = 0 ; ndirk = 0 ; nfirk = 0 ; nnewton = 0 ; nmiss = 0 ; worst = 0._R_P
   do
      read(u, '(A)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:1) == '#') cycle
      lab = line(1:64)
      call words(lab, w1, w2, w3)
      select case (trim(w1))
      case ('rk')
         v = rk_run(trim(w2), trim(w3)) ; nrk = nrk + 1
      case ('dirk')
         if (trim(w3) /= 'fixed-point') cycle
         v = rk_run(trim(w2), FORM_BUTCHER) ; ndirk = ndirk + 1
      case ('firk')
         v = firk_solve_run(trim(w2)) ; nfirk = nfirk + 1
      case ('newton')
         l = 0
         do ios=1, nrec ! not findloc on a character array (portability)
            if (labels(ios) == lab) then
               l = ios ; exit
            endif
         enddo
         ios = 0
         if (l == 0) then
            nmiss = nmiss + 1 ; print '(A)', '  FAIL  golden case not computed: '//trim(lab) ; cycle
         endif
         v = values(:,l) ; nnewton = nnewton + 1
      case default
         cycle
      endselect
      read(line(65:), *) ref
      nval = nval + N
      nbit = nbit + count(v == ref)
      worst = max(worst, maxval(abs(v - ref) / max(abs(ref), 1._R_P)))
      call check(all(abs(v - ref) <= TOL * max(abs(ref), 1._R_P)), 'golden (device fields) '//trim(lab))
   enddo
   close(u)
   call check(nmiss == 0 .and. nnewton == nrec, 'every Newton case computed is in the golden file, and the reverse')
   call check(nrk > 0 .and. ndirk > 0 .and. nfirk > 0, 'the file has rk, dirk and firk lines')
   print '(A,4(I0,A))', 'golden (device fields): ', nrk, ' rk, ', ndirk, ' dirk, ', nfirk, ' firk, ', nnewton, &
                        ' newton lines'
   print '(A,I0,A,I0,A,ES9.2)', 'golden (device fields): ', nbit, ' of ', nval, &
                                ' values bitwise equal; worst relative difference ', worst
   endsubroutine compare_golden

   subroutine words(lab, w1, w2, w3)
   !< The first three blank-separated words of a label (not a list-directed read: a slash would end it).
   character(*), intent(in)  :: lab
   character(*), intent(out) :: w1, w2, w3
   integer                   :: a, b, k

   w1 = '' ; w2 = '' ; w3 = ''
   b = 0
   do k=1, 3
      a = b + verify(lab(b+1:), ' ')
      if (a == b) return ! nothing but blanks left
      b = index(lab(a:)//' ', ' ') + a - 2
      select case (k)
      case (1) ; w1 = lab(a:b)
      case (2) ; w2 = lab(a:b)
      case (3) ; w3 = lab(a:b)
      endselect
   enddo
   endsubroutine words
endprogram selah_test_golden_device
