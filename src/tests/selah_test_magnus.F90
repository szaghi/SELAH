!< SELAH test: the commutator-free Magnus stepper (selah_magnus), its contract and its exponentials, on the host or the device.

#include "fundal.H"
program selah_test_magnus
!< SELAH test: the commutator-free Magnus stepper (selah_magnus), its contract and its exponentials, on the host or the
!< device.
!<
!<+ **The catalogue.** Every scheme's nodes are the Gauss nodes of [0, 1] (ascending, inside) and sum_j a_jk their
!<  weights, within 4 eps (on a commuting A the product is the exponential of the Gauss quadrature of A).
!<+ **The exponential.** One step on a constant block (cf4-2): a rotation by 0.3 and by 40 (6 squarings) as
!<  (cos, sin) within 64 and 2000 eps, the norm within 16 eps; the non-normal block [[-1, 3], [0, -2]] as its closed
!<  form within 64 eps; a 16 x 16 skew-symmetric block (MAGNUS_MAX_BLOCK) against a Taylor series with scaling and
!<  squaring computed here, within 1e3 eps, the norm within 64 eps.
!<+ **The degrees** (#12 2.1). The Pade degree follows the block's norm (3, 5, 7, 9 below Higham's theta_m, then 9 with
!<  scaling): a 5 x 5 block of each norm 0.99 theta_m and of 1.01 theta_9 (cf4-2's two exponentials of A/2 on a
!<  constant A), a general one and a skew-symmetric one, against a Taylor series of exp(A) in QP (R8P where the compiler
!<  has no quad kind): within 64 eps(R_P) relative, the skew one's norm within 16 eps.
!<+ **The block classes and sizes** (#12 2.2, 2.4). The kernel's work arrays are sized to 4, 8 or 16 by the block's
!<  size, and the OpenACC device build has a kernel per exact size 2 .. 5: a general and a skew-symmetric block of each
!<  size 2 .. 9 and 16, ||A||_1 = 3 (degree 9, one squaring of each A/2), against the QP Taylor series: within 1e3
!<  eps(R_P) relative, the skew one's norm within 64 eps.
!<+ **A commuting A(t).** A rotation at the rate 1 + t^2: each scheme's step is the rotation by its Gauss quadrature
!<  of the angle, within 64 eps, with the dense action and with the caller's (MAGNUS_CALLER: K nodes, then J actions,
!<  in order, the caller rotating by h sum_k a_jk w(t_k)).
!<+ **The box.** Three components, the box on the last two (ncomp = 2) and on the interior cells: the first
!<  component and the ghost cells untouched; the components last (LAYOUT_V_LAST) give the same step within 4 eps.
!<+ **The requests.** The dense action: K MAGNUS_NODE (node() = 1 .. K), then MAGNUS_DONE.
!<+ **The Krylov action** (R8P). u_t = -c(t) u_x, periodic, 64 cells, GIDEON's centred difference (skew-symmetric),
!<  c(t) = 1 + sin(2 pi t) / 2, the Gaussian exp(-100 (x - 1/2)^2), cf4-2, 100 steps of 0.01: with the skew structure
!<  imposed and without, and with m = 8 (sub-steps), 16 cells and the norm within 1e-10 of notes/magnus-reference.py
!<  (the same scheme with the dense 64 x 64 exponentials, 30 digits); with the skew structure, the norm within 1e-12
!<  of its start; the reductions are one per Krylov iteration, one per reorthogonalisation and one per step (the
!<  norm), counted.
use penf, only : I4P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures, QP
use gideon, only : gideon_fd_d1_c2
implicit none
real(R_P), parameter :: EPS = epsilon(1._R_P)

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call catalogue
call exponentials
call degrees
call classes
call commuting
call the_box
#if !defined _R_P_IS_R4P
call krylov
#endif
if (failures > 0) error stop 'selah_test_magnus: failed'
print '(A)', 'selah_test_magnus: ok'

contains
   subroutine catalogue
   !< Gauss nodes, the weights' sums.
   type(magnus_scheme) :: ms
   real(R_P)           :: c(4), w(4), r30
   integer(I4P)        :: s
   logical             :: ok

   r30 = sqrt(30._R_P)
   do s=1, size(MAGNUS_SCHEMES)
      ms = magnus(trim(MAGNUS_SCHEMES(s)))
      select case(ms%k)
      case(2)
         c(1:2) = [0.5_R_P - sqrt(3._R_P) / 6._R_P, 0.5_R_P + sqrt(3._R_P) / 6._R_P] ; w(1:2) = 0.5_R_P
      case(3)
         c(1:3) = [0.5_R_P - sqrt(0.15_R_P), 0.5_R_P, 0.5_R_P + sqrt(0.15_R_P)]
         w(1:3) = [5._R_P / 18._R_P, 4._R_P / 9._R_P, 5._R_P / 18._R_P]
      case(4)
         c(1:4) = 0.5_R_P + [-sqrt((3._R_P + 2._R_P * sqrt(1.2_R_P)) / 28._R_P), &
                              -sqrt((3._R_P - 2._R_P * sqrt(1.2_R_P)) / 28._R_P), &
                               sqrt((3._R_P - 2._R_P * sqrt(1.2_R_P)) / 28._R_P), &
                               sqrt((3._R_P + 2._R_P * sqrt(1.2_R_P)) / 28._R_P)]
         w(1:4) = [(18._R_P - r30) / 72._R_P, (18._R_P + r30) / 72._R_P, (18._R_P + r30) / 72._R_P, &
                   (18._R_P - r30) / 72._R_P]
      endselect
      ok = all(abs(ms%c - c(1:ms%k)) <= 4._R_P * EPS) .and. all(abs(sum(ms%a, dim=1) - w(1:ms%k)) <= 4._R_P * EPS)
      ok = ok .and. size(ms%a, 1) == ms%j .and. abs(sum(ms%a) - 1._R_P) <= 4._R_P * EPS
      call check(ok, 'Magnus: '//trim(MAGNUS_SCHEMES(s))//', Gauss nodes, the weights sum to the Gauss weights')
   enddo
   endsubroutine catalogue

   subroutine exponentials
   !< One step of cf4-2 on constant blocks.
   integer(I4P), parameter :: NB = 16_I4P
   real(R_P)               :: y(2), b(NB,NB), yb(NB), yr(NB), th
   integer(I4P)            :: i, j

   do i=1, 2
      th = merge(0.3_R_P, 40._R_P, i == 1)
      y = one_step(2_I4P, reshape([0._R_P, th, -th, 0._R_P], [2, 2]), [1._R_P, 0._R_P])
      call check(norm2(y - [cos(th), sin(th)]) <= merge(64._R_P, 2000._R_P, i == 1) * EPS .and. &
                 abs(norm2(y) - 1._R_P) <= 16._R_P * EPS, 'Magnus: the dense exponential of a rotation')
   enddo
   y = one_step(2_I4P, reshape([-1._R_P, 0._R_P, 3._R_P, -2._R_P], [2, 2]), [0._R_P, 1._R_P])
   call check(norm2(y - [3._R_P * (exp(-1._R_P) - exp(-2._R_P)), exp(-2._R_P)]) <= 64._R_P * EPS, &
              'Magnus: the dense exponential of a non-normal block')
   b = 0._R_P
   do j=1, NB
      do i=1, j - 1
         b(i,j) = sin(real(3 * i + 7 * j, R_P)) ; b(j,i) = -b(i,j)
      enddo
   enddo
   yb = [(cos(real(i, R_P)), i=1, NB)] ; yb = yb / norm2(yb)
   yr = matmul(taylor_exp(b), yb)
   y(1) = norm2(one_step(NB, b, yb) - yr) ; y(2) = abs(norm2(one_step(NB, b, yb)) - 1._R_P)
   call check(y(1) <= 1.e3_R_P * EPS .and. y(2) <= 64._R_P * EPS, &
              'Magnus: the dense exponential of a 16 x 16 skew-symmetric block')
   endsubroutine exponentials

   function one_step(n, a, y0) result(y)
   !< One cf4-2 step of h = 1 with the constant block a, one cell.
   integer(I4P), intent(in) :: n          !< Block size.
   real(R_P),    intent(in) :: a(n,n)     !< Block.
   real(R_P),    intent(in) :: y0(n)      !< Initial state.
   real(R_P)                :: y(n)       !< y after the step.
   type(magnus_stepper)     :: mg
   type(box)                :: bx
   real(R_P), pointer       :: q(:,:,:,:,:), blk(:,:,:,:,:,:)
   real(R_P)                :: hq(n,1,1,1,1), hb(n,1,1,1,1,n)
   integer(I4P)             :: ierr, k

   bx%lb = 1_I4P ; bx%lo = 1_I4P ; bx%hi = [n, 1_I4P, 1_I4P, 1_I4P, 1_I4P]
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   hq(:,1,1,1,1) = y0 ; call dev_memcpy_to_device(dst=q, src=hq)
   hb(:,1,1,1,1,:) = a
   call mg%initialize('cf4-2', bx%lb, bx%hi, MAGNUS_DENSE, ncomp=n)
   call mg%begin_step(bx, 1._R_P, q)
   k = 0_I4P
   do while (mg%request() /= MAGNUS_DONE)
      k = k + 1_I4P
      if (mg%request() /= MAGNUS_NODE .or. mg%node() /= k) call check(.false., 'Magnus: the dense requests in order')
      blk => mg%block_register() ; call dev_memcpy_to_device(dst=blk, src=hb)
      call mg%advance(bx)
   enddo
   if (k /= mg%nodes()) call check(.false., 'Magnus: K node requests')
   call dev_memcpy_from_device(dst=hq, src=q) ; y = hq(:,1,1,1,1)
   call mg%destroy ; call dev_free(q)
   endfunction one_step

   subroutine degrees
   !< One step of cf4-2 on 5 x 5 constant blocks with ||A/2||_1 just below each theta_m and just above theta_9.
   integer(I4P), parameter :: N5 = 5_I4P
   real(R_P),    parameter :: TH8(4) = [1.495585217958292e-2_R_P, 2.539398330063230e-1_R_P, &
                                        9.504178996162932e-1_R_P, 2.097847961257068_R_P] ! Higham's theta_3,5,7,9, R8P
   real(R_P),    parameter :: TH4(4) = [4.258730034898e-1_R_P, 1.880152698534_R_P, 3.925724846433_R_P, &
                                        6.249156334514_R_P]                               ! and R4P
   real(R_P)               :: th(4)  ! not merge(TH8, TH4, ...) in the parameter: nvfortran 26.9's fort1 crashes on it
   real(R_P)               :: g(N5,N5), k(N5,N5), a(N5,N5), y0(N5), y(N5), yr(N5), target
   integer(I4P)            :: i, j, m, kind
   character(64)           :: tag

   do j=1, N5
      do i=1, N5
         g(i,j) = sin(real(2 * i + 5 * j, R_P))                ! a general block
         k(i,j) = merge(0._R_P, sin(real(3 * min(i, j) + 7 * max(i, j), R_P)), i == j)
         if (i > j) k(i,j) = -k(i,j)                           ! a skew-symmetric one
      enddo
   enddo
   th = TH8
   if (R_P /= R8P) th = TH4
   y0 = [(cos(real(i, R_P)), i=1, N5)] ; y0 = y0 / norm2(y0)
   do kind=1, 2
      do m=1, 5
         target = merge(0.99_R_P * th(min(m, 4_I4P)), 1.01_R_P * th(4), m <= 4)
         if (kind == 1) then
            a = g
         else
            a = k
         endif
         a = 2._R_P * target * a / maxval(sum(abs(a), dim=1))  ! ||A/2||_1 = target
         y = one_step(N5, a, y0)
         yr = real(matmul(taylor_exp_qp(real(a, QP)), real(y0, QP)), R_P)
         write(tag, '(A,F9.5)') merge('general', 'skew   ', kind == 1)//' block, ||A/2||_1 =', target
         call check(norm2(y - yr) <= 64._R_P * epsilon(1._R_P) * norm2(yr), 'Magnus: degree selection, '//trim(tag)// &
                    ', exp within 64 eps')
         if (kind == 2) call check(abs(norm2(y) - 1._R_P) <= 16._R_P * epsilon(1._R_P), &
                                   'Magnus: degree selection, '//trim(tag)//', the norm within 16 eps')
      enddo
   enddo
   endsubroutine degrees

   subroutine classes
   !< One step of cf4-2 on constant blocks of the sizes at the classes' bounds.
   integer(I4P), parameter :: SIZES(9) = [2_I4P, 3_I4P, 4_I4P, 5_I4P, 6_I4P, 7_I4P, 8_I4P, 9_I4P, 16_I4P]
   real(R_P), allocatable  :: a(:,:), y0(:), y(:), yr(:)
   integer(I4P)            :: c, n, i, j, kind
   character(64)           :: tag

   do c=1, size(SIZES)
      n = SIZES(c)
      allocate(a(n,n), y0(n), y(n), yr(n))
      y0 = [(cos(real(i, R_P)), i=1, n)] ; y0 = y0 / norm2(y0)
      do kind=1, 2
         do j=1, n
            do i=1, n
               if (kind == 1) then
                  a(i,j) = sin(real(2 * i + 5 * j, R_P))
               else
                  a(i,j) = merge(0._R_P, sin(real(3 * min(i, j) + 7 * max(i, j), R_P)), i == j)
                  if (i > j) a(i,j) = -a(i,j)
               endif
            enddo
         enddo
         a = 3._R_P * a / maxval(sum(abs(a), dim=1))
         y = one_step(n, a, y0)
         yr = real(matmul(taylor_exp_qp(real(a, QP)), real(y0, QP)), R_P)
         write(tag, '(A,I0,A,I0)') merge('general', 'skew   ', kind == 1)//' block ', n, ' x ', n
         call check(norm2(y - yr) <= 1.e3_R_P * epsilon(1._R_P) * norm2(yr), 'Magnus: block class, '//trim(tag)// &
                    ', exp within 1e3 eps')
         if (kind == 2) call check(abs(norm2(y) - 1._R_P) <= 64._R_P * epsilon(1._R_P), &
                                   'Magnus: block class, '//trim(tag)//', the norm within 64 eps')
      enddo
      deallocate(a, y0, y, yr)
   enddo
   endsubroutine classes

   function taylor_exp_qp(b) result(e)
   !< exp(b) in QP by a Taylor series of 40 terms on b / 2^s (||b / 2^s||_1 <= 1/2), squared s times.
   real(QP), intent(in) :: b(:,:)                       !< Matrix.
   real(QP)             :: e(size(b, 1),size(b, 1))     !< exp(b).
   real(QP)             :: x(size(b, 1),size(b, 1)), t(size(b, 1),size(b, 1))
   integer(I4P)         :: s, m, i

   s = 0_I4P ; x = b
   do while (maxval(sum(abs(x), dim=1)) > 0.5_QP)
      x = 0.5_QP * x ; s = s + 1_I4P
   enddo
   e = 0._QP ; t = 0._QP
   do i=1, size(b, 1)
      e(i,i) = 1._QP ; t(i,i) = 1._QP
   enddo
   do m=1, 40
      t = matmul(t, x) / m ; e = e + t
   enddo
   do m=1, s
      e = matmul(e, e)
   enddo
   endfunction taylor_exp_qp

   function taylor_exp(b) result(e)
   !< exp(b) by a Taylor series of 30 terms on b / 2^s (||b / 2^s||_1 <= 1/2), squared s times.
   real(R_P), intent(in) :: b(:,:)                      !< Matrix.
   real(R_P)             :: e(size(b, 1),size(b, 1))    !< exp(b).
   real(R_P)             :: x(size(b, 1),size(b, 1)), t(size(b, 1),size(b, 1))
   integer(I4P)          :: s, m, i

   s = 0_I4P ; x = b
   do while (maxval(sum(abs(x), dim=1)) > 0.5_R_P)
      x = 0.5_R_P * x ; s = s + 1_I4P
   enddo
   e = 0._R_P ; t = 0._R_P
   do i=1, size(b, 1)
      e(i,i) = 1._R_P ; t(i,i) = 1._R_P
   enddo
   do m=1, 30
      t = matmul(t, x) / m ; e = e + t
   enddo
   do m=1, s
      e = matmul(e, e)
   enddo
   endfunction taylor_exp

   subroutine commuting
   !< A rotation at the rate 1 + t^2: the Gauss quadrature of the angle, dense and by the caller.
   real(R_P), parameter :: T0 = 0.4_R_P, H = 0.7_R_P
   real(R_P)            :: th, w, y1(2), y2(2)
   integer(I4P)         :: s, k
   type(magnus_scheme)  :: ms

   do s=1, size(MAGNUS_SCHEMES)
      ms = magnus(trim(MAGNUS_SCHEMES(s)))
      th = 0._R_P
      do k=1, ms%k
         w = sum(ms%a(:,k)) ; th = th + H * w * rate(T0 + ms%c(k) * H)
      enddo
      y1 = rotation_step(trim(MAGNUS_SCHEMES(s)), MAGNUS_DENSE, T0, H)
      y2 = rotation_step(trim(MAGNUS_SCHEMES(s)), MAGNUS_CALLER, T0, H)
      call check(norm2(y1 - [cos(th), sin(th)]) <= 64._R_P * EPS .and. norm2(y2 - [cos(th), sin(th)]) <= 64._R_P * EPS, &
                 'Magnus: '//trim(MAGNUS_SCHEMES(s))//' on a commuting A, dense and by the caller')
   enddo
   endsubroutine commuting

   pure function rate(t) result(w)
   real(R_P), intent(in) :: t !< Time.
   real(R_P)             :: w !< Rate.

   w = 1._R_P + t * t
   endfunction rate

   function rotation_step(scheme, action, t0, h) result(y)
   !< One step of the rotation at the rate 1 + t^2 from (1, 0), with the dense or the caller's action.
   character(*), intent(in) :: scheme !< Scheme.
   integer(I4P), intent(in) :: action !< MAGNUS_DENSE or MAGNUS_CALLER.
   real(R_P),    intent(in) :: t0, h  !< Time, step.
   real(R_P)                :: y(2)   !< State after the step.
   type(magnus_stepper)     :: mg
   type(box)                :: bx
   real(R_P), pointer       :: q(:,:,:,:,:), blk(:,:,:,:,:,:)
   real(R_P)                :: hq(2,1,1,1,1), hb(2,1,1,1,1,2), w, th, yy(2)
   integer(I4P)             :: ierr, k, nodes_seen, actions_seen

   bx%lb = 1_I4P ; bx%lo = 1_I4P ; bx%hi = [2_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P]
   call dev_alloc(fptr_dev=q, ubounds=bx%hi, lbounds=bx%lb, ierr=ierr)
   hq(:,1,1,1,1) = [1._R_P, 0._R_P] ; call dev_memcpy_to_device(dst=q, src=hq)
   if (action == MAGNUS_DENSE) then
      call mg%initialize(scheme, bx%lb, bx%hi, action, ncomp=2_I4P)
   else
      call mg%initialize(scheme, bx%lb, bx%hi, action)
   endif
   call mg%begin_step(bx, h, q)
   nodes_seen = 0_I4P ; actions_seen = 0_I4P
   do while (mg%request() /= MAGNUS_DONE)
      select case(mg%request())
      case(MAGNUS_NODE)
         nodes_seen = nodes_seen + 1_I4P
         if (action == MAGNUS_DENSE) then
            w = rate(t0 + mg%node_time(mg%node()) * h)
            hb = 0._R_P ; hb(1,1,1,1,1,2) = -w ; hb(2,1,1,1,1,1) = w
            blk => mg%block_register() ; call dev_memcpy_to_device(dst=blk, src=hb)
         endif
      case(MAGNUS_ACTION)                      ! the caller's exponential: a rotation by h sum_k a_jk w(t_k)
         actions_seen = actions_seen + 1_I4P
         if (mg%exponential() /= actions_seen) call check(.false., 'Magnus: the actions in order')
         th = 0._R_P
         do k=1, mg%nodes()
            th = th + h * mg%weight(mg%exponential(), k) * rate(t0 + mg%node_time(k) * h)
         enddo
         call dev_memcpy_from_device(dst=hq, src=q) ; yy = hq(:,1,1,1,1)
         hq(:,1,1,1,1) = [cos(th) * yy(1) - sin(th) * yy(2), sin(th) * yy(1) + cos(th) * yy(2)]
         call dev_memcpy_to_device(dst=q, src=hq)
      endselect
      call mg%advance(bx)
   enddo
   if (nodes_seen /= mg%nodes() .or. (action == MAGNUS_CALLER .and. actions_seen /= mg%exponentials())) &
      call check(.false., 'Magnus: K nodes, then J actions')
   call dev_memcpy_from_device(dst=hq, src=q) ; y = hq(:,1,1,1,1)
   call mg%destroy ; call dev_free(q)
   endfunction rotation_step

   subroutine the_box
   !< The box on components 2..3 and the interior cells; the two layouts.
   integer(I4P), parameter :: NI = 4_I4P
   real(R_P), pointer      :: q(:,:,:,:,:), ql(:,:,:,:,:), blk(:,:,:,:,:,:)
   real(R_P)               :: h0(3,0:NI+1,1,1,1), h1(3,0:NI+1,1,1,1), hl0(1,0:NI+1,1,1,3), hl1(1,0:NI+1,1,1,3)
   real(R_P)               :: hb(3,0:NI+1,1,1,1,2), hbl(1,0:NI+1,1,1,3,2)
   type(magnus_stepper)    :: mg
   type(box)               :: bx, bl
   integer(I4P)            :: ierr, i, v
   logical                 :: ok

   ! components first: q(v, i), v = 1..3, i = 0..NI+1 (ghosts 0 and NI+1); the box: v = 2..3, i = 1..NI
   bx%lb = [1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P] ; bx%lo = [2_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P]
   bx%hi = [3_I4P, NI, 1_I4P, 1_I4P, 1_I4P]
   call dev_alloc(fptr_dev=q, ubounds=[3_I4P, NI + 1_I4P, 1_I4P, 1_I4P, 1_I4P], lbounds=bx%lb, ierr=ierr)
   do i=0, NI + 1
      h0(:,i,1,1,1) = [10._R_P + i, cos(real(i, R_P)), sin(real(i, R_P))]
   enddo
   call dev_memcpy_to_device(dst=q, src=h0)
   call mg%initialize('cf4-4', bx%lb, [3_I4P, NI + 1_I4P, 1_I4P, 1_I4P, 1_I4P], MAGNUS_DENSE, ncomp=2_I4P)
   call mg%begin_step(bx, 0.9_R_P, q)
   do while (mg%request() /= MAGNUS_DONE)
      hb = 0._R_P
      do i=0, NI + 1                          ! a rotation at the rate (1 + i) (2 + node time), in the block's (v, w)
         hb(2,i,1,1,1,2) = -(1._R_P + i) * (2._R_P + mg%node_time(mg%node()))
         hb(3,i,1,1,1,1) = (1._R_P + i) * (2._R_P + mg%node_time(mg%node()))
      enddo
      blk => mg%block_register() ; call dev_memcpy_to_device(dst=blk, src=hb)
      call mg%advance(bx)
   enddo
   call dev_memcpy_from_device(dst=h1, src=q)
   ok = all(h1(1,:,1,1,1) == h0(1,:,1,1,1)) .and. all(h1(:,0,1,1,1) == h0(:,0,1,1,1)) .and. &
        all(h1(:,NI+1,1,1,1) == h0(:,NI+1,1,1,1))
   do i=1, NI
      ok = ok .and. abs(norm2(h1(2:3,i,1,1,1)) - 1._R_P) <= 16._R_P * EPS .and. any(h1(2:3,i,1,1,1) /= h0(2:3,i,1,1,1))
   enddo
   call check(ok, 'Magnus: the box (a component range, the interior cells): the rest untouched, the norm kept')
   call mg%destroy

   ! components last: ql(1, i, 1, 1, v), the same step
   bl%layout = LAYOUT_V_LAST
   bl%lb = [1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P] ; bl%lo = [1_I4P, 1_I4P, 1_I4P, 1_I4P, 2_I4P]
   bl%hi = [1_I4P, NI, 1_I4P, 1_I4P, 3_I4P]
   call dev_alloc(fptr_dev=ql, ubounds=[1_I4P, NI + 1_I4P, 1_I4P, 1_I4P, 3_I4P], lbounds=bl%lb, ierr=ierr)
   do v=1, 3
      hl0(1,:,1,1,v) = h0(v,:,1,1,1)
   enddo
   call dev_memcpy_to_device(dst=ql, src=hl0)
   call mg%initialize('cf4-4', bl%lb, [1_I4P, NI + 1_I4P, 1_I4P, 1_I4P, 3_I4P], MAGNUS_DENSE, ncomp=2_I4P)
   call mg%begin_step(bl, 0.9_R_P, ql)
   do while (mg%request() /= MAGNUS_DONE)
      hbl = 0._R_P
      do i=0, NI + 1
         hbl(1,i,1,1,2,2) = -(1._R_P + i) * (2._R_P + mg%node_time(mg%node()))
         hbl(1,i,1,1,3,1) = (1._R_P + i) * (2._R_P + mg%node_time(mg%node()))
      enddo
      blk => mg%block_register() ; call dev_memcpy_to_device(dst=blk, src=hbl)
      call mg%advance(bl)
   enddo
   call dev_memcpy_from_device(dst=hl1, src=ql)
   ok = .true.
   do v=1, 3
      ok = ok .and. all(abs(hl1(1,:,1,1,v) - h1(v,:,1,1,1)) <= 4._R_P * EPS)
   enddo
   call check(ok, 'Magnus: the components last give the same step within 4 eps')
   call mg%destroy ; call dev_free(q) ; call dev_free(ql)
   endsubroutine the_box
   subroutine krylov
   !< The Krylov action on a 1-D advection against the dense reference.
   integer(I4P), parameter :: NX = 64_I4P, NSTEP = 100_I4P
   real(R_P),    parameter :: H = 0.01_R_P, DX = 1._R_P / NX
   real(R_P),    parameter :: REF(16) = [-0.000024218720691517291526_R_P, 0.00021042541197048056008_R_P, &
      -0.0010128292597507162264_R_P, 0.003933993543183714526_R_P, -0.0093847399414129772326_R_P, &
      -0.029919367241788737567_R_P, 0.32913739202189844366_R_P, 0.87501228268100087725_R_P, &
      0.9077923396285345988_R_P, 0.51888804100186628724_R_P, 0.18670105341660952695_R_P, &
      0.045555906196860032009_R_P, 0.007916746767892699471_R_P, 0.0010149563096848629987_R_P, &
      0.00010157001996234345411_R_P, 0.0000026096618697459209187_R_P] !< notes/magnus-reference.py: cells 1, 5, .. 61.
   real(R_P),    parameter :: REF_NORM = 2.8321741611029505344_R_P
   type(magnus_stepper)    :: mg
   type(box)               :: bx
   real(R_P), pointer      :: q(:,:,:,:,:), x(:,:,:,:,:), y(:,:,:,:,:)
   real(R_P)               :: hq(1,0:NX+1,1,1,1), hy(1,0:NX+1,1,1,1), t, w, d, n0, err, drift
   integer(I4P)            :: ierr, i, k, n, s, iters, reductions, reorth, sub
   logical                 :: skew

   bx%lb = [1_I4P, 0_I4P, 1_I4P, 1_I4P, 1_I4P] ; bx%lo = 1_I4P ; bx%hi = [1_I4P, NX, 1_I4P, 1_I4P, 1_I4P]
   call dev_alloc(fptr_dev=q, ubounds=[1_I4P, NX + 1_I4P, 1_I4P, 1_I4P, 1_I4P], lbounds=bx%lb, ierr=ierr)
   do s=1, 3
      skew = s /= 2                            ! 1: skew, m = 16; 2: not skew; 3: skew, m = 8 (sub-steps)
      do i=0, NX + 1
         hq(1,i,1,1,1) = exp(-100._R_P * ((i - 0.5_R_P) * DX - 0.5_R_P)**2)
      enddo
      call dev_memcpy_to_device(dst=q, src=hq)
      n0 = norm2(hq(1,1:NX,1,1,1)) ; drift = 0._R_P
      call mg%initialize('cf4-2', bx%lb, [1_I4P, NX + 1_I4P, 1_I4P, 1_I4P, 1_I4P], MAGNUS_KRYLOV, skew=skew, &
                         m=merge(8_I4P, MAGNUS_MAX_KRYLOV, s == 3))
      iters = 0_I4P ; reductions = 0_I4P ; reorth = 0_I4P ; sub = 0_I4P
      do n=0, NSTEP - 1
         t = n * H
         call mg%begin_step(bx, H, q)
         do while (mg%request() /= MAGNUS_DONE)
            select case(mg%request())
            case(MAGNUS_APPLY)                 ! out = -(sum_k a_jk c(t_k)) D in, the ghosts periodic
               w = 0._R_P
               do k=1, mg%nodes()
                  w = w + mg%weight(mg%exponential(), k) * speed(t + mg%node_time(k) * H)
               enddo
               x => mg%apply_in() ; y => mg%apply_out()
               call dev_memcpy_from_device(dst=hy, src=x)
               hy(1,0,1,1,1) = hy(1,NX,1,1,1) ; hy(1,NX+1,1,1,1) = hy(1,1,1,1,1)
               do i=1, NX
                  call gideon_fd_d1_c2(hy(1,i-1:i+1,1,1,1), DX, d)
                  hq(1,i,1,1,1) = -w * d
               enddo
               call dev_memcpy_to_device(dst=y, src=hq)
            case(MAGNUS_REDUCE)                ! one box on one rank: nothing to sum
            endselect
            call mg%advance(bx)
         enddo
         iters = iters + mg%krylov ; reductions = reductions + mg%reductions
         reorth = reorth + mg%reorthogonalisations ; sub = sub + mg%substeps
         call dev_memcpy_from_device(dst=hq, src=q)
         drift = max(drift, abs(norm2(hq(1,1:NX,1,1,1)) - n0) / n0)
      enddo
      err = max(maxval(abs(hq(1,1:NX:4,1,1,1) - REF)), abs(norm2(hq(1,1:NX,1,1,1)) - REF_NORM))
      print '(A,L2,A,I3,A,ES10.2,A,ES10.2,A,F6.2,A,I6,A,I4,A,I4)', '        Krylov, skew', skew, ', m', mg%m, &
            ': error', err, &
            ', norm drift', drift, ', iterations per exponential', real(iters, R_P) / (2 * NSTEP), &
            ', reductions', reductions, ', reorthogonalisations', reorth, ', sub-steps', sub
      call check(err <= 1.e-10_R_P, 'Magnus: the Krylov action within 1e-10 of the dense reference')
      if (skew) call check(drift <= 1.e-12_R_P, 'Magnus: the Krylov action (skew) keeps the norm within 1e-12')
      if (s == 3) call check(sub > 2 * NSTEP, 'Magnus: the Krylov action at m = 8 takes sub-steps')
      call check(reductions == iters + reorth + NSTEP, &
                 'Magnus: one reduction per Krylov iteration, per reorthogonalisation and per step')
      call mg%destroy
   enddo
   call dev_free(q)
   endsubroutine krylov

   pure function speed(t) result(c)
   real(R_P), intent(in) :: t !< Time.
   real(R_P)             :: c !< Speed.

   c = 1._R_P + 0.5_R_P * sin(2._R_P * acos(-1._R_P) * t)
   endfunction speed
endprogram selah_test_magnus
