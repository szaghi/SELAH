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
!<+ **A commuting A(t).** A rotation at the rate 1 + t^2: each scheme's step is the rotation by its Gauss quadrature
!<  of the angle, within 64 eps, with the dense action and with the caller's (MAGNUS_CALLER: K nodes, then J actions,
!<  in order, the caller rotating by h sum_k a_jk w(t_k)).
!<+ **The box.** Three components, the box on the last two (ncomp = 2) and on the interior cells: the first
!<  component and the ghost cells untouched; the components last (LAYOUT_V_LAST) give the same step within 4 eps.
!<+ **The requests.** The dense action: K MAGNUS_NODE (node() = 1 .. K), then MAGNUS_DONE.
use penf, only : I4P
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use selah
use selah_test_tools, only : check, failures
implicit none
real(R_P), parameter :: EPS = epsilon(1._R_P)

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
call catalogue
call exponentials
call commuting
call the_box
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
endprogram selah_test_magnus
