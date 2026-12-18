!< SELAH benchmark: newton_solver's block update at every block width, both layouts.

#include "fundal.H"

program selah_bench_newton
!< SELAH benchmark: newton_solver's block update at every block width, both layouts.
!<
!< One `newton_solver%update` (NEWTON_BLOCK) per launch: per cell the m x m matrix I - gam J is formed from the
!< cell's block, eliminated with partial pivoting and the correction applied to y (the kernels of
!< selah_kernel_newton_block.INC: exact widths and the class 16). Per width m (1 to 16) and layout
!< (LAYOUT_V_LAST, LAYOUT_V_FIRST): a field of NB x NI cells (no ghosts), NI chosen so that the fields E, R, Y and the
!< m columns of J take about BUDGET bytes at every width; E = 1, R = 1/2, Y = 1 and a block J that is diagonally
!< dominant with every off-diagonal entry nonzero (the elimination pivots on the diagonal, the same operations as any
!< block). Timed: WARM unreported updates, then TRIALS trials of LAUNCHES updates each (`!$acc wait` before each clock),
!< the median per update. The bandwidth counts what a cell moves, 8 m (m + 4) bytes: E, R, Y and the m columns read,
!< Y written.
!<
!< A second table times `newton_firk_update` (the fully implicit schemes' per-cell solve, SELAH's selah_kernel_newton_firk.INC)
!< for 2, 3 and 4 stages (gauss-2, radau-iia-3, radau-iia-4: one complex block, a real and a complex one, two complex
!< ones per cell) at widths 1 to 14 and 16, both layouts: Z, R, Y of s registers each and J's m columns about BUDGET
!< bytes, Z = 0, R = 1/2, Y = 1 and the same J, dt = 1/4; the bandwidth counts 8 m (4 s + m) bytes per cell (Z, R, Y
!< and the m columns read, Z written).
!<
!< Usage: selah_bench_newton [SHRINK]   (default 1: the budget divided by SHRINK, a smoke test on the host)
use fundal, only : dev_alloc, dev_free
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use penf, only : I4P, I8P, R8P
use selah
implicit none
integer(I4P), parameter :: NW = 16, NB = 256, WARM = 3, TRIALS = 7, LAUNCHES = 20
integer(I4P), parameter :: WIDTHS(NW) = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16]
real(R8P),    parameter :: BUDGET = 2.e9_R8P, GAM = 0.25_R8P
integer(I4P), parameter :: NF = 15, NS = 3
integer(I4P), parameter :: FWIDTHS(NF) = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16]
character(SCHEME_NAME_LEN), parameter :: FSCHEMES(NS) = [character(SCHEME_NAME_LEN) :: 'gauss-2', 'radau-iia-3', &
                                                         'radau-iia-4']
integer(I4P)            :: shrink, i, lay, k
character(16)           :: arg

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
shrink = 1
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg) ; read(arg, *) shrink
endif
print '(A)', '| width | layout | cells | time [ms] | GB/s |'
print '(A)', '|---|---|---|---|---|'
do lay=1, 2
   do i=1, NW
      call width(WIDTHS(i), merge(LAYOUT_V_LAST, LAYOUT_V_FIRST, lay == 1))
   enddo
enddo
print '(A)', ''
print '(A)', '| scheme | stages | width | layout | cells | time [ms] | GB/s |'
print '(A)', '|---|---|---|---|---|---|---|'
do k=1, NS
   do lay=1, 2
      do i=1, NF
         call firk_width(trim(FSCHEMES(k)), FWIDTHS(i), merge(LAYOUT_V_LAST, LAYOUT_V_FIRST, lay == 1))
      enddo
   enddo
enddo

contains
   subroutine width(m, layout)
   !< The block update of width m in one layout: its median time per update and bandwidth.
   integer(I4P), intent(in) :: m, layout
   type(newton_solver)      :: nw
   type(box)                :: bx
   real(R8P), pointer       :: y(:,:,:,:,:)=>null(), e(:,:,:,:,:)=>null(), r(:,:,:,:,:)=>null()
   real(R8P), pointer       :: jac(:,:,:,:,:,:)=>null()
   real(R8P)                :: tt(TRIALS), dmax, ms, cells
   integer(I8P)             :: c0, c1, rate
   integer(I4P)             :: ni, ierr, k, l
   logical                  :: last

   last = layout == LAYOUT_V_LAST
   ni = max(1_I4P, int(BUDGET / shrink / (8._R8P * m * (m + 3) * NB), I4P))
   bx = box_interior(layout, m, ni, 1_I4P, 1_I4P, 0_I4P, NB)
   call dev_alloc(fptr_dev=y, ubounds=bx%hi, lbounds=bx%lo, ierr=ierr)
   call dev_alloc(fptr_dev=e, ubounds=bx%hi, lbounds=bx%lo, ierr=ierr)
   call dev_alloc(fptr_dev=r, ubounds=bx%hi, lbounds=bx%lo, ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[bx%hi, m], lbounds=[bx%lo, 1_I4P], ierr=ierr)
   if (.not. (associated(y) .and. associated(e) .and. associated(r) .and. associated(jac))) &
      error stop 'selah_bench_newton: device allocation failed'
   call fill(y, e, r, jac, m, last)
   call nw%initialize(NEWTON_BLOCK)
   do k=1, WARM
      dmax = nw%update(bx, GAM, e, r, y, jac=jac)
   enddo
   do l=1, TRIALS
      !$acc wait
      call system_clock(c0, rate)
      do k=1, LAUNCHES
         dmax = nw%update(bx, GAM, e, r, y, jac=jac)
      enddo
      !$acc wait
      call system_clock(c1)
      tt(l) = real(c1 - c0, R8P) / real(rate, R8P) * 1.e3_R8P / LAUNCHES
   enddo
   ms = median(tt)
   cells = real(ni, R8P) * NB
   print '(A,I0,A,A,A,I0,A,F9.3,A,F7.1,A)', '| ', m, ' | ', merge('V_LAST ', 'V_FIRST', last), ' | ', ni * NB, ' | ', &
         ms, ' | ', 8._R8P * m * (m + 4) * cells / (ms * 1.e-3_R8P) / 1.e9_R8P, ' |'
   call dev_free(y) ; call dev_free(e) ; call dev_free(r) ; call dev_free(jac)
   endsubroutine width

   subroutine firk_width(scheme, m, layout)
   !< newton_firk_update of width m in one layout for a scheme: its median time per update and bandwidth.
   character(*), intent(in) :: scheme
   integer(I4P), intent(in) :: m, layout
   type(box)                :: bx
   type(butcher_tableau)    :: bt
   real(R8P), pointer       :: z(:,:,:,:,:,:)=>null(), r(:,:,:,:,:,:)=>null(), y(:,:,:,:,:,:)=>null()
   real(R8P), pointer       :: jac(:,:,:,:,:,:)=>null()
   real(R8P)                :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES), ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES), gam
   real(R8P)                :: alp(FIRK_MAX_STAGES/2), bet(FIRK_MAX_STAGES/2)
   real(R8P)                :: tt(TRIALS), dmax, ms, cells
   integer(I8P)             :: c0, c1, rate
   integer(I4P)             :: ni, ierr, k, l, s
   logical                  :: last, ok

   bt = butcher(scheme)
   s = bt%stages
   call firk_transformation(scheme, t, ti, gam, alp, bet, ok)
   if (.not. ok) error stop 'selah_bench_newton: no transformation for the scheme'
   last = layout == LAYOUT_V_LAST
   ni = max(1_I4P, int(BUDGET / shrink / (8._R8P * m * (3 * s + m) * NB), I4P))
   bx = box_interior(layout, m, ni, 1_I4P, 1_I4P, 0_I4P, NB)
   call dev_alloc(fptr_dev=z, ubounds=[bx%hi, s], lbounds=[bx%lo, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=r, ubounds=[bx%hi, s], lbounds=[bx%lo, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=y, ubounds=[bx%hi, s], lbounds=[bx%lo, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[bx%hi, m], lbounds=[bx%lo, 1_I4P], ierr=ierr)
   if (.not. (associated(z) .and. associated(r) .and. associated(y) .and. associated(jac))) &
      error stop 'selah_bench_newton: device allocation failed'
   do k=1, s
      call fill(y(:,:,:,:,:,k), z(:,:,:,:,:,k), r(:,:,:,:,:,k), jac, m, last)
   enddo
   call zero(z)
   do k=1, WARM
      dmax = newton_firk_update(bx, s, 0.25_R8P, t, ti, gam, alp, bet, z, r, y, jac)
   enddo
   do l=1, TRIALS
      !$acc wait
      call system_clock(c0, rate)
      do k=1, LAUNCHES
         dmax = newton_firk_update(bx, s, 0.25_R8P, t, ti, gam, alp, bet, z, r, y, jac)
      enddo
      !$acc wait
      call system_clock(c1)
      tt(l) = real(c1 - c0, R8P) / real(rate, R8P) * 1.e3_R8P / LAUNCHES
   enddo
   ms = median(tt)
   cells = real(ni, R8P) * NB
   print '(A,A,A,I0,A,I0,A,A,A,I0,A,F9.3,A,F7.1,A)', '| ', scheme, ' | ', s, ' | ', m, ' | ', &
         merge('V_LAST ', 'V_FIRST', last), ' | ', ni * NB, ' | ', ms, ' | ', &
         8._R8P * m * (4 * s + m) * cells / (ms * 1.e-3_R8P) / 1.e9_R8P, ' |'
   call dev_free(z) ; call dev_free(r) ; call dev_free(y) ; call dev_free(jac)
   endsubroutine firk_width

   subroutine zero(z)
   !< Z = 0.
   real(R8P), intent(inout) :: z(:,:,:,:,:,:)
   integer(I4P)             :: i1, i2, i3, i4, i5, i6

   !$acc parallel loop collapse(6) DEVICEVAR(z)
   do i6=1, size(z, 6)
      do i5=1, size(z, 5)
         do i4=1, size(z, 4)
            do i3=1, size(z, 3)
               do i2=1, size(z, 2)
                  do i1=1, size(z, 1)
                     z(i1,i2,i3,i4,i5,i6) = 0._R8P
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine zero

   subroutine fill(y, e, r, jac, m, last)
   !< E = 1, R = 1/2, Y = 1; J(v,w) = -2 m on the diagonal, 1/(1 + |v - w|) off it: I - gam J diagonally dominant.
   real(R8P),    intent(inout) :: y(:,:,:,:,:), e(:,:,:,:,:), r(:,:,:,:,:), jac(:,:,:,:,:,:)
   integer(I4P), intent(in)    :: m
   logical,      intent(in)    :: last
   integer(I4P)                :: i1, i2, i3, i4, i5, w, v

   !$acc parallel loop collapse(5) DEVICEVAR(y, e, r)
   do i5=1, size(y, 5)
      do i4=1, size(y, 4)
         do i3=1, size(y, 3)
            do i2=1, size(y, 2)
               do i1=1, size(y, 1)
                  y(i1,i2,i3,i4,i5) = 1._R8P ; e(i1,i2,i3,i4,i5) = 1._R8P ; r(i1,i2,i3,i4,i5) = 0.5_R8P
               enddo
            enddo
         enddo
      enddo
   enddo
   !$acc parallel loop collapse(6) DEVICEVAR(jac) private(v)
   do w=1, m
      do i5=1, size(jac, 5)
         do i4=1, size(jac, 4)
            do i3=1, size(jac, 3)
               do i2=1, size(jac, 2)
                  do i1=1, size(jac, 1)
                     v = merge(i5, i1, last)
                     if (v == w) then
                        jac(i1,i2,i3,i4,i5,w) = -2._R8P * m
                     else
                        jac(i1,i2,i3,i4,i5,w) = 1._R8P / (1._R8P + abs(v - w))
                     endif
                  enddo
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine fill

   real(R8P) function median(a)
   !< The median of a few values (insertion sort of a copy).
   real(R8P), intent(in) :: a(:)
   real(R8P)             :: s(size(a)), x
   integer(I4P)          :: i, j
   s = a
   do i=2, size(s)
      x = s(i) ; j = i - 1
      do while (j >= 1)
         if (s(j) <= x) exit
         s(j+1) = s(j) ; j = j - 1
      enddo
      s(j+1) = x
   enddo
   median = merge(s((size(s) + 1) / 2), 0.5_R8P * (s(size(s) / 2) + s(size(s) / 2 + 1)), mod(size(s), 2) == 1)
   endfunction median
endprogram selah_bench_newton
