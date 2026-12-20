!< The per-cell Newton kernels' golden cases (v21), shared by selah_test_golden and selah_test_golden_device.
!<
!< The host program provides N (values per line), record(label, v), str(i) and the kinds; the fields go through FUNDAL's
!< dev_alloc and dev_memcpy (host memory in a host build, device memory in a device build): the cases run unchanged
!< wherever the kernels do. Every input is dyadic (exact in binary in R8P and R4P); the library's own constants (the
!< transformation of the fully implicit schemes) are part of what is pinned.
   subroutine newton_v21
   !< Every block width of the Newton block update and of newton_firk_update (s = 2, 3, 4), both layouts.
   character(SCHEME_NAME_LEN), parameter :: FIRKS(3) = [character(SCHEME_NAME_LEN) :: 'gauss-2', 'radau-iia-3', &
                                                        'radau-iia-4'] ! the kernels of 2, 3 and 4 stages
   integer(I4P),               parameter :: LAYOUTS(2) = [LAYOUT_V_FIRST, LAYOUT_V_LAST]
   character(5),               parameter :: LNAME(2) = ['first', 'last ']
   real(R_P), allocatable                :: z(:)
   integer(I4P)                          :: wd, l, s, p ! wd the width: n would be the host's N (32 values a line)

   do l=1, 2
      do wd=1, 16
         call record('newton block w'//trim(str(int(wd)))//' '//trim(LNAME(l)), newton_block_run(wd, LAYOUTS(l)))
      enddo
   enddo
   do s=1, size(FIRKS)
      do l=1, 2
         do wd=1, 16
            z = newton_firk_run(trim(FIRKS(s)), wd, LAYOUTS(l))
            do p=1, (size(z) + N - 1) / N ! 32 values a line
               call record('newton firk '//trim(FIRKS(s))//' w'//trim(str(int(wd)))//' '//trim(LNAME(l))//' '// &
                           trim(str(int(p))), z((p - 1) * N + 1:min(p * N, size(z))))
            enddo
         enddo
      enddo
   enddo
   endsubroutine newton_v21

   function newton_block_run(wd, layout) result(v)
   !< One NEWTON_BLOCK update of 2 cells of n components, gam = 1/2: y after it, cell by cell (2 n values). The (1,1)
   !< entry of I - gam J is exactly 0 (width > 1) and column 1 grows with the row, so the elimination must pivot.
   integer(I4P), intent(in) :: wd, layout
   real(R_P),    allocatable :: v(:)
   integer(I4P), parameter  :: NCL = 2_I4P
   real(R_P),    parameter  :: GAM = 0.5_R_P
   type(newton_solver)      :: nw
   type(box)                :: bx
   real(R_P), pointer       :: y(:,:,:,:,:)=>null(), e(:,:,:,:,:)=>null(), r(:,:,:,:,:)=>null()
   real(R_P), pointer       :: jac(:,:,:,:,:,:)=>null()
   real(R_P), allocatable   :: hy(:,:,:,:,:), he(:,:,:,:,:), hr(:,:,:,:,:), hj(:,:,:,:,:,:)
   real(R_P)                :: dmax
   integer(I4P)             :: c, i, w, ierr, ub(5)
   logical                  :: last

   last = layout == LAYOUT_V_LAST
   bx = box_interior(layout, wd, NCL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   ub = bx%hi
   allocate(hy(ub(1),ub(2),ub(3),ub(4),ub(5)), he(ub(1),ub(2),ub(3),ub(4),ub(5)), hr(ub(1),ub(2),ub(3),ub(4),ub(5)))
   allocate(hj(ub(1),ub(2),ub(3),ub(4),ub(5),wd))
   do c=1, NCL
      do i=1, wd
         call gput(hy, last, c, i, 1._R_P + i / 16._R_P + c / 64._R_P)
         call gput(he, last, c, i, 0.5_R_P - i / 32._R_P)
         call gput(hr, last, c, i, i / 8._R_P - 3._R_P * c / 16._R_P)
         do w=1, wd
            if (w == 1) then
               hj(gidx(last, 1, i),c,1,1,gidx(last, i, 1),w) = merge(-0.5_R_P * i, -0.5_R_P, wd > 1)
               if (i == 1 .and. wd > 1) hj(1,c,1,1,1,1) = 1._R_P / GAM
            else
               hj(gidx(last, 1, i),c,1,1,gidx(last, i, 1),w) = (i - w + modulo(i * w, 3)) / 16._R_P + c / 64._R_P
            endif
         enddo
      enddo
   enddo
   call dev_alloc(fptr_dev=y, ubounds=ub, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=e, ubounds=ub, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=r, ubounds=ub, lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[ub, wd], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=y, src=hy) ; call dev_memcpy_to_device(dst=e, src=he)
   call dev_memcpy_to_device(dst=r, src=hr) ; call dev_memcpy_to_device(dst=jac, src=hj)
   call nw%initialize(NEWTON_BLOCK)
   dmax = nw%update(bx, GAM, e, r, y, jac=jac)
   call dev_memcpy_from_device(dst=hy, src=y)
   allocate(v(NCL * wd))
   do c=1, NCL
      do i=1, wd
         v((c - 1) * wd + i) = gget(hy, last, c, i)
      enddo
   enddo
   call dev_free(y) ; call dev_free(e) ; call dev_free(r) ; call dev_free(jac)
   endfunction newton_block_run

   function newton_firk_run(scheme, wd, layout) result(v)
   !< One newton_firk_update of 2 cells of n components, dt = 1/2: Z after it, cell, stage, component (2 s n values).
   !< Column 1 of J grows with the row (the complex block pivots); with 3 stages J_11 = gam/dt, the real block's (1,1)
   !< entry exactly 0 (width > 1): it must pivot.
   character(*), intent(in)  :: scheme
   integer(I4P), intent(in)  :: wd, layout
   real(R_P),    allocatable :: v(:)
   integer(I4P), parameter   :: NCL = 2_I4P
   real(R_P),    parameter   :: H = 0.5_R_P, ATOL = 2._R_P**(-20), RTOL = 2._R_P**(-13)
   type(butcher_tableau)     :: bt
   type(box)                 :: bx
   real(R_P), pointer        :: z(:,:,:,:,:,:)=>null(), r(:,:,:,:,:,:)=>null(), y(:,:,:,:,:,:)=>null()
   real(R_P), pointer        :: jac(:,:,:,:,:,:)=>null()
   real(R_P), allocatable    :: hz(:,:,:,:,:,:), hr(:,:,:,:,:,:), hy(:,:,:,:,:,:), hj(:,:,:,:,:,:)
   real(R_P)                 :: t(FIRK_MAX_STAGES,FIRK_MAX_STAGES), ti(FIRK_MAX_STAGES,FIRK_MAX_STAGES), gam
   real(R_P)                 :: alp(FIRK_MAX_STAGES/2), bet(FIRK_MAX_STAGES/2), dmax
   integer(I4P)              :: c, i, w, k, s, ierr, ub(5)
   logical                   :: last, ok

   last = layout == LAYOUT_V_LAST
   bt = butcher(scheme)
   s = bt%stages
   call firk_transformation(scheme, t, ti, gam, alp, bet, ok)
   if (.not. ok) error stop 'selah golden: no transformation for '//scheme
   bx = box_interior(layout, wd, NCL, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
   ub = bx%hi
   allocate(hz(ub(1),ub(2),ub(3),ub(4),ub(5),s), hr(ub(1),ub(2),ub(3),ub(4),ub(5),s), hy(ub(1),ub(2),ub(3),ub(4),ub(5),s))
   allocate(hj(ub(1),ub(2),ub(3),ub(4),ub(5),wd))
   do c=1, NCL
      do i=1, wd
         do k=1, s
            hz(gidx(last, 1, i),c,1,1,gidx(last, i, 1),k) = i / 128._R_P - k / 64._R_P + c / 256._R_P
            hr(gidx(last, 1, i),c,1,1,gidx(last, i, 1),k) = 3._R_P * k / 16._R_P - i / 16._R_P + c / 32._R_P
            hy(gidx(last, 1, i),c,1,1,gidx(last, i, 1),k) = 1._R_P + i / 16._R_P + k / 128._R_P
         enddo
         do w=1, wd
            if (w == 1) then
               hj(gidx(last, 1, i),c,1,1,gidx(last, i, 1),w) = -8._R_P * i
               if (i == 1 .and. wd > 1 .and. s == 3) hj(1,c,1,1,1,1) = gam / H
            else
               hj(gidx(last, 1, i),c,1,1,gidx(last, i, 1),w) = (i - w + modulo(i * w, 3)) / 16._R_P + c / 64._R_P
            endif
         enddo
      enddo
   enddo
   call dev_alloc(fptr_dev=z, ubounds=[ub, s], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=r, ubounds=[ub, s], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=y, ubounds=[ub, s], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=jac, ubounds=[ub, wd], lbounds=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=z, src=hz) ; call dev_memcpy_to_device(dst=r, src=hr)
   call dev_memcpy_to_device(dst=y, src=hy) ; call dev_memcpy_to_device(dst=jac, src=hj)
   dmax = newton_firk_update(bx, s, H, t, ti, gam, alp, bet, z, r, y, jac, atol=ATOL, rtol=RTOL)
   call dev_memcpy_from_device(dst=hz, src=z)
   allocate(v(NCL * s * wd))
   do c=1, NCL
      do k=1, s
         do i=1, wd
            v(((c - 1) * s + k - 1) * wd + i) = hz(gidx(last, 1, i),c,1,1,gidx(last, i, 1),k)
         enddo
      enddo
   enddo
   call dev_free(z) ; call dev_free(r) ; call dev_free(y) ; call dev_free(jac)
   endfunction newton_firk_run

   pure integer(I4P) function gidx(last, a, b)
   !< The index of the first dimension (a, b) = (1, i) or of the fifth (i, 1): component i first or last.
   logical,      intent(in) :: last
   integer(I4P), intent(in) :: a, b
   gidx = merge(a, b, last)
   endfunction gidx

   subroutine gput(f, last, c, i, x)
   !< Component i of cell c (dimension 2): f(i, c, 1, 1, 1) components first, f(1, c, 1, 1, i) last.
   real(R_P),    intent(inout) :: f(:,:,:,:,:)
   logical,      intent(in)    :: last
   integer(I4P), intent(in)    :: c, i
   real(R_P),    intent(in)    :: x
   if (last) then ; f(1,c,1,1,i) = x ; else ; f(i,c,1,1,1) = x ; endif
   endsubroutine gput

   real(R_P) function gget(f, last, c, i)
   !< The value gput stores.
   real(R_P),    intent(in) :: f(:,:,:,:,:)
   logical,      intent(in) :: last
   integer(I4P), intent(in) :: c, i
   if (last) then ; gget = f(1,c,1,1,i) ; else ; gget = f(i,c,1,1,1) ; endif
   endfunction gget
