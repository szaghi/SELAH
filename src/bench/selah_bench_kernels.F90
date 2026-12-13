!< SELAH benchmark: the kernels against ADAM's FNL kernels on the device, and the bandwidth they reach.

#include "fundal.H"

program selah_bench_kernels
!< SELAH benchmark: the kernels against ADAM's FNL kernels on the device, and the bandwidth they reach.
!<
!< A FLUME-like device field (layout V_LAST): 5 components, 16^3 interior cells with 3 ghosts, NB blocks (default 256,
!< ~109 MB per field). Each operation of SELAH is timed against ADAM's kernel doing the same work (src/tests/
!< adam_fnl_rk_kernels.F90, verbatim): the stage state of stage 5 of SSP(5,4) (4 registers), the step update
!< (5 registers), the copy of a residual into a register, a two-register stage, and the masked stage state. A launch is
!< synchronous (`!$acc wait` before the clock is read: system_clock, never cpu_time); 3 warm-up launches, then the
!< median of 7 trials of 20 launches. The effective bandwidth counts the fields read and written over the interior
!< cells only, and is compared with a STREAM triad (a = b + s c) over the same number of bytes.
!<
!< An unreported pass of every operation comes first (the first operations timed after the allocations are slow for a
!< while on the A30). The table is then printed PASSES times (default 3), SELAH timed first on odd passes and ADAM first
!< on even ones, so that an effect of the order shows up as a ratio that changes from pass to pass.
!<
!< The Boris push (#15 1.1) is timed in both particle layouts, 2^22 particles of 8 components (position, velocity,
!< charge, mass): LAYOUT_V_FIRST p(8, np), the fields e, b (3, np); LAYOUT_V_LAST p(np, 8), e, b (np, 3), PRISM's
!< layout. A push reads 8 components and the 6 field values and writes 6 components: 20 accesses per particle.
!<
!< The dense Magnus step of selah_bench_stepper's op 36 (cf4-2, 5 x 5 skew blocks per cell, 12 accesses) is timed in
!< both field layouts too (#15 1.1): LAYOUT_V_LAST, the field above, and LAYOUT_V_FIRST, (v, i, j, k, b) with the same
!< bounds per dimension. It is here, not in selah_bench_stepper, because its registers (10 fields per layout) do not
!< fit the A30 beside that program's.
!<
!< In a host build (#15 4.1) the axpy and the stage state of 4 registers are also timed as prototypes with
!< `collapse(4)` and an `!$omp simd` loop over the contiguous index, against the library's `collapse(5)` kernels: run it
!< with OMP_NUM_THREADS 1 and 8 (bench-gnu-omp, bench-nvf-omp).
!<
!< Usage: selah_bench_kernels [NB [PASSES]]
use fundal, only : dev_alloc, dev_free, dev_memcpy_to_device, dev_assign_to_device
#if defined DEV_OAC || defined DEV_OMP
use fundal, only : dev_init
#endif
use penf, only : I4P, I8P, R8P
use selah
use adam_fnl_rk_kernels
implicit none
integer(I4P), parameter :: NV=5, NI=16, NJ=16, NK=16, NGC=3, NS=1, WARM=3, TRIALS=7, LAUNCHES=20
integer(I4P), parameter :: NP=2_I4P**22, PACC=20 !< Particles of the push, accesses per particle.
#if defined DEV_OAC || defined DEV_OMP
integer(I4P), parameter :: NOPS_HOST = 17_I4P !< The operations timed (the host prototypes, 18-21, are not).
#else
integer(I4P), parameter :: NOPS_HOST = 21_I4P !< The operations timed, with the host prototypes 18-21 (#15 4.1).
#endif
real(R8P),    parameter :: DT=1.e-3_R8P
integer(I4P)            :: nb
real(R8P), pointer      :: q_d(:,:,:,:,:)=>null(), u_d(:,:,:,:,:)=>null(), r_d(:,:,:,:,:)=>null()
real(R8P), pointer      :: phi_d(:,:,:,:,:)=>null(), q_rk_d(:,:,:,:,:,:)=>null(), regs_d(:,:,:,:,:,:)=>null()
real(R8P), pointer      :: alph_d(:,:)=>null(), beta_d(:)=>null(), row_d(:)=>null(), at_d(:,:)=>null()
real(R8P), pointer      :: ta(:)=>null(), tb(:)=>null(), tc(:)=>null()
real(R8P), pointer      :: pf(:,:)=>null(), ef(:,:)=>null(), bf(:,:)=>null() !< The push, LAYOUT_V_FIRST.
real(R8P), pointer      :: pl(:,:)=>null(), el(:,:)=>null(), bl(:,:)=>null() !< The push, LAYOUT_V_LAST.
real(R8P)               :: t_first, t_last
type(magnus_stepper)    :: mgl, mgf !< The dense Magnus step, LAYOUT_V_LAST and LAYOUT_V_FIRST.
type(box)               :: bxf
real(R8P), pointer      :: mql(:,:,:,:,:)=>null(), mqf(:,:,:,:,:)=>null(), blk(:,:,:,:,:,:)=>null()
type(butcher_tableau)   :: bt
type(box)               :: bx
real(R8P), allocatable  :: row(:)
real(R8P)               :: cells, triad_gbs, t_selah, t_adam
character(32)           :: arg
integer(I4P)            :: ierr, passes, pass

nb = 256 ; passes = 3
if (command_argument_count() > 0) then
   call get_command_argument(1, arg) ; read(arg, *) nb
endif
if (command_argument_count() > 1) then
   call get_command_argument(2, arg) ; read(arg, *) passes
endif
#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
#endif
bt = butcher(SCHEME_SSP_54)
bx = box_interior(LAYOUT_V_LAST, NV, NI, NJ, NK, NGC, nb)
cells = real(NI, R8P) * NJ * NK * nb * NV ! updated values per field
call field(q_d, 1._R8P) ; call field(u_d, 0._R8P) ; call field(r_d, 0.5_R8P) ; call mask_field(phi_d)
call dev_alloc(fptr_dev=q_rk_d, ubounds=[nb, NI+NGC, NJ+NGC, NK+NGC, NV, bt%stages], &
               lbounds=[1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P, 1_I4P], init_value=0.25_R8P, ierr=ierr)
call dev_alloc(fptr_dev=regs_d, ubounds=[nb, NI+NGC, NJ+NGC, NK+NGC, NV, bt%stages], &
               lbounds=[1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P, 1_I4P], init_value=0.25_R8P, ierr=ierr)
call dev_assign_to_device(dst=alph_d, src=bt%a) ; call dev_assign_to_device(dst=beta_d, src=bt%b)
row = bt%a(5,:) ; call dev_assign_to_device(dst=row_d, src=row)
call dev_assign_to_device(dst=at_d, src=transpose(bt%a)) ! column s = row s of A, contiguous
triad_gbs = triad()
call particles(pf, [8_I4P, NP], 0.1_R8P) ; call particles(ef, [3_I4P, NP], 0.01_R8P)
call particles(bf, [3_I4P, NP], 0.1_R8P)
call particles(pl, [NP, 8_I4P], 0.1_R8P) ; call particles(el, [NP, 3_I4P], 0.01_R8P)
call particles(bl, [NP, 3_I4P], 0.1_R8P)
bxf = box_interior(LAYOUT_V_FIRST, NV, NI, NJ, NK, NGC, nb)
call field(mql, 1._R8P)
call dev_alloc(fptr_dev=mqf, ubounds=[NV, NI+NGC, NJ+NGC, NK+NGC, nb], &
               lbounds=[1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P], init_value=1._R8P, ierr=ierr)
if (ierr /= 0) error stop 'selah_bench_kernels: dev_alloc failed'
call mgl%initialize('cf4-2', lbound(mql), ubound(mql), MAGNUS_DENSE, ncomp=NV)
call mgf%initialize('cf4-2', lbound(mqf), ubound(mqf), MAGNUS_DENSE, ncomp=NV)
call mgl%begin_step(bx, DT, mql) ! the blocks at the nodes of a first step (the caller's work, not timed)
do while (mgl%request() /= MAGNUS_DONE)
   blk => mgl%block_register() ; call skew_blocks(blk, real(mgl%node(), R8P), .false.)
   call mgl%advance(bx)
enddo
call mgf%begin_step(bxf, DT, mqf)
do while (mgf%request() /= MAGNUS_DONE)
   blk => mgf%block_register() ; call skew_blocks(blk, real(mgf%node(), R8P), .true.)
   call mgf%advance(bxf)
enddo

print '(A,I0,A,F7.1,A)', 'blocks ', nb, ', field ', 8._R8P*NV*(NI+2*NGC)*(NJ+2*NGC)*(NK+2*NGC)*nb/1.e6_R8P, ' MB'
print '(A,F8.1,A)', 'STREAM triad: ', triad_gbs, ' GB/s'
! an unreported pass of every operation first: on the A30 the first operations timed after the allocations ran up to
! 30% slow for a pass (job 1368086 put stage state at 1.31 x ADAM, job 1368088 at 0.97 once warm), whatever the order
do ierr=1, NOPS_HOST
   t_selah = timed(ierr)
enddo
do pass=1, passes
   print '(A,I0,A)', 'pass ', pass, merge(' (SELAH timed first)', ' (ADAM timed first) ', mod(pass, 2) == 1)
   print '(A)', '| operation | fields | SELAH [ms] | ADAM [ms] | SELAH/ADAM | SELAH [GB/s] | of triad |'
   print '(A)', '|---|---|---|---|---|---|---|'
   call pair(1, 'stage state, stage 5 of 5', 6)
   call pair(3, 'step update, 5 registers', 7)
   call pair(5, 'copy residual to register', 2)
   call pair(7, 'two-register stage', 4)
   call pair(9, 'stage state, masked', 7)
   t_selah = timed(11) ; call row_out('step update + dq (fused)', 8, t_selah, -1._R8P)
   call pair(12, 'whole SSP(5,4) step (SELAH 37, ADAM 43 accesses)', 37)
   if (mod(pass, 2) == 1) then
      t_first = timed(14) ; t_last = timed(15)
   else
      t_last = timed(15) ; t_first = timed(14)
   endif
   print '(A)', '| Boris push, 2^22 particles | accesses | time [ms] | GB/s |'
   print '(A)', '|---|---|---|---|'
   print '(A,I0,A,F9.3,A,F8.1,A)', '| LAYOUT_V_FIRST p(8, np) | ', PACC, ' | ', t_first, ' | ', &
         real(PACC, R8P) * 8._R8P * NP / (t_first * 1.e-3_R8P) / 1.e9_R8P, ' |'
   print '(A,I0,A,F9.3,A,F8.1,A)', '| LAYOUT_V_LAST p(np, 8) | ', PACC, ' | ', t_last, ' | ', &
         real(PACC, R8P) * 8._R8P * NP / (t_last * 1.e-3_R8P) / 1.e9_R8P, ' |'
   print '(A,F6.3)', 'push time V_FIRST / V_LAST: ', t_first / t_last
   if (mod(pass, 2) == 1) then
      t_last = timed(16) ; t_first = timed(17)
   else
      t_first = timed(17) ; t_last = timed(16)
   endif
   print '(A)', '| magnus cf4-2 dense 5 x 5, a step | accesses | time [ms] | GB/s |'
   print '(A)', '|---|---|---|---|'
   print '(A,F9.3,A,F8.1,A)', '| LAYOUT_V_LAST | 12 | ', t_last, ' | ', &
         12._R8P * 8._R8P * cells / (t_last * 1.e-3_R8P) / 1.e9_R8P, ' |'
   print '(A,F9.3,A,F8.1,A)', '| LAYOUT_V_FIRST | 12 | ', t_first, ' | ', &
         12._R8P * 8._R8P * cells / (t_first * 1.e-3_R8P) / 1.e9_R8P, ' |'
   print '(A,F6.3)', 'magnus dense time V_FIRST / V_LAST: ', t_first / t_last
#if !defined DEV_OAC && !defined DEV_OMP
   print '(A)', '| host loop (#15 4.1) | collapse(5) [ms] | collapse(4) + simd [ms] | ratio |'
   print '(A)', '|---|---|---|---|'
   t_selah = timed(18) ; t_adam = timed(19)
   print '(A,F9.3,A,F9.3,A,F6.3,A)', '| axpy | ', t_selah, ' | ', t_adam, ' | ', t_selah / t_adam, ' |'
   t_selah = timed(20) ; t_adam = timed(21)
   print '(A,F9.3,A,F9.3,A,F6.3,A)', '| stage state, 4 registers | ', t_selah, ' | ', t_adam, ' | ', t_selah / t_adam, ' |'
#endif
enddo

contains
   subroutine pair(op, name, fields)
   !< Time SELAH (op) and ADAM (op+1), in the order of the pass, and print the row.
   integer(I4P), intent(in) :: op
   character(*), intent(in) :: name
   integer,      intent(in) :: fields

   if (mod(pass, 2) == 1) then
      t_selah = timed(op) ; t_adam = timed(op+1)
   else
      t_adam = timed(op+1) ; t_selah = timed(op)
   endif
   call row_out(name, fields, t_selah, t_adam)
   endsubroutine pair

   subroutine field(a_d, v)
   !< A device field of the pool, initialised to v.
   real(R8P), pointer, intent(inout) :: a_d(:,:,:,:,:)
   real(R8P),          intent(in)    :: v
   integer(I4P)                      :: ierr

   call dev_alloc(fptr_dev=a_d, ubounds=[nb, NI+NGC, NJ+NGC, NK+NGC, NV], &
                  lbounds=[1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P], init_value=v, ierr=ierr)
   if (ierr /= 0) error stop 'selah_bench_kernels: dev_alloc failed'
   endsubroutine field

   subroutine particles(a_d, shp, v)
   !< A device particle array (or the fields at the particles) of shape shp, initialised to v; for p, the charge and the
   !< mass (components 7 and 8) set to 1.
   real(R8P), pointer, intent(inout) :: a_d(:,:)
   integer(I4P),       intent(in)    :: shp(2)
   real(R8P),          intent(in)    :: v
   real(R8P), allocatable            :: a(:,:)
   integer(I4P)                      :: ierr

   allocate(a(shp(1),shp(2))) ; a = v
   if (shp(1) == 8_I4P) a(7:8,:) = 1._R8P
   if (shp(2) == 8_I4P) a(:,7:8) = 1._R8P
   call dev_alloc(fptr_dev=a_d, ubounds=shp, ierr=ierr)
   if (ierr /= 0) error stop 'selah_bench_kernels: dev_alloc failed'
   call dev_memcpy_to_device(dst=a_d, src=a)
   endsubroutine particles

#if !defined DEV_OAC && !defined DEV_OMP
   subroutine axpy_simd(alpha, x, y)
   !< The prototype of #15 4.1: selah_axpy's loop as collapse(4) + an !$omp simd loop over the contiguous index.
   real(R8P), intent(in)    :: alpha
   real(R8P), intent(in)    :: x(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P), intent(inout) :: y(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   integer(I4P)             :: b, i, j, k, v

   !$omp parallel do collapse(4)
   do v=1, NV
      do k=1, NK
         do j=1, NJ
            do i=1, NI
               !$omp simd
               do b=1, nb
                  y(b,i,j,k,v) = y(b,i,j,k,v) + alpha * x(b,i,j,k,v)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine axpy_simd

   subroutine stage_state_simd(n, dt, coef, q, regs, u)
   !< The prototype of #15 4.1: selah_stage_state's loop (the private sum, then one store) as collapse(4) + simd.
   integer(I4P), intent(in)    :: n
   real(R8P),    intent(in)    :: dt, coef(1:)
   real(R8P),    intent(in)    :: q(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P),    intent(in)    :: regs(1:,1-NGC:,1-NGC:,1-NGC:,1:,1:)
   real(R8P),    intent(inout) :: u(1:,1-NGC:,1-NGC:,1-NGC:,1:)
   real(R8P)                   :: d
   integer(I4P)                :: b, i, j, k, v, l

   !$omp parallel do collapse(4) private(d, l)
   do v=1, NV
      do k=1, NK
         do j=1, NJ
            do i=1, NI
               !$omp simd private(d, l)
               do b=1, nb
                  d = 0._R8P
                  do l=1, n
                     d = d + dt * coef(l) * regs(b,i,j,k,v,l)
                  enddo
                  u(b,i,j,k,v) = q(b,i,j,k,v) + d
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine stage_state_simd
#endif

   subroutine skew_blocks(blk, node, v_first)
   !< The blocks of selah_bench_stepper's op 36, A_vw = (w - v) (1 + node) / 10 in every cell, in either layout.
   real(R8P), intent(inout) :: blk(1:,1-NGC:,1-NGC:,1-NGC:,1:,1:)
   real(R8P), intent(in)    :: node
   logical,   intent(in)    :: v_first
   integer(I4P)             :: b, i, j, k, v, w

   if (v_first) then
      !$acc parallel loop collapse(6) DEVICEVAR(blk)
      do w=1, NV
         do b=1, nb
            do k=1, NK
               do j=1, NJ
                  do i=1, NI
                     do v=1, NV
                        blk(v,i,j,k,b,w) = (w - v) * (1._R8P + node) / 10._R8P
                     enddo
                  enddo
               enddo
            enddo
         enddo
      enddo
   else
      !$acc parallel loop collapse(6) DEVICEVAR(blk)
      do w=1, NV
         do v=1, NV
            do k=1, NK
               do j=1, NJ
                  do i=1, NI
                     do b=1, nb
                        blk(b,i,j,k,v,w) = (w - v) * (1._R8P + node) / 10._R8P
                     enddo
                  enddo
               enddo
            enddo
         enddo
      enddo
   endif
   endsubroutine skew_blocks

   subroutine magnus_step(mg, bm, qm)
   !< One step of the dense action, the blocks as the first step left them (the caller's work).
   type(magnus_stepper), intent(inout) :: mg
   type(box),            intent(in)    :: bm
   real(R8P), pointer,   intent(in)    :: qm(:,:,:,:,:)

   call mg%begin_step(bm, DT, qm)
   do while (mg%request() /= MAGNUS_DONE)
      call mg%advance(bm)
   enddo
   endsubroutine magnus_step

   subroutine mask_field(m_d)
   !< A device mask (one component): a checkerboard of fluid (-1) and solid (+1) blocks.
   real(R8P), pointer, intent(inout) :: m_d(:,:,:,:,:)
   real(R8P), allocatable            :: m(:,:,:,:,:)
   integer(I4P)                      :: b, ierr

   allocate(m(1:nb, 1-NGC:NI+NGC, 1-NGC:NJ+NGC, 1-NGC:NK+NGC, 1:NS))
   do b=1, nb
      m(b,:,:,:,:) = merge(-1._R8P, 1._R8P, mod(b, 2) == 1)
   enddo
   call dev_alloc(fptr_dev=m_d, ubounds=[nb, NI+NGC, NJ+NGC, NK+NGC, NS], &
                  lbounds=[1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=m_d, src=m)
   endsubroutine mask_field

   subroutine launch(op)
   !< One launch of operation op (SELAH: 1, 3, 5, 7, 9, 11, 12; ADAM: the next number).
   integer(I4P), intent(in) :: op
   integer(I4P)             :: s

   select case(op)
   case(1) ; call selah_stage_state(bx, 4_I4P, DT, row_d, q_d, regs_d, u_d)
   case(2) ; call rk_compute_stage_dev(NI, NJ, NK, NGC, NV, nb, 5_I4P, DT, alph_d, q_rk_gpu=q_rk_d)
   case(3) ; call selah_step_update(bx, 5_I4P, DT, beta_d, regs_d, q_d)
   case(4) ; call rk_update_q_dev(NI, NJ, NK, NGC, NV, nb, 5_I4P, DT, beta_d, q_rk_gpu=q_rk_d, q_gpu=q_d)
   case(5) ; call selah_copy(bx, r_d, regs_d(:,:,:,:,:,1))
   case(6) ; call rk_assign_stage_dev(NI, NJ, NK, NGC, NV, nb, 1_I4P, q_gpu=r_d, q_rk_gpu=q_rk_d)
   case(7) ; call selah_shu_osher_2r_stage(bx, DT, 0.75_R8P, 0.25_R8P, 0.25_R8P, u_d, r_d, q_d)
   case(8) ; call rk_compute_stage_ls_dev(NI, NJ, NK, NGC, NV, nb, DT, 0.75_R8P, 0.25_R8P, 0.25_R8P, &
                                          q_n_gpu=q_rk_d(:,:,:,:,:,1), dq_gpu=r_d, q_rk_gpu=q_d)
   case(9) ; call selah_stage_state(bx, 4_I4P, DT, row_d, q_d, regs_d, u_d, mask=phi_d)
   case(10); call rk_compute_stage_dev(NI, NJ, NK, NGC, NV, nb, 5_I4P, DT, alph_d, phi_gpu=phi_d, q_rk_gpu=q_rk_d)
   case(11); call selah_step_update(bx, 5_I4P, DT, beta_d, regs_d, q_d, dq=u_d)
   case(12) ! a whole SSP(5,4) step, SELAH: the stage states from q, the residuals copied into the registers, the update
      do s=1, 5
         call selah_stage_state(bx, s-1, DT, at_d(:,s), q_d, regs_d, u_d)
         call selah_copy(bx, r_d, regs_d(:,:,:,:,:,s))
      enddo
      call selah_step_update(bx, 5_I4P, DT, beta_d, regs_d, q_d)
   case(13) ! the same step, ADAM: q copied into every stage, the stages in place, the residuals assigned, the update
      call rk_initialize_stages_dev(NI, NJ, NK, NGC, NV, nb, q_d, q_rk_d)
      do s=1, 5
         call rk_compute_stage_dev(NI, NJ, NK, NGC, NV, nb, s, DT, alph_d, q_rk_gpu=q_rk_d)
         call rk_assign_stage_dev(NI, NJ, NK, NGC, NV, nb, s, q_gpu=r_d, q_rk_gpu=q_rk_d)
      enddo
      call rk_update_q_dev(NI, NJ, NK, NGC, NV, nb, 5_I4P, DT, beta_d, q_rk_gpu=q_rk_d, q_gpu=q_d)
   case(14); call selah_push(PUSHER_BORIS, LAYOUT_V_FIRST, NP, DT, 1_I4P, 4_I4P, 7_I4P, 8_I4P, pf, ef, bf)
   case(15); call selah_push(PUSHER_BORIS, LAYOUT_V_LAST, NP, DT, 1_I4P, 4_I4P, 7_I4P, 8_I4P, pl, el, bl)
   case(16); call magnus_step(mgl, bx, mql)
   case(17); call magnus_step(mgf, bxf, mqf)
#if !defined DEV_OAC && !defined DEV_OMP
   case(18); call selah_axpy(bx, 0.5_R8P * DT, r_d, u_d)
   case(19); call axpy_simd(0.5_R8P * DT, r_d, u_d)
   case(20); call selah_stage_state(bx, 4_I4P, DT, row_d, q_d, regs_d, u_d)
   case(21); call stage_state_simd(4_I4P, DT, row_d, q_d, regs_d, u_d)
#endif
   endselect
   endsubroutine launch

   function timed(op) result(ms)
   !< Median over TRIALS of the time per launch [ms], after WARM launches.
   integer(I4P), intent(in) :: op
   real(R8P)                :: ms
   real(R8P)                :: t(TRIALS)
   integer(I8P)             :: c0, c1, rate
   integer(I4P)             :: k, l

   do k=1, WARM
      call launch(op)
   enddo
   !$acc wait
   do k=1, TRIALS
      call system_clock(c0, rate)
      do l=1, LAUNCHES
         call launch(op)
      enddo
      !$acc wait
      call system_clock(c1)
      t(k) = real(c1 - c0, R8P) / real(rate, R8P) / LAUNCHES * 1.e3_R8P
   enddo
   ms = median(t)
   endfunction timed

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

   function triad() result(gbs)
   !< STREAM triad over 3 arrays of the size of one field: the bandwidth reference [GB/s].
   real(R8P)    :: gbs
   real(R8P)    :: t(TRIALS), s
   integer(I8P) :: n, i, c0, c1, rate
   integer(I4P) :: k, l, ierr

   n = int(NV, I8P) * (NI+2*NGC) * (NJ+2*NGC) * (NK+2*NGC) * nb
   call dev_alloc(fptr_dev=ta, ubounds=[int(n, I4P)], init_value=0._R8P, ierr=ierr)
   call dev_alloc(fptr_dev=tb, ubounds=[int(n, I4P)], init_value=1._R8P, ierr=ierr)
   call dev_alloc(fptr_dev=tc, ubounds=[int(n, I4P)], init_value=2._R8P, ierr=ierr)
   s = 3._R8P
   do k=1, TRIALS
      call system_clock(c0, rate)
      do l=1, LAUNCHES
         !$acc parallel loop independent DEVICEVAR(ta, tb, tc)
         do i=1, n
            ta(i) = tb(i) + s * tc(i)
         enddo
      enddo
      !$acc wait
      call system_clock(c1)
      t(k) = real(c1 - c0, R8P) / real(rate, R8P) / LAUNCHES
   enddo
   gbs = 3._R8P * 8._R8P * real(n, R8P) / median(t) / 1.e9_R8P
   call dev_free(ta) ; call dev_free(tb) ; call dev_free(tc)
   endfunction triad

   subroutine row_out(name, fields, ms_selah, ms_adam)
   !< One table row; fields = arrays read plus written per updated value.
   character(*), intent(in) :: name
   integer,      intent(in) :: fields
   real(R8P),    intent(in) :: ms_selah, ms_adam
   real(R8P)                :: gbs

   gbs = real(fields, R8P) * 8._R8P * cells / (ms_selah * 1.e-3_R8P) / 1.e9_R8P
   if (ms_adam > 0._R8P) then
      print '(A,I0,A,F9.3,A,F9.3,A,F6.3,A,F8.1,A,F5.2,A)', '| '//name//' | ', fields, ' | ', ms_selah, ' | ', ms_adam, &
            ' | ', ms_selah/ms_adam, ' | ', gbs, ' | ', gbs/triad_gbs, ' |'
   else
      print '(A,I0,A,F9.3,A,F8.1,A,F5.2,A)', '| '//name//' | ', fields, ' | ', ms_selah, ' | — | — | ', gbs, ' | ', &
            gbs/triad_gbs, ' |'
   endif
   endsubroutine row_out
endprogram selah_bench_kernels
