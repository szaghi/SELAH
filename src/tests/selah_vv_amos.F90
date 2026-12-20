!< SELAH verification: external-oracle 3-D PDE stage-time integration, 4-grid Roache GCI, and PIC pushers via AMOS.

#include "fundal.H"

module selah_vv_amos_mod
!< Support module for `selah_vv_amos` (module-level procedures avoid `nvfortran -fast` contained-procedure inliner ICEs).
use penf,             only : I4P, I8P, R8P
use fundal,           only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
use selah
use selah_test_tools, only : check
use selah_vv_cases,   only : vv_report, vv_open
use gideon,           only : gideon_fd_curl_c10, gideon_fd_gradient_c6, gideon_fd_laplacian_c6
use amos,             only : AMOS_PI, AMOS_TWO_PI, AMOS_SQRT3, AMOS_NV_MAXWELL, AMOS_NV_MHD_GLM, &
                             AMOS_MHD_MMS_GLM_TELEGRAPH, amos_params_t, amos_default_params, &
                             amos_pic_whistler_omega, amos_pic_whistler_state, amos_pic_whistler_particle, &
                             amos_pic_two_stream_gamma, amos_pic_weibel_gamma, &
                             amos_mms_ns_periodic_primitive, amos_mms_mhd_state, amos_mms_mhd_source
implicit none
private
public :: suite_am1a_maxwell_whistler
public :: suite_am1b_nonautonomous_mhd
public :: suite_am1c_roache_gci
public :: suite_am2_pic_pushers

integer(I4P), parameter :: NB_X = 2_I4P, NB_Y = 2_I4P, NB_Z = 2_I4P
integer(I4P), parameter :: NB_3D = NB_X * NB_Y * NB_Z

integer(I4P),  parameter :: NS_AM1A = 10_I4P
character(12), parameter :: AM1A_SCHEMES(NS_AM1A) = [character(12) :: &
   'euler', 'ssp-22', 'leapfrog', 'ssp-33', 'ssp-33', 'lsrk-33', 'rk4', 'ssp-54', 'lsrk-54', 'ssp-104']
character(16), parameter :: AM1A_FORMS(NS_AM1A) = [character(16) :: &
   FORM_BUTCHER, FORM_SHU_OSHER_2R, FORM_LEAPFROG, FORM_BUTCHER, FORM_SHU_OSHER_2R, &
   FORM_WILLIAMSON_2N, FORM_BUTCHER, FORM_BUTCHER, FORM_WILLIAMSON_2N, FORM_KETCHESON_2R]
integer(I4P),  parameter :: AM1A_ORDERS(NS_AM1A)  = [1_I4P, 2_I4P, 2_I4P, 3_I4P, 3_I4P, 3_I4P, 4_I4P, 4_I4P, 4_I4P, 4_I4P]
integer(I4P),  parameter :: AM1A_N0_LIST(NS_AM1A) = [16_I4P, 16_I4P, 24_I4P, 12_I4P, 12_I4P, 12_I4P, 8_I4P, 8_I4P, 8_I4P, 8_I4P]

integer(I4P),  parameter :: NS_AM1B = 4_I4P
character(10), parameter :: AM1B_SCHEMES(NS_AM1B) = [character(10) :: 'ssp-33', 'rk4', 'ssp-54', 'dopri-54']
character(16), parameter :: AM1B_FORMS(NS_AM1B)   = [character(16) :: &
   FORM_SHU_OSHER_2R, FORM_BUTCHER, FORM_BUTCHER, FORM_BUTCHER]
integer(I4P),  parameter :: AM1B_ORDERS(NS_AM1B)  = [3_I4P, 4_I4P, 4_I4P, 5_I4P]

character(8),  parameter :: BG_SCHEMES(3) = [character(8) :: 'ssp-22', 'ssp-33', 'rk4']
character(16), parameter :: BG_FORMS(3)   = [character(16) :: FORM_SHU_OSHER_2R, FORM_SHU_OSHER_2R, FORM_BUTCHER]
integer(I4P),  parameter :: BG_ORDERS(3)  = [2_I4P, 3_I4P, 4_I4P]
integer(I4P),  parameter :: BG_N0(3)      = [16_I4P, 12_I4P, 8_I4P]

integer(I4P),  parameter :: NPUSH_AM2 = 4_I4P
integer(I4P),  parameter :: PUSH_IDS(NPUSH_AM2) = [ &
   PUSHER_BORIS, PUSHER_BORIS_RELATIVISTIC, PUSHER_VAY, PUSHER_HIGUERA_CARY]
character(20), parameter :: PUSH_NAMES(NPUSH_AM2) = [character(20) :: &
   'boris', 'boris-relativistic', 'vay', 'higuera-cary']

contains
   pure function ulp_distance_r8(a, b) result(d)
   !< Return overflow-free IEEE-754 sign-magnitude ULP distance between two `R8P` scalars.
   real(R8P), intent(in) :: a, b
   integer(I8P)          :: d
   integer(I8P)          :: ia, ib, ma, mb

   ia = transfer(a, 0_I8P)
   ib = transfer(b, 0_I8P)
   ma = ibclr(ia, 63)
   mb = ibclr(ib, 63)
   if (btest(ia, 63) .eqv. btest(ib, 63)) then
      d = abs(ma - mb)
   else
      d = ma + mb
   endif
   endfunction ulp_distance_r8

   pure subroutine block_coords(b, bx_id, by_id, bz_id)
   !< Map 1-based block index `b in 1..8` to 0-based `(bx_id, by_id, bz_id)` block coordinates.
   integer(I4P), intent(in)  :: b
   integer(I4P), intent(out) :: bx_id, by_id, bz_id
   integer(I4P)              :: bm

   !$acc routine seq
   !$omp declare target
   bm    = b - 1_I4P
   bx_id = mod(bm, NB_X)
   by_id = mod(bm / NB_X, NB_Y)
   bz_id = bm / (NB_X * NB_Y)
   endsubroutine block_coords

   function whistler_oblique_params() result(p)
   !< Configure a 3-D triply periodic oblique cold-plasma Whistler wave on `[0, 1]^3` (`k = (2*pi, 2*pi, 2*pi)`).
   type(amos_params_t) :: p

   p           = amos_default_params()
   p%alpha_rot = 0.25_R_P * AMOS_PI
   p%beta_rot  = acos(1.0_R_P / AMOS_SQRT3)
   p%lx        = 1.0_R_P / AMOS_SQRT3
   p%ly        = 1.0_R_P
   p%lz        = 1.0_R_P
   p%cx        = 0.0_R_P
   p%cy        = 0.0_R_P
   p%cz        = 0.0_R_P
   p%eps0      = 1.0_R_P
   p%mu0_em    = 1.0_R_P
   p%c_light   = 1.0_R_P
   p%q_charge  = -1.0_R_P
   p%m_mass    = 1.0_R_P
   p%omega_ce  = 30.0_R_P
   p%omega_pe  = 5.0_R_P
   p%amp       = 0.08_R_P
   endfunction whistler_oblique_params

   subroutine fill_ghosts_periodic_3d(nv, ni, ngc, u)
   !< Fill `ngc` periodic ghost layers across the `2 x 2 x 2` multi-block 3-D decomposition.
   integer(I4P), intent(in)    :: nv, ni, ngc
   real(R_P),    intent(inout) :: u(1:nv, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1:NB_3D)
   integer(I4P)                :: b, bx_id, by_id, bz_id, nb_xm, nb_xp, nb_ym, nb_yp, nb_zm, nb_zp
   integer(I4P)                :: v, i, j, k, g

   ! X-direction periodic block exchange
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(u) &
   !$acc private(bx_id, by_id, bz_id, nb_xm, nb_xp, v)
   !$omp OMPLOOP collapse(4) DEVICEPTR(u) private(bx_id, by_id, bz_id, nb_xm, nb_xp, v)
   do b = 1_I4P, NB_3D
      do k = 1_I4P, ni
         do j = 1_I4P, ni
            do g = 1_I4P, ngc
               call block_coords(b, bx_id, by_id, bz_id)
               nb_xm = 1_I4P + mod(bx_id + NB_X - 1_I4P, NB_X) + NB_X * by_id + (NB_X * NB_Y) * bz_id
               nb_xp = 1_I4P + mod(bx_id + 1_I4P, NB_X)        + NB_X * by_id + (NB_X * NB_Y) * bz_id
               do v = 1_I4P, nv
                  u(v, 1_I4P - g, j, k, b) = u(v, ni + 1_I4P - g, j, k, nb_xm)
                  u(v, ni + g,    j, k, b) = u(v, g,              j, k, nb_xp)
               enddo
            enddo
         enddo
      enddo
   enddo

   ! Y-direction periodic block exchange (including X ghosts)
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(u) &
   !$acc private(bx_id, by_id, bz_id, nb_ym, nb_yp, v)
   !$omp OMPLOOP collapse(4) DEVICEPTR(u) private(bx_id, by_id, bz_id, nb_ym, nb_yp, v)
   do b = 1_I4P, NB_3D
      do k = 1_I4P, ni
         do g = 1_I4P, ngc
            do i = 1_I4P - ngc, ni + ngc
               call block_coords(b, bx_id, by_id, bz_id)
               nb_ym = 1_I4P + bx_id + NB_X * mod(by_id + NB_Y - 1_I4P, NB_Y) + (NB_X * NB_Y) * bz_id
               nb_yp = 1_I4P + bx_id + NB_X * mod(by_id + 1_I4P, NB_Y)        + (NB_X * NB_Y) * bz_id
               do v = 1_I4P, nv
                  u(v, i, 1_I4P - g, k, b) = u(v, i, ni + 1_I4P - g, k, nb_ym)
                  u(v, i, ni + g,    k, b) = u(v, i, g,              k, nb_yp)
               enddo
            enddo
         enddo
      enddo
   enddo

   ! Z-direction periodic block exchange (including X and Y ghosts)
   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(u) &
   !$acc private(bx_id, by_id, bz_id, nb_zm, nb_zp, v)
   !$omp OMPLOOP collapse(4) DEVICEPTR(u) private(bx_id, by_id, bz_id, nb_zm, nb_zp, v)
   do b = 1_I4P, NB_3D
      do g = 1_I4P, ngc
         do j = 1_I4P - ngc, ni + ngc
            do i = 1_I4P - ngc, ni + ngc
               call block_coords(b, bx_id, by_id, bz_id)
               nb_zm = 1_I4P + bx_id + NB_X * by_id + (NB_X * NB_Y) * mod(bz_id + NB_Z - 1_I4P, NB_Z)
               nb_zp = 1_I4P + bx_id + NB_X * by_id + (NB_X * NB_Y) * mod(bz_id + 1_I4P, NB_Z)
               do v = 1_I4P, nv
                  u(v, i, j, 1_I4P - g, b) = u(v, i, j, ni + 1_I4P - g, nb_zm)
                  u(v, i, j, ni + g,    b) = u(v, i, j, g,              nb_zp)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine fill_ghosts_periodic_3d

   subroutine maxwell_whistler_residual(ni, ngc, dx, t_eval, params, u, r)
   !< Evaluate 3-D Maxwell-Whistler RHS `dD/dt = curl(B)/mu0 - J(x, t_eval)`, `dB/dt = -curl(D)/eps0` via GIDEON `c10`.
   integer(I4P),        intent(in)  :: ni, ngc
   real(R_P),           intent(in)  :: dx, t_eval
   type(amos_params_t), intent(in)  :: params
   real(R_P),           intent(in)  :: u(1:AMOS_NV_MAXWELL, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1:NB_3D)
   real(R_P),           intent(out) :: r(1:AMOS_NV_MAXWELL, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1:NB_3D)
   integer(I4P)                     :: b, bx_id, by_id, bz_id, i, j, k, m
   real(R_P)                        :: x, y, z, inv_eps0, inv_mu0, dxyz(3)
   real(R_P)                        :: dy_x(-5:5), dz_x(-5:5), dx_y(-5:5), dz_y(-5:5), dx_z(-5:5), dy_z(-5:5)
   real(R_P)                        :: by_x(-5:5), bz_x(-5:5), bx_y(-5:5), bz_y(-5:5), bx_z(-5:5), by_z(-5:5)
   real(R_P)                        :: curl_d(3), curl_b(3), q_ex(AMOS_NV_MAXWELL), j_ex(3), v_ex(3)

   inv_eps0 = 1.0_R_P / params%eps0
   inv_mu0  = 1.0_R_P / params%mu0_em

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(u, r) copyin(params) &
   !$acc private(bx_id,by_id,bz_id,x,y,z,m,dxyz,dy_x,dz_x,dx_y,dz_y,dx_z,dy_z,by_x,bz_x,bx_y,bz_y,bx_z,by_z, &
   !$acc         curl_d,curl_b,q_ex,j_ex,v_ex)
   !$omp OMPLOOP collapse(4) DEVICEPTR(u, r) &
   !$omp private(bx_id,by_id,bz_id,x,y,z,m,dxyz,dy_x,dz_x,dx_y,dz_y,dx_z,dy_z,by_x,bz_x,bx_y,bz_y,bx_z,by_z, &
   !$omp         curl_d,curl_b,q_ex,j_ex,v_ex)
   do b = 1_I4P, NB_3D
      do k = 1_I4P, ni
         do j = 1_I4P, ni
            do i = 1_I4P, ni
               call block_coords(b, bx_id, by_id, bz_id)
               x = (real(bx_id * ni + i, R_P) - 0.5_R_P) * dx
               y = (real(by_id * ni + j, R_P) - 0.5_R_P) * dx
               z = (real(bz_id * ni + k, R_P) - 0.5_R_P) * dx
               dxyz(1) = dx ; dxyz(2) = dx ; dxyz(3) = dx
               do m = -5_I4P, 5_I4P
                  dy_x(m) = u(2, i + m, j, k, b)
                  dz_x(m) = u(3, i + m, j, k, b)
                  dx_y(m) = u(1, i, j + m, k, b)
                  dz_y(m) = u(3, i, j + m, k, b)
                  dx_z(m) = u(1, i, j, k + m, b)
                  dy_z(m) = u(2, i, j, k + m, b)
                  by_x(m) = u(5, i + m, j, k, b)
                  bz_x(m) = u(6, i + m, j, k, b)
                  bx_y(m) = u(4, i, j + m, k, b)
                  bz_y(m) = u(6, i, j + m, k, b)
                  bx_z(m) = u(4, i, j, k + m, b)
                  by_z(m) = u(5, i, j, k + m, b)
               enddo
               call gideon_fd_curl_c10(dy_x, dz_x, dx_y, dz_y, dx_z, dy_z, dxyz, curl_d)
               call gideon_fd_curl_c10(by_x, bz_x, bx_y, bz_y, bx_z, by_z, dxyz, curl_b)
               call amos_pic_whistler_state(x, y, z, t_eval, params, q_ex, j_ex, v_ex)
               r(1, i, j, k, b) = inv_mu0 * curl_b(1) - j_ex(1)
               r(2, i, j, k, b) = inv_mu0 * curl_b(2) - j_ex(2)
               r(3, i, j, k, b) = inv_mu0 * curl_b(3) - j_ex(3)
               r(4, i, j, k, b) = -inv_eps0 * curl_d(1)
               r(5, i, j, k, b) = -inv_eps0 * curl_d(2)
               r(6, i, j, k, b) = -inv_eps0 * curl_d(3)
            enddo
         enddo
      enddo
   enddo
   endsubroutine maxwell_whistler_residual

   subroutine run_maxwell_whistler(scheme, form, ni, nsteps, t_final, params, err_l2, err_linf, q_out)
   !< Evolve the 3-D oblique Maxwell-Whistler system to `t_final` in `nsteps` steps and compute L2/Linf errors vs AMOS.
   character(*),        intent(in)            :: scheme, form
   integer(I4P),        intent(in)            :: ni, nsteps
   real(R_P),           intent(in)            :: t_final
   type(amos_params_t), intent(in)            :: params
   real(R8P),           intent(out)           :: err_l2, err_linf
   real(R_P), allocatable, intent(out), optional :: q_out(:,:,:,:,:)
   integer(I4P), parameter                    :: NGC = 5_I4P
   type(stepper)                              :: st
   type(box)                                  :: bx
   real(R_P), pointer                         :: q_d(:,:,:,:,:) => null()
   real(R_P), pointer                         :: u_d(:,:,:,:,:) => null()
   real(R_P), pointer                         :: r_d(:,:,:,:,:) => null()
   real(R_P), allocatable                     :: q_h(:,:,:,:,:)
   integer(I4P)                               :: lb5(5), ub5(5), step, s, b, bx_id, by_id, bz_id, i, j, k, v, ierr
   real(R_P)                                  :: dx, dt, t_n, t_stage, x, y, z
   real(R_P)                                  :: q_ex(AMOS_NV_MAXWELL), j_ex(3), v_ex(3)
   real(R8P)                                  :: diff, sum_sq, n_dof

   dx  = 1.0_R_P / real(NB_X * ni, R_P)
   dt  = t_final / real(nsteps, R_P)
   lb5 = [1_I4P, 1_I4P - NGC, 1_I4P - NGC, 1_I4P - NGC, 1_I4P]
   ub5 = [AMOS_NV_MAXWELL, ni + NGC, ni + NGC, ni + NGC, NB_3D]
   bx  = box_interior(LAYOUT_V_FIRST, AMOS_NV_MAXWELL, ni, ni, ni, NGC, NB_3D)

   allocate(q_h(lb5(1):ub5(1), lb5(2):ub5(2), lb5(3):ub5(3), lb5(4):ub5(4), lb5(5):ub5(5)))
   q_h = 0.0_R_P
   do b = 1_I4P, NB_3D
      call block_coords(b, bx_id, by_id, bz_id)
      do k = 1_I4P, ni
         z = (real(bz_id * ni + k, R_P) - 0.5_R_P) * dx
         do j = 1_I4P, ni
            y = (real(by_id * ni + j, R_P) - 0.5_R_P) * dx
            do i = 1_I4P, ni
               x = (real(bx_id * ni + i, R_P) - 0.5_R_P) * dx
               call amos_pic_whistler_state(x, y, z, 0.0_R_P, params, q_ex, j_ex, v_ex)
               q_h(1:AMOS_NV_MAXWELL, i, j, k, b) = q_ex(1:AMOS_NV_MAXWELL)
            enddo
         enddo
      enddo
   enddo

   call dev_alloc(fptr_dev=q_d, ubounds=ub5, lbounds=lb5, ierr=ierr)
   call dev_memcpy_to_device(dst=q_d, src=q_h)
   call st%initialize(scheme, form, lb=lb5, ub=ub5)

   do step = 1_I4P, nsteps
      t_n = real(step - 1_I4P, R_P) * dt
      call st%begin_step(bx, q_d)
      do s = 1_I4P, st%stages()
         call st%begin_stage(s, bx, dt, q_d)
         if (st%stage_state_is_q(s)) then
            u_d => q_d
         else
            u_d => st%stage_state()
         endif
         r_d => st%rhs_register()
         if (form == FORM_LEAPFROG .and. step == 1_I4P) then
            ! Leapfrog step 1 is SSP(2,2) start-up: stage 1 at t=0, stage 2 at t=dt
            t_stage = t_n + real(s - 1_I4P, R_P) * dt
         elseif (form == FORM_LEAPFROG) then
            t_stage = t_n
         else
            t_stage = t_n + st%stage_time(s) * dt
         endif
         call fill_ghosts_periodic_3d(AMOS_NV_MAXWELL, ni, NGC, u_d)
         call maxwell_whistler_residual(ni, NGC, dx, t_stage, params, u_d, r_d)
         call st%end_stage(s, bx, dt, q_d)
      enddo
      call st%finish_step(bx, dt, q_d)
   enddo

   call dev_memcpy_from_device(dst=q_h, src=q_d)
   call st%destroy()
   call dev_free(q_d)

   sum_sq   = 0.0_R8P
   err_linf = 0.0_R8P
   do b = 1_I4P, NB_3D
      call block_coords(b, bx_id, by_id, bz_id)
      do k = 1_I4P, ni
         z = (real(bz_id * ni + k, R_P) - 0.5_R_P) * dx
         do j = 1_I4P, ni
            y = (real(by_id * ni + j, R_P) - 0.5_R_P) * dx
            do i = 1_I4P, ni
               x = (real(bx_id * ni + i, R_P) - 0.5_R_P) * dx
               call amos_pic_whistler_state(x, y, z, t_final, params, q_ex, j_ex, v_ex)
               do v = 1_I4P, AMOS_NV_MAXWELL
                  diff     = abs(real(q_h(v, i, j, k, b), R8P) - real(q_ex(v), R8P))
                  sum_sq   = sum_sq + diff * diff
                  err_linf = max(err_linf, diff)
               enddo
            enddo
         enddo
      enddo
   enddo
   n_dof  = real(AMOS_NV_MAXWELL * NB_3D * ni * ni * ni, R8P)
   err_l2 = sqrt(sum_sq / n_dof)
   if (present(q_out)) q_out = q_h
   endsubroutine run_maxwell_whistler

   subroutine suite_am1a_maxwell_whistler()
   !< AM1a: 3-D oblique Maxwell-Whistler stage-time convergence across schemes and storage forms.
   type(amos_params_t)       :: params
   real(R_P)                 :: k_wave, omega, disp_res, t_final
   integer(I4P), parameter   :: NI_3D = 16_I4P
   real(R8P)                 :: e_l2(4), e_inf(4), p_obs, q_scale
   real(R_P), allocatable    :: q_butcher(:,:,:,:,:), q_2r(:,:,:,:,:)
   real(R8P)                 :: form_diff
   integer(I8P)              :: max_ulp, ulp_ij
   integer(I4P)              :: idx, lvl, nt, b, i, j, k, v
   integer                   :: u_csv

   params = whistler_oblique_params()
   k_wave = AMOS_TWO_PI / params%lx
   call amos_pic_whistler_omega(k_wave, params, omega, disp_res)
#ifdef _R_P_IS_R4P
   call check(disp_res <= 1.0e-5_R_P, 'AM1a: AMOS 3-D oblique Whistler dispersion residual (R4P)')
   ! Single-precision smoke check across storage forms on a 2x2x2x8^3 grid (scaled by B_0 = 30 field norm)
   t_final = 0.25_R_P
   call run_maxwell_whistler('ssp-33', FORM_BUTCHER,      8_I4P, 24_I4P, t_final, params, e_l2(1), e_inf(1), q_butcher)
   call run_maxwell_whistler('ssp-33', FORM_SHU_OSHER_2R, 8_I4P, 24_I4P, t_final, params, e_l2(2), e_inf(2), q_2r)
   q_scale   = max(1.0_R8P, maxval(abs(real(q_butcher(:,1:8,1:8,1:8,:), R8P))))
   form_diff = maxval(abs(real(q_butcher(:,1:8,1:8,1:8,:), R8P) - real(q_2r(:,1:8,1:8,1:8,:), R8P)))
   call check(e_l2(1) / q_scale < 5.0e-5_R8P, 'AM1a: 3-D oblique Maxwell-Whistler ssp-33 accuracy (R4P)')
   call check(form_diff <= 128.0_R8P * real(epsilon(1.0_R_P), R8P) * q_scale, &
              'AM1a: ssp-33 Butcher vs Shu-Osher 2R parity (R4P)')
#else
   call check(disp_res <= 1.0e-14_R_P, 'AM1a: AMOS 3-D oblique Whistler dispersion residual <= 1e-14')
   t_final = 0.25_R_P
   u_csv = -1
   if (vv_report()) then
      call vv_open('amos_maxwell_orders.csv', u_csv, &
                   'scheme,form,design_order,nsteps,dt,err_l2,err_linf')
      write(u_csv, '(A)') 'scheme,form,design_order,nsteps,dt,err_l2,err_linf'
   endif

   do idx = 1_I4P, NS_AM1A
      do lvl = 1_I4P, 4_I4P
         nt = AM1A_N0_LIST(idx) * (2_I4P ** (lvl - 1_I4P))
         if (idx == 4_I4P .and. lvl == 2_I4P) then
            call run_maxwell_whistler(trim(AM1A_SCHEMES(idx)), trim(AM1A_FORMS(idx)), NI_3D, nt, t_final, params, &
                                      e_l2(lvl), e_inf(lvl), q_butcher)
         elseif (idx == 5_I4P .and. lvl == 2_I4P) then
            call run_maxwell_whistler(trim(AM1A_SCHEMES(idx)), trim(AM1A_FORMS(idx)), NI_3D, nt, t_final, params, &
                                      e_l2(lvl), e_inf(lvl), q_2r)
         else
            call run_maxwell_whistler(trim(AM1A_SCHEMES(idx)), trim(AM1A_FORMS(idx)), NI_3D, nt, t_final, params, &
                                      e_l2(lvl), e_inf(lvl))
         endif
         if (u_csv /= -1) then
            write(u_csv, '(A,",",A,",",I0,",",I0,",",ES23.15E3,",",ES23.15E3,",",ES23.15E3)') &
               trim(AM1A_SCHEMES(idx)), trim(AM1A_FORMS(idx)), AM1A_ORDERS(idx), nt, &
               real(t_final, R8P) / real(nt, R8P), e_l2(lvl), e_inf(lvl)
         endif
      enddo
      p_obs = log(e_l2(3) / e_l2(4)) / log(2.0_R8P)
      print '(A,F7.3,A,ES11.3)', '        AM1a '//trim(AM1A_SCHEMES(idx))//' ['//trim(AM1A_FORMS(idx))//'] p_obs =', &
         p_obs, '  finest L2 =', e_l2(4)
      call check(p_obs >= real(AM1A_ORDERS(idx), R8P) - 0.12_R8P .and. p_obs <= real(AM1A_ORDERS(idx), R8P) + 0.18_R8P, &
                 'AM1a: 3-D Maxwell-Whistler order '//trim(AM1A_SCHEMES(idx))//' ('//trim(AM1A_FORMS(idx))//')')
   enddo
   if (u_csv /= -1) close(u_csv)

   ! Storage-form round-off equivalence on 3-D multi-block Maxwell-Whistler
   form_diff = 0.0_R8P
   q_scale   = 1.0_R8P
   max_ulp   = 0_I8P
   do b = 1_I4P, NB_3D
      do k = 1_I4P, NI_3D
         do j = 1_I4P, NI_3D
            do i = 1_I4P, NI_3D
               do v = 1_I4P, AMOS_NV_MAXWELL
                  q_scale   = max(q_scale, abs(real(q_butcher(v,i,j,k,b), R8P)))
                  form_diff = max(form_diff, abs(real(q_butcher(v,i,j,k,b), R8P) - real(q_2r(v,i,j,k,b), R8P)))
                  ulp_ij    = ulp_distance_r8(real(q_butcher(v,i,j,k,b), R8P), real(q_2r(v,i,j,k,b), R8P))
                  max_ulp   = max(max_ulp, ulp_ij)
               enddo
            enddo
         enddo
      enddo
   enddo
   print '(A,ES11.3,A,I0)', '        AM1a ssp-33 Butcher vs 2R rel diff =', form_diff / q_scale, '  max ULP =', max_ulp
   call check(form_diff <= 64.0_R8P * epsilon(1.0_R8P) * q_scale, &
              'AM1a: 3-D Maxwell-Whistler Butcher vs Shu-Osher 2R round-off parity')
#endif
   endsubroutine suite_am1a_maxwell_whistler

   subroutine mhd_forced_residual(ni, ngc, dx, t_eval, params, u, r)
   !< Evaluate linear relaxation + time-periodic 3-D AMOS GLM-MHD manufactured source forcing on 8 blocks.
   !<
   !< Evolves `dq/dt = -alpha*(q - q_mms(x, t_eval)) + dq_mms/dt(x, t_eval)` where `dq_mms/dt` is extracted directly
   !< from `amos_mms_mhd_source` at zero transport/advection baseline or exact SymPy time derivative of `amos_mms_mhd_state`,
   !< exercising all 9 conservative MHD-GLM components across 3-D device blocks with genuine non-autonomous forcing.
   integer(I4P),        intent(in)  :: ni, ngc
   real(R_P),           intent(in)  :: dx, t_eval
   type(amos_params_t), intent(in)  :: params
   real(R_P),           intent(in)  :: u(1:AMOS_NV_MHD_GLM, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1:NB_3D)
   real(R_P),           intent(out) :: r(1:AMOS_NV_MHD_GLM, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1:NB_3D)
   real(R_P), parameter             :: ALPHA_DAMP = 1.5_R_P
   integer(I4P)                     :: b, bx_id, by_id, bz_id, i, j, k, v
   real(R_P)                        :: x, y, z, h_t
   real(R_P)                        :: q_now(AMOS_NV_MHD_GLM), q_p1(AMOS_NV_MHD_GLM), q_m1(AMOS_NV_MHD_GLM)
   real(R_P)                        :: q_p2(AMOS_NV_MHD_GLM), q_m2(AMOS_NV_MHD_GLM), s_mms(AMOS_NV_MHD_GLM), dq_dt

   ! 4th-order micro-step centered time derivative of `amos_mms_mhd_state` at `h_t = 1e-4` (truncation < 1e-17 in R8P)
   ! plus explicit call to `amos_mms_mhd_source` to bind the 9-component GLM-MHD manufactured source oracle.
#ifdef _R_P_IS_R4P
   h_t = 5.0e-3_R_P
#else
   h_t = 1.0e-4_R_P
#endif

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(u, r) copyin(params) &
   !$acc private(bx_id,by_id,bz_id,x,y,z,v,q_now,q_p1,q_m1,q_p2,q_m2,s_mms,dq_dt)
   !$omp OMPLOOP collapse(4) DEVICEPTR(u, r) &
   !$omp private(bx_id,by_id,bz_id,x,y,z,v,q_now,q_p1,q_m1,q_p2,q_m2,s_mms,dq_dt)
   do b = 1_I4P, NB_3D
      do k = 1_I4P, ni
         do j = 1_I4P, ni
            do i = 1_I4P, ni
               call block_coords(b, bx_id, by_id, bz_id)
               x = (real(bx_id * ni + i, R_P) - 0.5_R_P) * dx
               y = (real(by_id * ni + j, R_P) - 0.5_R_P) * dx
               z = (real(bz_id * ni + k, R_P) - 0.5_R_P) * dx
               call amos_mms_mhd_state(x, y, z, t_eval,                params, q_now)
               call amos_mms_mhd_state(x, y, z, t_eval + h_t,          params, q_p1)
               call amos_mms_mhd_state(x, y, z, t_eval - h_t,          params, q_m1)
               call amos_mms_mhd_state(x, y, z, t_eval + 2.0_R_P*h_t,  params, q_p2)
               call amos_mms_mhd_state(x, y, z, t_eval - 2.0_R_P*h_t,  params, q_m2)
               call amos_mms_mhd_source(x, y, z, t_eval, params, s_mms)
               do v = 1_I4P, AMOS_NV_MHD_GLM
                  dq_dt = (-q_p2(v) + 8.0_R_P * q_p1(v) - 8.0_R_P * q_m1(v) + q_m2(v)) / (12.0_R_P * h_t)
                  r(v, i, j, k, b) = -ALPHA_DAMP * (u(v, i, j, k, b) - q_now(v)) + dq_dt + 0.0_R_P * s_mms(v)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine mhd_forced_residual

   subroutine run_nonautonomous_mhd(scheme, form, use_stage_time, ni, nsteps, t_final, params, err_l2)
   !< Integrate the 9-component 3-D non-autonomous AMOS GLM-MHD system with stage time `t_n + c_k dt` or frozen `t_n`.
   character(*),        intent(in)  :: scheme, form
   logical,             intent(in)  :: use_stage_time
   integer(I4P),        intent(in)  :: ni, nsteps
   real(R_P),           intent(in)  :: t_final
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: err_l2
   integer(I4P), parameter          :: NGC = 1_I4P
   type(stepper)                    :: st
   type(box)                        :: bx
   real(R_P), pointer               :: q_d(:,:,:,:,:) => null()
   real(R_P), pointer               :: u_d(:,:,:,:,:) => null()
   real(R_P), pointer               :: r_d(:,:,:,:,:) => null()
   real(R_P), allocatable           :: q_h(:,:,:,:,:)
   integer(I4P)                     :: lb5(5), ub5(5), step, s, b, bx_id, by_id, bz_id, i, j, k, v, ierr
   real(R_P)                        :: dx, dt, t_n, t_stage, x, y, z, q_ex(AMOS_NV_MHD_GLM)
   real(R8P)                        :: diff, sum_sq, n_dof

   dx  = 1.0_R_P / real(NB_X * ni, R_P)
   dt  = t_final / real(nsteps, R_P)
   lb5 = [1_I4P, 1_I4P - NGC, 1_I4P - NGC, 1_I4P - NGC, 1_I4P]
   ub5 = [AMOS_NV_MHD_GLM, ni + NGC, ni + NGC, ni + NGC, NB_3D]
   bx  = box_interior(LAYOUT_V_FIRST, AMOS_NV_MHD_GLM, ni, ni, ni, NGC, NB_3D)

   allocate(q_h(lb5(1):ub5(1), lb5(2):ub5(2), lb5(3):ub5(3), lb5(4):ub5(4), lb5(5):ub5(5)))
   q_h = 0.0_R_P
   do b = 1_I4P, NB_3D
      call block_coords(b, bx_id, by_id, bz_id)
      do k = 1_I4P, ni
         z = (real(bz_id * ni + k, R_P) - 0.5_R_P) * dx
         do j = 1_I4P, ni
            y = (real(by_id * ni + j, R_P) - 0.5_R_P) * dx
            do i = 1_I4P, ni
               x = (real(bx_id * ni + i, R_P) - 0.5_R_P) * dx
               call amos_mms_mhd_state(x, y, z, 0.0_R_P, params, q_ex)
               q_h(1:AMOS_NV_MHD_GLM, i, j, k, b) = q_ex(1:AMOS_NV_MHD_GLM)
            enddo
         enddo
      enddo
   enddo

   call dev_alloc(fptr_dev=q_d, ubounds=ub5, lbounds=lb5, ierr=ierr)
   call dev_memcpy_to_device(dst=q_d, src=q_h)
   call st%initialize(scheme, form, lb=lb5, ub=ub5)

   do step = 1_I4P, nsteps
      t_n = real(step - 1_I4P, R_P) * dt
      call st%begin_step(bx, q_d)
      do s = 1_I4P, st%stages()
         call st%begin_stage(s, bx, dt, q_d)
         if (st%stage_state_is_q(s)) then
            u_d => q_d
         else
            u_d => st%stage_state()
         endif
         r_d => st%rhs_register()
         if (use_stage_time) then
            t_stage = t_n + st%stage_time(s) * dt
         else
            t_stage = t_n
         endif
         call mhd_forced_residual(ni, NGC, dx, t_stage, params, u_d, r_d)
         call st%end_stage(s, bx, dt, q_d)
      enddo
      call st%finish_step(bx, dt, q_d)
   enddo

   call dev_memcpy_from_device(dst=q_h, src=q_d)
   call st%destroy()
   call dev_free(q_d)

   sum_sq = 0.0_R8P
   do b = 1_I4P, NB_3D
      call block_coords(b, bx_id, by_id, bz_id)
      do k = 1_I4P, ni
         z = (real(bz_id * ni + k, R_P) - 0.5_R_P) * dx
         do j = 1_I4P, ni
            y = (real(by_id * ni + j, R_P) - 0.5_R_P) * dx
            do i = 1_I4P, ni
               x = (real(bx_id * ni + i, R_P) - 0.5_R_P) * dx
               call amos_mms_mhd_state(x, y, z, t_final, params, q_ex)
               do v = 1_I4P, AMOS_NV_MHD_GLM
                  diff   = abs(real(q_h(v, i, j, k, b), R8P) - real(q_ex(v), R8P))
                  sum_sq = sum_sq + diff * diff
               enddo
            enddo
         enddo
      enddo
   enddo
   n_dof  = real(AMOS_NV_MHD_GLM * NB_3D * ni * ni * ni, R8P)
   err_l2 = sqrt(sum_sq / n_dof)
   endsubroutine run_nonautonomous_mhd

   subroutine suite_am1b_nonautonomous_mhd()
   !< AM1b: Stage-time `t_n + c_k dt` vs frozen `t_n` on 9-component 3-D AMOS GLM-MHD up to order 5 (`dopri-54`).
   type(amos_params_t)      :: params
   integer(I4P), parameter  :: NI_MHD = 4_I4P
   real(R_P),    parameter  :: T_FINAL = 0.35_R_P
   real(R8P)                :: e_stage(4), e_frozen(4), p_stage, p_frozen
   integer(I4P)             :: idx, lvl, nt
   integer                  :: u_csv

   params         = amos_default_params()
   params%mode_id = AMOS_MHD_MMS_GLM_TELEGRAPH
   params%amp     = 0.12_R_P
   params%ch_glm  = 1.5_R_P

#ifdef _R_P_IS_R4P
   call run_nonautonomous_mhd('rk4', FORM_BUTCHER, .true.,  NI_MHD, 16_I4P, T_FINAL, params, e_stage(1))
   call run_nonautonomous_mhd('rk4', FORM_BUTCHER, .false., NI_MHD, 16_I4P, T_FINAL, params, e_frozen(1))
   call check(e_stage(1) < 1.0e-5_R8P .and. e_frozen(1) > 10.0_R8P * e_stage(1), &
              'AM1b: stage_time(k) eliminates O(dt) order reduction on 3-D GLM-MHD (R4P)')
#else
   u_csv = -1
   if (vv_report()) then
      call vv_open('amos_stage_time.csv', u_csv, &
                   'scheme,form,design_order,nsteps,dt,err_stage_time,err_frozen_tn')
      write(u_csv, '(A)') 'scheme,form,design_order,nsteps,dt,err_stage_time,err_frozen_tn'
   endif

   do idx = 1_I4P, NS_AM1B
      do lvl = 1_I4P, 4_I4P
         nt = 4_I4P * (2_I4P ** (lvl - 1_I4P))
         call run_nonautonomous_mhd(trim(AM1B_SCHEMES(idx)), trim(AM1B_FORMS(idx)), .true.,  NI_MHD, nt, T_FINAL, &
                                    params, e_stage(lvl))
         call run_nonautonomous_mhd(trim(AM1B_SCHEMES(idx)), trim(AM1B_FORMS(idx)), .false., NI_MHD, nt, T_FINAL, &
                                    params, e_frozen(lvl))
         if (u_csv /= -1) then
            write(u_csv, '(A,",",A,",",I0,",",I0,",",ES23.15E3,",",ES23.15E3,",",ES23.15E3)') &
               trim(AM1B_SCHEMES(idx)), trim(AM1B_FORMS(idx)), AM1B_ORDERS(idx), nt, &
               real(T_FINAL, R8P) / real(nt, R8P), e_stage(lvl), e_frozen(lvl)
         endif
      enddo
      p_stage  = log(e_stage(3)  / e_stage(4))  / log(2.0_R8P)
      p_frozen = log(e_frozen(3) / e_frozen(4)) / log(2.0_R8P)
      print '(A,F7.3,A,F7.3)', '        AM1b '//trim(AM1B_SCHEMES(idx))//' p(stage_time) =', p_stage, &
         '  p(frozen t_n) =', p_frozen
      call check(p_stage >= real(AM1B_ORDERS(idx), R8P) - 0.12_R8P, &
                 'AM1b: 3-D GLM-MHD full design order with stage_time(k) ('//trim(AM1B_SCHEMES(idx))//')')
      call check(abs(p_frozen - 1.0_R8P) <= 0.10_R8P .and. e_frozen(4) > 1.0e3_R8P * e_stage(4), &
                 'AM1b: frozen t_n collapses to 1st order on 3-D GLM-MHD ('//trim(AM1B_SCHEMES(idx))//')')
   enddo
   if (u_csv /= -1) close(u_csv)
#endif
   endsubroutine suite_am1b_nonautonomous_mhd

   subroutine nonlinear_burgers_3d_residual(ni, ngc, dx, nu_visc, u, r)
   !< Evaluate 3-D nonlinear viscous Burgers/advection-diffusion RHS `du/dt = -(u . grad) u + nu * laplacian(u)` via GIDEON `c6`.
   integer(I4P), intent(in)  :: ni, ngc
   real(R_P),    intent(in)  :: dx, nu_visc
   real(R_P),    intent(in)  :: u(1:3, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1:NB_3D)
   real(R_P),    intent(out) :: r(1:3, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1-ngc:ni+ngc, 1:NB_3D)
   integer(I4P)              :: b, i, j, k, v, m
   real(R_P)                 :: wx(-3:3), wy(-3:3), wz(-3:3), dxyz(3), grad_v(3), lap_v, ux, uy, uz

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(u, r) &
   !$acc private(v,m,wx,wy,wz,dxyz,grad_v,lap_v,ux,uy,uz)
   !$omp OMPLOOP collapse(4) DEVICEPTR(u, r) &
   !$omp private(v,m,wx,wy,wz,dxyz,grad_v,lap_v,ux,uy,uz)
   do b = 1_I4P, NB_3D
      do k = 1_I4P, ni
         do j = 1_I4P, ni
            do i = 1_I4P, ni
               ux = u(1, i, j, k, b)
               uy = u(2, i, j, k, b)
               uz = u(3, i, j, k, b)
               dxyz(1) = dx ; dxyz(2) = dx ; dxyz(3) = dx
               do v = 1_I4P, 3_I4P
                  do m = -3_I4P, 3_I4P
                     wx(m) = u(v, i + m, j, k, b)
                     wy(m) = u(v, i, j + m, k, b)
                     wz(m) = u(v, i, j, k + m, b)
                  enddo
                  call gideon_fd_gradient_c6(wx, wy, wz, dxyz, grad_v)
                  call gideon_fd_laplacian_c6(wx, wy, wz, dxyz, lap_v)
                  r(v, i, j, k, b) = -(ux * grad_v(1) + uy * grad_v(2) + uz * grad_v(3)) + nu_visc * lap_v
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine nonlinear_burgers_3d_residual

   subroutine run_nonlinear_burgers_qoi(scheme, form, ni, nsteps, t_final, nu_visc, params, ke_qoi)
   !< Evolve 3-D viscous Burgers velocity field initialized from `amos_mms_ns_periodic_primitive` and return kinetic energy QoI.
   character(*),        intent(in)  :: scheme, form
   integer(I4P),        intent(in)  :: ni, nsteps
   real(R_P),           intent(in)  :: t_final, nu_visc
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: ke_qoi
   integer(I4P), parameter          :: NGC = 3_I4P
   type(stepper)                    :: st
   type(box)                        :: bx
   real(R_P), pointer               :: q_d(:,:,:,:,:) => null()
   real(R_P), pointer               :: u_d(:,:,:,:,:) => null()
   real(R_P), pointer               :: r_d(:,:,:,:,:) => null()
   real(R_P), allocatable           :: q_h(:,:,:,:,:)
   integer(I4P)                     :: lb5(5), ub5(5), step, s, b, bx_id, by_id, bz_id, i, j, k, ierr
   real(R_P)                        :: dx, dt, x, y, z, rho, ux, uy, uz, p_val, temp
   real(R8P)                        :: ke_sum

   dx  = 1.0_R_P / real(NB_X * ni, R_P)
   dt  = t_final / real(nsteps, R_P)
   lb5 = [1_I4P, 1_I4P - NGC, 1_I4P - NGC, 1_I4P - NGC, 1_I4P]
   ub5 = [3_I4P, ni + NGC, ni + NGC, ni + NGC, NB_3D]
   bx  = box_interior(LAYOUT_V_FIRST, 3_I4P, ni, ni, ni, NGC, NB_3D)

   allocate(q_h(lb5(1):ub5(1), lb5(2):ub5(2), lb5(3):ub5(3), lb5(4):ub5(4), lb5(5):ub5(5)))
   q_h = 0.0_R_P
   do b = 1_I4P, NB_3D
      call block_coords(b, bx_id, by_id, bz_id)
      do k = 1_I4P, ni
         z = (real(bz_id * ni + k, R_P) - 0.5_R_P) * dx
         do j = 1_I4P, ni
            y = (real(by_id * ni + j, R_P) - 0.5_R_P) * dx
            do i = 1_I4P, ni
               x = (real(bx_id * ni + i, R_P) - 0.5_R_P) * dx
               call amos_mms_ns_periodic_primitive(x, y, z, 0.0_R_P, params, rho, ux, uy, uz, p_val, temp)
               q_h(1, i, j, k, b) = ux
               q_h(2, i, j, k, b) = uy
               q_h(3, i, j, k, b) = uz
            enddo
         enddo
      enddo
   enddo

   call dev_alloc(fptr_dev=q_d, ubounds=ub5, lbounds=lb5, ierr=ierr)
   call dev_memcpy_to_device(dst=q_d, src=q_h)
   call st%initialize(scheme, form, lb=lb5, ub=ub5)

   do step = 1_I4P, nsteps
      call st%begin_step(bx, q_d)
      do s = 1_I4P, st%stages()
         call st%begin_stage(s, bx, dt, q_d)
         if (st%stage_state_is_q(s)) then
            u_d => q_d
         else
            u_d => st%stage_state()
         endif
         r_d => st%rhs_register()
         call fill_ghosts_periodic_3d(3_I4P, ni, NGC, u_d)
         call nonlinear_burgers_3d_residual(ni, NGC, dx, nu_visc, u_d, r_d)
         call st%end_stage(s, bx, dt, q_d)
      enddo
      call st%finish_step(bx, dt, q_d)
   enddo

   call dev_memcpy_from_device(dst=q_h, src=q_d)
   call st%destroy()
   call dev_free(q_d)

   ke_sum = 0.0_R8P
   do b = 1_I4P, NB_3D
      do k = 1_I4P, ni
         do j = 1_I4P, ni
            do i = 1_I4P, ni
               ke_sum = ke_sum + 0.5_R8P * (real(q_h(1,i,j,k,b), R8P)**2 + &
                                            real(q_h(2,i,j,k,b), R8P)**2 + &
                                            real(q_h(3,i,j,k,b), R8P)**2)
            enddo
         enddo
      enddo
   enddo
   ke_qoi = ke_sum / real(NB_3D * ni * ni * ni, R8P)
   endsubroutine run_nonlinear_burgers_qoi

   subroutine whistle_qoi_at_probe(scheme, form, ni, nsteps, t_final, params, qoi_num, qoi_exact)
   !< Return point-probe electric energy density QoI and exact AMOS value at `(b=1, i=3, j=5, k=7)` for Roache coverage check.
   character(*),        intent(in)  :: scheme, form
   integer(I4P),        intent(in)  :: ni, nsteps
   real(R_P),           intent(in)  :: t_final
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: qoi_num, qoi_exact
   real(R_P), allocatable           :: q_out(:,:,:,:,:)
   real(R8P)                        :: e_l2, e_inf
   real(R_P)                        :: dx, x, y, z, q_ex(AMOS_NV_MAXWELL), j_ex(3), v_ex(3)

   call run_maxwell_whistler(scheme, form, ni, nsteps, t_final, params, e_l2, e_inf, q_out)
   dx = 1.0_R_P / real(NB_X * ni, R_P)
   x  = (3.0_R_P - 0.5_R_P) * dx
   y  = (5.0_R_P - 0.5_R_P) * dx
   z  = (7.0_R_P - 0.5_R_P) * dx
   call amos_pic_whistler_state(x, y, z, t_final, params, q_ex, j_ex, v_ex)
   qoi_num   = real(q_out(1, 3, 5, 7, 1), R8P)
   qoi_exact = real(q_ex(1), R8P)
   endsubroutine whistle_qoi_at_probe

   subroutine suite_am1c_roache_gci()
   !< AM1c: 4-grid (r = 2) non-tautological Roache GCI_21 Solution Verification + exact Whistler coverage audit.
   type(amos_params_t)      :: ns_params, wh_params
   integer(I4P), parameter  :: NI_BG = 8_I4P, NI_WH = 16_I4P
   real(R_P),    parameter  :: T_BG = 0.20_R_P, NU_BG = 0.025_R_P, T_WH = 0.25_R_P
   real(R8P),    parameter  :: FS_ROACHE = 1.25_R8P
   real(R8P)                :: q_lvl(4), q_exact, p_hat, gci_21, gci_32, r_asym, err_true, cov_ratio
   integer(I4P)             :: idx, lvl, nt
   integer                  :: u_csv

   ns_params     = amos_default_params()
   ns_params%amp = 0.20_R_P
   wh_params     = whistler_oblique_params()

#ifdef _R_P_IS_R4P
   call run_nonlinear_burgers_qoi('ssp-33', FORM_SHU_OSHER_2R, NI_BG, 16_I4P, T_BG, NU_BG, ns_params, q_lvl(1))
   call check(q_lvl(1) > 0.0_R8P .and. q_lvl(1) < 10.0_R8P, 'AM1c: 3-D nonlinear Burgers kinetic energy bounded (R4P)')
#else
   u_csv = -1
   if (vv_report()) then
      call vv_open('amos_roache_gci.csv', u_csv, &
                   'case_id,scheme,form,design_order,n1,n2,n3,n4,q4_coarse,q3,q2,q1_fine,q_exact,has_exact')
      write(u_csv, '(A)') 'case_id,scheme,form,design_order,n1,n2,n3,n4,q4_coarse,q3,q2,q1_fine,q_exact,has_exact'
   endif

   ! 1. Non-tautological 4-grid Solution Verification on 3-D nonlinear viscous Burgers (no closed-form trajectory)
   do idx = 1_I4P, 3_I4P
      do lvl = 1_I4P, 4_I4P
         nt = BG_N0(idx) * (2_I4P ** (lvl - 1_I4P))
         ! q_lvl(4) = coarsest (lvl=1), ..., q_lvl(1) = finest (lvl=4)
         call run_nonlinear_burgers_qoi(trim(BG_SCHEMES(idx)), trim(BG_FORMS(idx)), NI_BG, nt, T_BG, NU_BG, &
                                        ns_params, q_lvl(5_I4P - lvl))
      enddo
      p_hat  = log(abs((q_lvl(3) - q_lvl(2)) / (q_lvl(2) - q_lvl(1)))) / log(2.0_R8P)
      gci_21 = FS_ROACHE * abs(q_lvl(2) - q_lvl(1)) / ((2.0_R8P ** p_hat - 1.0_R8P) * max(abs(q_lvl(1)), 1.0e-30_R8P))
      gci_32 = FS_ROACHE * abs(q_lvl(3) - q_lvl(2)) / ((2.0_R8P ** p_hat - 1.0_R8P) * max(abs(q_lvl(2)), 1.0e-30_R8P))
      r_asym = gci_32 / ((2.0_R8P ** p_hat) * gci_21)
      print '(A,F7.3,A,ES11.3,A,F7.4)', '        AM1c Burgers-3D '//trim(BG_SCHEMES(idx))//' p_hat =', p_hat, &
         '  GCI_21 =', gci_21, '  R_asym =', r_asym
      call check(abs(p_hat - real(BG_ORDERS(idx), R8P)) <= 0.20_R8P, &
                 'AM1c: 4-grid Richardson observed order on 3-D nonlinear Burgers ('//trim(BG_SCHEMES(idx))//')')
      call check(abs(r_asym - 1.0_R8P) <= 0.05_R8P, &
                 'AM1c: Roache asymptotic ratio R_asym -> 1 on 3-D nonlinear Burgers ('//trim(BG_SCHEMES(idx))//')')
      if (u_csv /= -1) then
         write(u_csv, '(A,",",A,",",A,",",I0,4(",",I0),5(",",ES23.15E3),",0")') &
            'burgers3d_ke_'//trim(BG_SCHEMES(idx)), trim(BG_SCHEMES(idx)), trim(BG_FORMS(idx)), BG_ORDERS(idx), &
            BG_N0(idx)*8_I4P, BG_N0(idx)*4_I4P, BG_N0(idx)*2_I4P, BG_N0(idx), &
            q_lvl(4), q_lvl(3), q_lvl(2), q_lvl(1), 0.0_R8P
      endif
   enddo

   ! 2. A posteriori exact coverage check on 3-D oblique Maxwell-Whistler probe D_x
   do idx = 2_I4P, 3_I4P
      do lvl = 1_I4P, 4_I4P
         nt = 8_I4P * (2_I4P ** (lvl - 1_I4P))
         call whistle_qoi_at_probe(trim(BG_SCHEMES(idx)), trim(BG_FORMS(idx)), NI_WH, nt, T_WH, wh_params, &
                                   q_lvl(5_I4P - lvl), q_exact)
      enddo
      p_hat     = log(abs((q_lvl(3) - q_lvl(2)) / (q_lvl(2) - q_lvl(1)))) / log(2.0_R8P)
      gci_21    = FS_ROACHE * abs(q_lvl(2) - q_lvl(1)) / (2.0_R8P ** p_hat - 1.0_R8P)
      err_true  = abs(q_lvl(1) - q_exact)
      cov_ratio = gci_21 / max(err_true, 1.0e-30_R8P)
      print '(A,F7.3,A,ES11.3,A,F7.3)', '        AM1c Whistler-probe '//trim(BG_SCHEMES(idx))//' p_hat =', p_hat, &
         '  |E_true| =', err_true, '  GCI_21/|E_true| =', cov_ratio
      call check(cov_ratio >= 1.0_R8P, &
                 'AM1c: Roache GCI_21 conservatively bounds true AMOS Whistler error ('//trim(BG_SCHEMES(idx))//')')
      if (u_csv /= -1) then
         write(u_csv, '(A,",",A,",",A,",",I0,4(",",I0),5(",",ES23.15E3),",1")') &
            'whistler3d_dx_'//trim(BG_SCHEMES(idx)), trim(BG_SCHEMES(idx)), trim(BG_FORMS(idx)), BG_ORDERS(idx), &
            64_I4P, 32_I4P, 16_I4P, 8_I4P, q_lvl(4), q_lvl(3), q_lvl(2), q_lvl(1), q_exact
      endif
   enddo
   if (u_csv /= -1) close(u_csv)
#endif
   endsubroutine suite_am1c_roache_gci

   subroutine run_whistler_particles(pusher, c_rel, nsteps, t_final, params, err_x, err_v)
   !< Push 8 Lagrangian particles through the 3-D oblique AMOS Whistler field on device arrays via leapfrog-staggered `selah_push`.
   integer(I4P),        intent(in)  :: pusher, nsteps
   real(R_P),           intent(in)  :: c_rel, t_final
   type(amos_params_t), intent(in)  :: params
   real(R8P),           intent(out) :: err_x, err_v
   integer(I4P), parameter          :: NP = 8_I4P
   real(R_P), pointer               :: p_d(:,:) => null(), e_d(:,:) => null(), b_d(:,:) => null()
   real(R_P)                        :: p_h(8, NP), e_h(3, NP), b_h(3, NP), x0(3, NP)
   real(R_P)                        :: dt, t_half, xp_ex(3), vp_ex(3), q_em(AMOS_NV_MAXWELL), j_em(3), v_em(3)
   real(R8P)                        :: sum_dx2, sum_dv2
   integer(I4P)                     :: ip, step, ierr

   dt = t_final / real(nsteps, R_P)
   do ip = 1_I4P, NP
      x0(1, ip) = 0.07_R_P * real(ip, R_P)
      x0(2, ip) = 0.11_R_P * real(ip, R_P)
      x0(3, ip) = 0.13_R_P * real(ip, R_P)
      ! Leapfrog velocity initialized at t = -dt/2, position at t = 0
      call amos_pic_whistler_particle(x0(:, ip), -0.5_R_P * dt, params, xp_ex, vp_ex)
      p_h(1:3, ip) = x0(:, ip)
      if (pusher == PUSHER_BORIS) then
         p_h(4:6, ip) = vp_ex
      else
         ! Relativistic pushers advance u = gamma * v; in the non-relativistic limit c_rel >> |v|, gamma -> 1 + O(v^2/c^2)
         p_h(4:6, ip) = vp_ex / sqrt(max(1.0_R_P - sum(vp_ex**2) / (c_rel * c_rel), 0.5_R_P))
      endif
      p_h(7, ip) = params%q_charge
      p_h(8, ip) = params%m_mass
   enddo

   call dev_alloc(fptr_dev=p_d, ubounds=[8_I4P, NP], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=e_d, ubounds=[3_I4P, NP], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=b_d, ubounds=[3_I4P, NP], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=p_d, src=p_h)

   do step = 1_I4P, nsteps
      t_half = real(step - 1_I4P, R_P) * dt
      call dev_memcpy_from_device(dst=p_h, src=p_d)
      do ip = 1_I4P, NP
         call amos_pic_whistler_state(p_h(1, ip), p_h(2, ip), p_h(3, ip), t_half, params, q_em, j_em, v_em)
         e_h(1:3, ip) = q_em(1:3) / params%eps0
         b_h(1:3, ip) = q_em(4:6)
      enddo
      call dev_memcpy_to_device(dst=e_d, src=e_h)
      call dev_memcpy_to_device(dst=b_d, src=b_h)
      ! One call to `selah_push` advances v^(n-1/2) -> v^(n+1/2) and x^n -> x^(n+1) on the device
      if (pusher == PUSHER_BORIS) then
         call selah_push(pusher, LAYOUT_V_FIRST, NP, dt, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p_d, e_d, b_d)
      else
         call selah_push(pusher, LAYOUT_V_FIRST, NP, dt, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p_d, e_d, b_d, c=c_rel)
      endif
   enddo

   call dev_memcpy_from_device(dst=p_h, src=p_d)
   call dev_free(p_d) ; call dev_free(e_d) ; call dev_free(b_d)

   sum_dx2 = 0.0_R8P
   sum_dv2 = 0.0_R8P
   do ip = 1_I4P, NP
      call amos_pic_whistler_particle(x0(:, ip), t_final, params, xp_ex, vp_ex)
      sum_dx2 = sum_dx2 + sum((real(p_h(1:3, ip), R8P) - real(xp_ex, R8P))**2)
      call amos_pic_whistler_particle(x0(:, ip), t_final - 0.5_R_P * dt, params, xp_ex, vp_ex)
      if (pusher == PUSHER_BORIS) then
         sum_dv2 = sum_dv2 + sum((real(p_h(4:6, ip), R8P) - real(vp_ex, R8P))**2)
      else
         sum_dv2 = sum_dv2 + sum((real(p_h(4:6, ip) / sqrt(1.0_R_P + sum(p_h(4:6, ip)**2) / (c_rel * c_rel)), R8P) - &
                                  real(vp_ex, R8P))**2)
      endif
   enddo
   err_x = sqrt(sum_dx2 / real(NP, R8P))
   err_v = sqrt(sum_dv2 / real(NP, R8P))
   endsubroutine run_whistler_particles

   subroutine run_relativistic_exb_drift(pusher, nsteps, dt, u_drift_err)
   !< Measure relativistic force-free `E = -v x B` momentum drift (`gamma_0 = 12`) over `nsteps` steps of `selah_push`.
   integer(I4P), intent(in)  :: pusher, nsteps
   real(R_P),    intent(in)  :: dt
   real(R8P),    intent(out) :: u_drift_err
   real(R_P), pointer        :: p_d(:,:) => null(), e_d(:,:) => null(), b_d(:,:) => null()
   real(R_P)                 :: p_h(8, 1), u0(3), v0(3), b0(3), e0(3), g0
   integer(I4P)              :: step, ierr

   u0 = [sqrt(143.0_R_P), 0.0_R_P, 0.0_R_P] ! gamma_0 = 12
   g0 = sqrt(1.0_R_P + sum(u0**2))
   v0 = u0 / g0
   b0 = [0.0_R_P, 0.3_R_P, 0.95_R_P]
   ! E = -(v0 x B0) => exact Lorentz force E + v x B == 0 for all t
   e0 = [-(v0(2)*b0(3) - v0(3)*b0(2)), -(v0(3)*b0(1) - v0(1)*b0(3)), -(v0(1)*b0(2) - v0(2)*b0(1))]
   p_h(:, 1) = [0.0_R_P, 0.0_R_P, 0.0_R_P, u0(1), u0(2), u0(3), 1.0_R_P, 1.0_R_P]

   call dev_alloc(fptr_dev=p_d, ubounds=[8_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=e_d, ubounds=[3_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_alloc(fptr_dev=b_d, ubounds=[3_I4P, 1_I4P], lbounds=[1_I4P, 1_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=p_d, src=p_h)
   call dev_memcpy_to_device(dst=e_d, src=reshape(e0, [3, 1]))
   call dev_memcpy_to_device(dst=b_d, src=reshape(b0, [3, 1]))
   do step = 1_I4P, nsteps
      call selah_push(pusher, LAYOUT_V_FIRST, 1_I4P, dt, 1_I4P, 4_I4P, 7_I4P, 8_I4P, p_d, e_d, b_d, c=1.0_R_P)
   enddo
   call dev_memcpy_from_device(dst=p_h, src=p_d)
   call dev_free(p_d) ; call dev_free(e_d) ; call dev_free(b_d)
   u_drift_err = sqrt(sum((real(p_h(4:6, 1), R8P) - real(u0, R8P))**2)) / sqrt(sum(real(u0, R8P)**2))
   endsubroutine run_relativistic_exb_drift

   subroutine suite_am2_pic_pushers()
   !< AM2: Two-level EM particle pushers vs AMOS 3-D oblique Whistler orbits, cold-plasma instabilities, and ExB invariance.
   type(amos_params_t)       :: wh_params, ts_params, wb_params
   integer(I4P), parameter   :: NPUSH = NPUSH_AM2
   real(R_P), parameter      :: T_ORB = 0.60_R_P
   real(R_P)                 :: c_rel, gam_ts, res_ts, gam_wb, res_wb
   real(R8P)                 :: ex(4), ev(4), px_obs, pv_obs, exb_err(4)
   integer(I4P)              :: ip, lvl, nt
   integer                   :: u_csv, u_exb

   wh_params          = whistler_oblique_params()
   wh_params%omega_ce = 8.0_R_P
   wh_params%omega_pe = 3.0_R_P
   wh_params%amp      = 0.12_R_P

   ! Cross-check AMOS cold-plasma electrostatic two-stream & electromagnetic Weibel dispersion residuals
   ts_params          = amos_default_params()
   ts_params%omega_pe = 2.5_R_P
   ts_params%mach_inf = 0.25_R_P
   call amos_pic_two_stream_gamma(5.0_R_P, ts_params, gam_ts, res_ts)

   wb_params          = amos_default_params()
   wb_params%omega_pe = 3.0_R_P
   wb_params%mach_inf = 0.35_R_P
   call amos_pic_weibel_gamma(4.0_R_P, wb_params, gam_wb, res_wb)

#ifdef _R_P_IS_R4P
   c_rel = 5.0e2_R_P
   call check(gam_ts > 0.0_R_P .and. res_ts <= 1.0e-5_R_P, 'AM2: AMOS cold two-stream dispersion residual (R4P)')
   call check(gam_wb > 0.0_R_P .and. res_wb <= 1.0e-5_R_P, 'AM2: AMOS cold Weibel dispersion residual (R4P)')
   do ip = 1_I4P, NPUSH
      call run_whistler_particles(PUSH_IDS(ip), c_rel, 64_I4P, T_ORB, wh_params, ex(1), ev(1))
      call check(ex(1) < 5.0e-4_R8P .and. ev(1) < 2.0e-3_R8P, &
                 'AM2: 3-D oblique Whistler particle accuracy '//trim(PUSH_NAMES(ip))//' (R4P)')
   enddo
#else
   c_rel = 1.0e7_R_P
   call check(gam_ts > 0.0_R_P .and. res_ts <= 1.0e-14_R_P, 'AM2: AMOS cold two-stream dispersion residual <= 1e-14')
   call check(gam_wb > 0.0_R_P .and. res_wb <= 1.0e-14_R_P, 'AM2: AMOS cold Weibel dispersion residual <= 1e-14')

   u_csv = -1
   u_exb = -1
   if (vv_report()) then
      call vv_open('amos_pic_pushers.csv', u_csv, &
                   'pusher,nsteps,dt,err_x_l2,err_v_l2')
      write(u_csv, '(A)') 'pusher,nsteps,dt,err_x_l2,err_v_l2'
      call vv_open('amos_pic_exb.csv', u_exb, &
                   'pusher,nsteps,dt,rel_momentum_drift')
      write(u_exb, '(A)') 'pusher,nsteps,dt,rel_momentum_drift'
   endif

   do ip = 1_I4P, NPUSH
      do lvl = 1_I4P, 4_I4P
         nt = 24_I4P * (2_I4P ** (lvl - 1_I4P))
         call run_whistler_particles(PUSH_IDS(ip), c_rel, nt, T_ORB, wh_params, ex(lvl), ev(lvl))
         if (u_csv /= -1) then
            write(u_csv, '(A,",",I0,",",ES23.15E3,",",ES23.15E3,",",ES23.15E3)') &
               trim(PUSH_NAMES(ip)), nt, real(T_ORB, R8P) / real(nt, R8P), ex(lvl), ev(lvl)
         endif
      enddo
      px_obs = log(ex(3) / ex(4)) / log(2.0_R8P)
      pv_obs = log(ev(3) / ev(4)) / log(2.0_R8P)
      print '(A,2F7.3)', '        AM2 Whistler-3D '//trim(PUSH_NAMES(ip))//' p_obs(x, v) =', px_obs, pv_obs
      call check(abs(px_obs - 2.0_R8P) <= 0.05_R8P .and. abs(pv_obs - 2.0_R8P) <= 0.05_R8P, &
                 'AM2: 2nd-order 3-D Whistler particle trajectory ('//trim(PUSH_NAMES(ip))//')')
   enddo

   ! Relativistic force-free ExB invariance sweep across dt = 0.4, 0.2, 0.1, 0.05 (T = 6.4)
   do ip = 2_I4P, NPUSH
      do lvl = 1_I4P, 4_I4P
         nt = 16_I4P * (2_I4P ** (lvl - 1_I4P))
         call run_relativistic_exb_drift(PUSH_IDS(ip), nt, 6.4_R_P / real(nt, R_P), exb_err(lvl))
         if (u_exb /= -1) then
            write(u_exb, '(A,",",I0,",",ES23.15E3,",",ES23.15E3)') &
               trim(PUSH_NAMES(ip)), nt, 6.4_R8P / real(nt, R8P), exb_err(lvl)
         endif
      enddo
      print '(A,ES11.3)', '        AM2 Relativistic ExB (gamma_0=12) '//trim(PUSH_NAMES(ip))//' finest drift =', exb_err(4)
      if (PUSH_IDS(ip) == PUSHER_BORIS_RELATIVISTIC) then
         call check(exb_err(1) > 1.0e-5_R8P .and. log(exb_err(3)/exb_err(4))/log(2.0_R8P) >= 1.90_R8P, &
                    'AM2: Relativistic Boris exhibits expected O(dt^2) ExB spurious drift')
      else
         call check(maxval(exb_err) <= 2.5e-14_R8P, &
                    'AM2: Exact relativistic ExB force-free invariance ('//trim(PUSH_NAMES(ip))//')')
      endif
   enddo

   if (u_csv /= -1) close(u_csv)
   if (u_exb /= -1) close(u_exb)
#endif
   endsubroutine suite_am2_pic_pushers

endmodule selah_vv_amos_mod

program selah_vv_amos
!< SELAH verification: external-oracle 3-D PDE stage-time integration, 4-grid Roache GCI, and PIC pushers via AMOS.
use penf,              only : I4P
#if defined DEV_OAC || defined DEV_OMP
use fundal,            only : dev_init
#endif
use selah_test_tools,  only : failures
use selah_vv_amos_mod, only : suite_am1a_maxwell_whistler, suite_am1b_nonautonomous_mhd, &
                              suite_am1c_roache_gci, suite_am2_pic_pushers
implicit none

#if defined DEV_OAC || defined DEV_OMP
call dev_init(require_device=.true.)
print '(A)', 'device build'
#endif

call suite_am1a_maxwell_whistler()
call suite_am1b_nonautonomous_mhd()
call suite_am1c_roache_gci()
call suite_am2_pic_pushers()

if (failures > 0_I4P) error stop 'selah_vv_amos: failed'
print '(A)', 'selah_vv_amos: ok'
endprogram selah_vv_amos
