!run schemes-choose cookbook_schemes choose
!run schemes-ssp-dt cookbook_schemes ssp-dt
!run schemes-optimised cookbook_schemes optimised
!run schemes-pairs cookbook_schemes pairs
!run schemes-classical cookbook_schemes classical
!run schemes-linear-ssp cookbook_schemes linear-ssp
!run schemes-multistep cookbook_schemes multistep
!run schemes-lmm-ssp cookbook_schemes lmm-ssp
!run schemes-msrk cookbook_schemes msrk
!run schemes-ssp-families cookbook_schemes ssp-families
program cookbook_schemes
!< Cookbook, schemes: choosing a scheme and its form; the SSP time step; the optimised low-storage schemes; the
!< embedded pairs; the classical fixed-step schemes; the linear-SSP family; the linear multistep schemes.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('choose') ; call choose
case('ssp-dt') ; call ssp_dt
case('optimised') ; call optimised
case('pairs')  ; call pairs
case('classical') ; call classical
case('linear-ssp') ; call linear_ssp
case('multistep') ; call multistep
case('lmm-ssp') ; call lmm_ssp
case('msrk')    ; call msrk_ssp
case('ssp-families') ; call ssp_families
case default   ; error stop 'usage: cookbook_schemes choose|ssp-dt|optimised|pairs|classical|linear-ssp|multistep|lmm-ssp|msrk|' &
                          //'ssp-families'
endselect

contains
   subroutine choose
   !< For each scheme: its order, the fewest registers any of its forms needs, and in which form.
   !region choose
   character(FORM_NAME_LEN), parameter :: FORMS(4) = [character(FORM_NAME_LEN) :: FORM_BUTCHER, FORM_SHU_OSHER_2R, &
                                                                        FORM_WILLIAMSON_2N, FORM_KETCHESON_2R]
   type(butcher_tableau)    :: bt
   integer(I4P)             :: s, f, n, best
   character(FORM_NAME_LEN) :: form

   print '(A)', 'scheme           order  SSP   fewest registers  in form'
   do s=1, size(RK_SCHEMES)
      bt = butcher(trim(RK_SCHEMES(s)))
      best = huge(1_I4P)
      do f=1, size(FORMS)
         n = registers_needed(trim(RK_SCHEMES(s)), trim(FORMS(f)))
         if (n > 0 .and. n < best) then
            best = n ; form = FORMS(f)
         endif
      enddo
      print '(A16,I6,A6,I12,6X,A)', RK_SCHEMES(s), bt%order, merge('  yes', '   no', bt%ssp_coefficient > 0._R_P), &
            best, trim(form)
   enddo
   !endregion choose
   endsubroutine choose

   subroutine ssp_families
   !< Ketcheson's SSP families (#14) and Ruuth's SSP(6,3): C, C per stage, and the registers of each form.
   !region ssp-families
   character(SCHEME_NAME_LEN), parameter :: S2(14) = [character(SCHEME_NAME_LEN) :: SCHEME_SSPRK_32, SCHEME_SSPRK_42, &
                                  SCHEME_SSPRK_52, SCHEME_SSPRK_62, SCHEME_SSPRK_72, SCHEME_SSPRK_82, SCHEME_SSPRK_92, &
                                  SCHEME_SSPRK_102, SCHEME_SSPRK_112, SCHEME_SSPRK_122, SCHEME_SSPRK_132, &
                                  SCHEME_SSPRK_142, SCHEME_SSPRK_152, SCHEME_SSPRK_162]
   character(SCHEME_NAME_LEN), parameter :: S3(3) = [character(SCHEME_NAME_LEN) :: SCHEME_SSPRK_93, SCHEME_SSPRK_163, &
                                                       SCHEME_SSP_63]
   type(butcher_tableau) :: bt
   integer(I4P)          :: s

   print '(A)', 'scheme      stages order   C       C/stages  Butcher  two-register  Ketcheson'
   do s=1, size(S2)                                   ! SSPRK(s,2): C = s - 1, u^n kept in the second register
      bt = butcher(trim(S2(s)))
      print '(A10,I7,I6,F9.4,F10.4,I9,I14,I11)', S2(s), bt%stages, bt%order, bt%ssp_coefficient, &
            bt%ssp_coefficient / bt%stages, registers_needed(trim(S2(s)), FORM_BUTCHER), &
            registers_needed(trim(S2(s)), FORM_SHU_OSHER_2R), registers_needed(trim(S2(s)), FORM_KETCHESON_2R)
   enddo
   do s=1, size(S3)                                   ! SSPRK(n^2,3): C = n^2 - n, a saved stage recombined; SSP(6,3)
      bt = butcher(trim(S3(s)))
      print '(A10,I7,I6,F9.4,F10.4,I9,I14,I11)', S3(s), bt%stages, bt%order, bt%ssp_coefficient, &
            bt%ssp_coefficient / bt%stages, registers_needed(trim(S3(s)), FORM_BUTCHER), &
            registers_needed(trim(S3(s)), FORM_SHU_OSHER_2R), registers_needed(trim(S3(s)), FORM_KETCHESON_2R)
   enddo
   !endregion ssp-families
   endsubroutine ssp_families

   subroutine ssp_dt
   !< The largest strong-stability-preserving step of each SSP scheme for a spatial operator whose forward-Euler
   !< step is TVD up to dt_FE, and the residual evaluations it costs per unit time.
   !region ssp-dt
   real(R_P), parameter  :: DT_FE = 1.e-3_R_P   ! the forward-Euler limit of your spatial operator (CFL_FE dx / a)
   type(butcher_tableau) :: bt
   integer(I4P)          :: s

   print '(A)', 'scheme           C (SSP coeff)  dt_max = C dt_FE  residuals per unit time  C / stages'
   do s=1, size(RK_SCHEMES)
      bt = butcher(trim(RK_SCHEMES(s)))
      if (bt%ssp_coefficient <= 0._R_P) cycle   ! not SSP: no strong-stability guarantee
      print '(A16,F12.4,ES17.3,F21.1,F15.3)', RK_SCHEMES(s), bt%ssp_coefficient, bt%ssp_coefficient * DT_FE, &
            bt%stages / (bt%ssp_coefficient * DT_FE), bt%ssp_coefficient / bt%stages
   enddo
   !endregion ssp-dt
   endsubroutine ssp_dt

   subroutine optimised
   !< The low-storage 2N schemes, all in two registers: the stable step per residual evaluation on each axis.
   !region optimised
   character(SCHEME_NAME_LEN), parameter :: LS(6) = [character(SCHEME_NAME_LEN) :: SCHEME_LSRK_54, SCHEME_LSRK_64, &
                                                     SCHEME_LSRK_74, SCHEME_LSRK_124, SCHEME_LSRK_134, SCHEME_LSRK_144]
   type(butcher_tableau) :: bt
   integer(I4P)          :: s

   print '(A)', 'scheme    stages  registers  imaginary limit / stages  real limit / stages'
   do s=1, size(LS)
      bt = butcher(trim(LS(s)))
      print '(A9,I7,I11,F26.3,F21.3)', LS(s), bt%stages, registers_needed(trim(LS(s)), FORM_WILLIAMSON_2N), &
            imag_axis_bound(bt) / bt%stages, real_axis_bound(bt) / bt%stages
   enddo
   !endregion optimised
   endsubroutine optimised

   subroutine pairs
   !< The embedded pairs: the order they advance at, the order of their embedded weights, and what a step costs.
   !region pairs
   character(SCHEME_NAME_LEN), parameter :: PAIRS_(38) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                          SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                          SCHEME_FEAGIN_108, SCHEME_SSP_43, SCHEME_BS_32, &
                                                          SCHEME_FEHLBERG_45, SCHEME_TSITOURAS_54, SCHEME_STEPANOV_54, &
                                                          SCHEME_PP_54A, SCHEME_PP_54B, SCHEME_DOPRI_65, &
                                                          SCHEME_TSIT_PAP_64, SCHEME_VERNER_65A, SCHEME_VERNER_65R, &
                                                          SCHEME_TSIT_PAP_75, SCHEME_VERNER_76E, SCHEME_VERNER_76R, &
                                                          SCHEME_SHARP_SMART_76, SCHEME_FEHLBERG_78, SCHEME_VERNER_78A, &
                                                          SCHEME_TSIT_PAP_86, SCHEME_DOPRI_87, SCHEME_VERNER_87E, &
                                                          SCHEME_VERNER_87R, SCHEME_ENRIGHT_VER_87, SCHEME_FEHLBERG_89, &
                                                          SCHEME_VERNER_89, SCHEME_TSITOURAS_98, SCHEME_VERNER_98E, &
                                                          SCHEME_VERNER_98R, SCHEME_SHARP_98, SCHEME_MERSON_43, &
                                                          SCHEME_ZONNEVELD_43, SCHEME_FEHLBERG_34, &
                                                          SCHEME_HIGHAM_HALL_54, SCHEME_HIGHAM_HALL_54S]
   type(butcher_tableau) :: bt
   type(stepper)         :: st
   integer(I4P)          :: s

   print '(A)', 'pair            order  embedded  stages  registers (Butcher)  first same as last'
   do s=1, size(PAIRS_)
      bt = butcher(trim(PAIRS_(s)))
      call st%initialize(trim(PAIRS_(s)), FORM_BUTCHER, lb=[1_I4P], ub=[1_I4P], components=.false.)
      print '(A16,I5,I10,I8,I11,L20)', PAIRS_(s), bt%order, bt%embedded_order, bt%stages, &
            registers_needed(trim(PAIRS_(s)), FORM_BUTCHER), st%first_same_as_last()
      call st%destroy
   enddo
   !endregion pairs
   endsubroutine pairs

   subroutine classical
   !< The fixed-step schemes of issues #11 and #14: stages, order, and the stable step per stage on each axis.
   !region classical
   character(SCHEME_NAME_LEN), parameter :: FIXED(21) = [character(SCHEME_NAME_LEN) :: SCHEME_RUNGE_2, SCHEME_HEUN_2, &
                                                         SCHEME_KUTTA_3, SCHEME_RALSTON_4, SCHEME_SHANKS_4, &
                                                         SCHEME_BUTCHER_6, SCHEME_SSP_53, SCHEME_JIANG_SHU_4, &
                                                         SCHEME_SHANKS_7, SCHEME_SHANKS_7B, SCHEME_SHANKS_8, &
                                                         SCHEME_COOPER_VERNER_8, SCHEME_TMY_7S, SCHEME_STEPANOV_10, &
                                                         SCHEME_ZHANG_10, SCHEME_HEUN_3, SCHEME_RALSTON_2, &
                                                         SCHEME_WANG_SPITERI_21, SCHEME_WANG_SPITERI_32, &
                                                         SCHEME_WANG_SPITERI_33, SCHEME_WANG_SPITERI_53]
   type(butcher_tableau) :: bt
   integer(I4P)          :: s

   print '(A)', 'scheme     stages  order  imaginary limit  real limit  (per stage: imaginary, real)'
   do s=1, size(FIXED)
      bt = butcher(trim(FIXED(s)))
      print '(A15,I3,I7,F17.3,F12.3,F15.3,F7.3)', FIXED(s), bt%stages, bt%order, imag_axis_bound(bt), &
            real_axis_bound(bt), imag_axis_bound(bt) / bt%stages, real_axis_bound(bt) / bt%stages
   enddo
   !endregion classical
   endsubroutine classical

   subroutine linear_ssp
   !< The linear-SSP family: any stage count, its order on linear autonomous problems, its SSP coefficient, its storage.
   !region linear-ssp
   integer(I4P), parameter :: S(4) = [2_I4P, 5_I4P, 13_I4P, LSSP_MAX_STAGES]
   type(butcher_tableau)   :: bt
   integer(I4P)            :: i, v
   character(SCHEME_NAME_LEN) :: name

   print '(A)', 'scheme          stages  linear order  SSP coeff  registers: Butcher  linear-ssp-2r'
   do v=1, 2
      do i=1, size(S)
         name = lssp_name(S(i), order_s=(v == 1))           ! 'lssp-13' (order 13) or 'lssp-13-1' (order 12)
         bt = butcher(trim(name))
         print '(A14,I8,I14,F11.4,I19,I15)', name, bt%stages, bt%order, bt%ssp_coefficient, &
               registers_needed(name, FORM_BUTCHER), registers_needed(name, FORM_LINEAR_SSP_2R)
      enddo
   enddo
   !endregion linear-ssp
   endsubroutine linear_ssp

   subroutine multistep
   !< The Adams–Bashforth schemes: their order by polynomial exactness and their axis bounds, from the root condition.
   !region multistep
   type(lmm_coefficients) :: c
   integer(I4P)           :: k, ms, mr
   complex(R8P)           :: roots(2)
   character(SCHEME_NAME_LEN) :: starter

   print '(A)', 'scheme  steps  order  real-axis bound  imaginary-axis bound  levels (U, R)  registers  start-up'
   do k=1, AB_MAX_STEPS
      c = lmm(ab_name(k))                                  ! a(1:k), b(0:k): u^{n+1} = sum a u + dt sum b R
      if (k > 4 .and. mod(k, 4) /= 0) cycle                ! a sample: 1, 2, 3, 4, 8, 12, 16
      call lmm_history(c, ms, mr)                          ! the levels a step reads besides U^n and R^n
      starter = multistep_starter(ab_name(k))              ! RK of order >= k - 1; '' past ab-11: the caller's
      if (len_trim(starter) == 0) starter = '(the caller''s)'
      print '(A6,I7,I7,F17.6,F22.6,I8,I6,I11,2X,A)', ab_name(k), ab_steps(ab_name(k)), lmm_order(c), &
            lmm_real_axis_bound(c), lmm_imag_axis_bound(c), ms, mr, multistep_registers(ab_name(k)), trim(starter)
      if (lmm_order(c) /= multistep_order(ab_name(k))) error stop 'multistep: the order of the form differs'
   enddo
   print '(2A)', 'the SSP start-up of order 4: ', starter_for_order(4_I4P, ssp=.true.)   ! for an SSP multistep scheme
   c = lmm(SCHEME_LEAPFROG)                                ! the leapfrog, unfiltered: a = (0, 1), b = (0, 2, 0)
   call lmm_roots(c, (0._R8P, 1._R8P), roots)              ! z = i: its two roots meet on the unit circle
   print '(A,2F10.6)', 'leapfrog: |roots| at z = i', abs(roots)
   do k=3, 4                                               ! Nystrom (explicit) and Milne–Simpson (implicit): weakly
      c = lmm(nystrom_name(k))                             ! stable, the root -1 on the unit circle (real bound 0)
      if (nystrom_steps(nystrom_name(k)) /= k .or. lmm_order(c) /= k) error stop 'multistep: nystrom-k'
      print '(A16,I3,F12.6,F12.6)', nystrom_name(k), lmm_order(c), lmm_real_axis_bound(c), lmm_imag_axis_bound(c)
   enddo
   do k=2, 4, 2                                            ! milne-simpson-2 (Simpson's rule, order 4) and -4 (order 5)
      c = lmm(milne_simpson_name(k))
      if (milne_simpson_steps(milne_simpson_name(k)) /= k) error stop 'multistep: milne-simpson-k'
      print '(A16,I3,F12.6,F12.6)', milne_simpson_name(k), lmm_order(c), lmm_real_axis_bound(c), lmm_imag_axis_bound(c)
   enddo
   print '(A,2I4)', 'largest k: nystrom, milne-simpson', NYSTROM_MAX_STEPS, MILNE_SIMPSON_MAX_STEPS
   !endregion multistep
   endsubroutine multistep

   subroutine lmm_ssp
   !< The SSP linear multistep schemes: steps, order, SSP coefficient at a constant step, registers, start-up; and the
   !< variable-step coefficients at a step ratio sum other than k - 1.
   !region lmm-ssp
   character(SCHEME_NAME_LEN), parameter :: NAMES(8) = [character(SCHEME_NAME_LEN) :: SCHEME_LMM_SSP_32, &
                          SCHEME_LMM_SSP_43, SCHEME_LMM_SSP_53, SCHEME_LMM_SSP_VSS_22, SCHEME_LMM_SSP_VSS_32, &
                          SCHEME_LMM_SSP_VSS_33, SCHEME_LMM_SSP_VSS_43, SCHEME_LMM_SSP_VSS_53]
   type(lmm_coefficients) :: c
   integer(I4P)           :: s, k, p
   logical                :: vss

   if (any(NAMES /= LMM_SSP_SCHEMES)) error stop 'lmm-ssp: the list differs'
   print '(A)', 'scheme           steps  order  variable step  C (constant dt)  real-axis  imaginary-axis  registers  start-up'
   do s=1, size(NAMES)
      call lmm_ssp_family(NAMES(s), k, p, vss)
      c = lmm(trim(NAMES(s)))                              ! the coefficients at a constant step
      print '(A16,I6,I7,L10,F17.4,F11.4,F16.4,I11,2X,A)', NAMES(s), k, p, vss, lmm_ssp_coefficient(c), &
            lmm_real_axis_bound(c), lmm_imag_axis_bound(c), registers_needed(trim(NAMES(s)), FORM_MULTISTEP), &
            multistep_starter(trim(NAMES(s)))
   enddo
   c = lmm_ssp_vss(4_I4P, 3_I4P, omega=3.5_R_P)            ! lmm-ssp-vss-43 after a step shrank: Omega = 3.5 > 3
   print '(A,4F9.5,A,F7.4)', 'lmm-ssp-vss-43 at Omega = 3.5: a_1, a_4, b_1, b_4 =', c%a(1), c%a(4), c%b(1), c%b(4), &
         ', C =', lmm_ssp_coefficient(c)
   !endregion lmm-ssp
   call variable_step
   endsubroutine lmm_ssp

   subroutine variable_step
   !< lmm-ssp-vss-43 on y' = -y^2 with a shrinking step: what a checkpoint saves besides q and the levels, and the SSP
   !< coefficient of the current step.
   !region lmm-ssp-vss
   type(stepper)     :: st
   type(box)         :: bx
   real(R_P), target :: y(1)
   real(R_P), pointer :: r(:), u(:)
   real(R_P)         :: t, dt
   integer(I4P)      :: n, k

   call st%initialize(SCHEME_LMM_SSP_VSS_43, FORM_MULTISTEP, lb=[1], ub=[1], components=.false.)
   bx = box_interior(lb=[1], ub=[1], ngc=0, components=.false.)
   y = 1._R_P ; t = 0._R_P ; dt = 0.1_R_P
   do n=1, 6                                               ! 3 start-up steps (ssp-22), then 3 of the scheme
      call st%begin_step(bx, y)
      do k=1, st%stages()
         call st%begin_stage(k, bx, dt, y)
         if (st%stage_state_is_q(k)) then ; u => y ; else ; call st%stage_state_view(u) ; endif
         call st%rhs_register_view(r)
         r(1) = -u(1)**2
         call st%end_stage(k, bx, dt, y)
      enddo
      call st%finish_step(bx, dt, y)
      t = t + dt
      if (st%history_is_ready()) print '(A,I2,A,F8.5,A,3F8.5,A,F7.4)', 'step', n, ': y =', y(1), &
         '   steps that made the levels:', st%history_step(1), st%history_step(2), st%history_step(3), &
         '   C =', st%ssp_coefficient()
      dt = 0.9_R_P * dt                                    ! the step shrinks: Omega > 3, C above 1/3
   enddo
   call st%destroy
   !endregion lmm-ssp-vss
   endsubroutine variable_step

   subroutine msrk_ssp
   !< The multistep-multistage SSP schemes: steps, stages, order, SSP coefficient, bounds, the history a step reads,
   !< registers, start-up.
   !region msrk
   character(SCHEME_NAME_LEN), parameter :: NAMES(3) = [character(SCHEME_NAME_LEN) :: SCHEME_MSRK_SSP_223, &
                                                        SCHEME_MSRK_SSP_323, SCHEME_MSRK_SSP_458]
   type(msrk_coefficients) :: m
   integer(I4P)            :: s, ms, mr

   if (any(NAMES /= MSRK_SSP_SCHEMES)) error stop 'msrk: the list differs'
   print '(A)', 'scheme           steps  order  variable step  C (constant dt)  real-axis  imaginary-axis  registers  start-up'
   do s=1, size(NAMES)
      m = msrk(trim(NAMES(s)))                             ! steps, stages, d, ah, a, q, bh, b, c; ssp and bounds
      print '(A16,I6,I7,L10,F17.4,F11.4,F16.4,I11,2X,A)', NAMES(s), m%steps, m%order, .false., m%ssp, m%real_bound, &
            m%imag_bound, registers_needed(trim(NAMES(s)), FORM_MULTISTEP), multistep_starter(trim(NAMES(s)))
   enddo
   do s=1, size(NAMES)
      m = msrk(trim(NAMES(s)))
      call msrk_history(m, ms, mr)                         ! the levels besides U^n, R^n: U^{n-1..n-ms}, R^{n-1..n-mr}
      print '(A,A,I2,A,I2,A,I2,A,*(F8.4))', trim(NAMES(s)), ': stages', m%stages, ', levels U', ms, ' and R', mr, &
            ', stage times', m%c
   enddo
   !endregion msrk
   endsubroutine msrk_ssp
endprogram cookbook_schemes
