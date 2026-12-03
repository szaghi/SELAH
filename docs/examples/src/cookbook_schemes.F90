!run schemes-choose cookbook_schemes choose
!run schemes-ssp-dt cookbook_schemes ssp-dt
!run schemes-optimised cookbook_schemes optimised
!run schemes-pairs cookbook_schemes pairs
!run schemes-linear-ssp cookbook_schemes linear-ssp
!run schemes-multistep cookbook_schemes multistep
program cookbook_schemes
!< Cookbook, schemes: choosing a scheme and its form; the SSP time step; the optimised low-storage schemes; the
!< embedded pairs; the linear-SSP family; the linear multistep schemes.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('choose') ; call choose
case('ssp-dt') ; call ssp_dt
case('optimised') ; call optimised
case('pairs')  ; call pairs
case('linear-ssp') ; call linear_ssp
case('multistep') ; call multistep
case default   ; error stop 'usage: cookbook_schemes choose|ssp-dt|optimised|pairs|linear-ssp|multistep'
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

   print '(A)', 'scheme         order  SSP   fewest registers  in form'
   do s=1, size(RK_SCHEMES)
      bt = butcher(trim(RK_SCHEMES(s)))
      best = huge(1_I4P)
      do f=1, size(FORMS)
         n = registers_needed(trim(RK_SCHEMES(s)), trim(FORMS(f)))
         if (n > 0 .and. n < best) then
            best = n ; form = FORMS(f)
         endif
      enddo
      print '(A14,I6,A6,I12,6X,A)', RK_SCHEMES(s), bt%order, merge('  yes', '   no', bt%ssp_coefficient > 0._R_P), &
            best, trim(form)
   enddo
   !endregion choose
   endsubroutine choose

   subroutine ssp_dt
   !< The largest strong-stability-preserving step of each SSP scheme for a spatial operator whose forward-Euler
   !< step is TVD up to dt_FE, and the residual evaluations it costs per unit time.
   !region ssp-dt
   real(R_P), parameter  :: DT_FE = 1.e-3_R_P   ! the forward-Euler limit of your spatial operator (CFL_FE dx / a)
   type(butcher_tableau) :: bt
   integer(I4P)          :: s

   print '(A)', 'scheme         C (SSP coeff)  dt_max = C dt_FE  residuals per unit time  C / stages'
   do s=1, size(RK_SCHEMES)
      bt = butcher(trim(RK_SCHEMES(s)))
      if (bt%ssp_coefficient <= 0._R_P) cycle   ! not SSP: no strong-stability guarantee
      print '(A14,F12.4,ES17.3,F21.1,F15.3)', RK_SCHEMES(s), bt%ssp_coefficient, bt%ssp_coefficient * DT_FE, &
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
   character(SCHEME_NAME_LEN), parameter :: PAIRS_(5) = [character(SCHEME_NAME_LEN) :: SCHEME_HEUN_EULER_21, &
                                                         SCHEME_CASH_KARP_54, SCHEME_DOPRI_54, SCHEME_CALVO_65, &
                                                         SCHEME_FEAGIN_108]
   type(butcher_tableau) :: bt
   integer(I4P)          :: s

   print '(A)', 'pair            order  embedded  stages  registers (Butcher)'
   do s=1, size(PAIRS_)
      bt = butcher(trim(PAIRS_(s)))
      print '(A15,I6,I10,I8,I11)', PAIRS_(s), bt%order, bt%embedded_order, bt%stages, &
            registers_needed(trim(PAIRS_(s)), FORM_BUTCHER)
   enddo
   !endregion pairs
   endsubroutine pairs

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
   !endregion multistep
   endsubroutine multistep
endprogram cookbook_schemes
