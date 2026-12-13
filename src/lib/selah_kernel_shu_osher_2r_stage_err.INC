   ! Loop of the box kernel shu_osher_2r_stage_err of SELAH (selah_kernels_box): q = a q0 + b q + dt c r, and the error
   ! With selah_2r_save (the first stage of fused_start, #15 2.5) q0 = q is stored first, then the stage reads it: the
   ! u^n copy of begin_step in the same pass, the stage's expression unchanged.
   ! accumulator e = e + dt w r (w = b_k - b_hat_k of the stage): a stage of a two-register Shu-Osher form that carries
   ! the error estimate of an embedded pair, the residual read once for both. With selah_e_first (the first stage)
   ! e = dt w r, e not read: a register holding garbage or NaN (0 * NaN = NaN) cannot leak into the estimate.
   ! Included unmasked, and once per layout with selah_active the mask condition; selah_mask_arg adds the mask to the
   ! data clauses. Only the cells of the box are visited: dimension 1 innermost, the contiguous one.
   !$acc parallel loop independent collapse(5) DEVICEVAR(q0, r, q, e SELAH_MASK_ARG) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(q0, r, q, e SELAH_MASK_ARG) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
#ifdef SELAH_E_FIRST
                  e(i1,i2,i3,i4,i5) = dt * w * r(i1,i2,i3,i4,i5)
#else
                  e(i1,i2,i3,i4,i5) = e(i1,i2,i3,i4,i5) + dt * w * r(i1,i2,i3,i4,i5)
#endif
#ifdef SELAH_2R_SAVE
                  q0(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5)
#endif
                  q(i1,i2,i3,i4,i5) = a * q0(i1,i2,i3,i4,i5) + b * q(i1,i2,i3,i4,i5) + dt * c * r(i1,i2,i3,i4,i5)
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
