   ! Loop of the box kernel kcl_stage of SELAH (selah_kernels_box): a stage of the Kennedy-Carpenter-Lewis low-storage
   ! forms (#14 2.3), the residual r = F(Y_k) read once:
   !   x = q + dt a r [+ t]   the next stage's state, Y_{k+1} (3R: t carries dt (a_{k+1,k-1} - b_{k-1}) F_{k-1})
   !   t = dt c r             3R only: the part of F_k the stage after the next reads, c = a_{k+2,k} - b_k
   !   q = q + dt b r         the solution, u^n + dt sum_{j<=k} b_j F_j
   !   e = e + dt w r         with SELAH_KCL_ERR: the error accumulator of the embedded pair, w = b_k - b_hat_k
   ! SELAH_KCL_3R adds t; SELAH_FIRST (the first stage) reads neither t nor e: a register holding garbage or NaN cannot
   ! leak into the step (0 * NaN = NaN). Included unmasked, and once per layout with SELAH_ACTIVE the mask condition, the
   ! inactive cells' x taking q (a stencil reading the stage state there sees the solution); SELAH_MASK_ARG,
   ! SELAH_T_ARG and SELAH_E_ARG add the mask, t and e to the data clauses. Only the cells of the box are visited:
   ! dimension 1 innermost, the contiguous one.
   !$acc parallel loop independent collapse(5) DEVICEVAR(r, x, q SELAH_T_ARG SELAH_E_ARG SELAH_MASK_ARG) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(r, x, q SELAH_T_ARG SELAH_E_ARG SELAH_MASK_ARG) SELAH_OMP_DEV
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
#if defined SELAH_KCL_3R && !defined SELAH_FIRST
                  x(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5) + dt * a * r(i1,i2,i3,i4,i5) + t(i1,i2,i3,i4,i5)
#else
                  x(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5) + dt * a * r(i1,i2,i3,i4,i5)
#endif
#ifdef SELAH_KCL_3R
                  t(i1,i2,i3,i4,i5) = dt * c * r(i1,i2,i3,i4,i5)
#endif
#ifdef SELAH_KCL_ERR
#ifdef SELAH_FIRST
                  e(i1,i2,i3,i4,i5) = dt * w * r(i1,i2,i3,i4,i5)
#else
                  e(i1,i2,i3,i4,i5) = e(i1,i2,i3,i4,i5) + dt * w * r(i1,i2,i3,i4,i5)
#endif
#endif
                  q(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5) + dt * b * r(i1,i2,i3,i4,i5)
#ifdef SELAH_ACTIVE
                  else
                     x(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5)
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
