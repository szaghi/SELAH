   ! Loop of the box kernel rkc_stage of SELAH (selah_kernels_box): a stage of the Runge-Kutta-Chebyshev form (#14 3.2),
   ! the residual r = F(Y_{j-1}) and r0 = F(Y_0) read once:
   !   y = c0 y0 + mu ym1 + nu ym2 + dt (mut r + gamt r0)    out of place (ym2 a register of its own, or y0)
   !   y = c0 y0 + mu ym1 + nu y   + dt (mut r + gamt r0)    with SELAH_RKC_INPLACE: over Y_{j-2}, whose slot Y_j takes
   ! c0 = 1 - mu - nu. Included unmasked, and once per layout with SELAH_ACTIVE the mask condition, the inactive cells'
   ! y taking y0 (u^n: a stencil reading the stage state there sees the solution); SELAH_MASK_ARG and SELAH_YM2_ARG add
   ! the mask and ym2 to the data clauses. Only the cells of the box are visited: dimension 1 innermost.
   !$acc parallel loop independent collapse(5) DEVICEVAR(r, r0, y0, ym1, y SELAH_YM2_ARG SELAH_MASK_ARG) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(r, r0, y0, ym1, y SELAH_YM2_ARG SELAH_MASK_ARG) SELAH_OMP_DEV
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
#ifdef SELAH_RKC_INPLACE
                  y(i1,i2,i3,i4,i5) = c0 * y0(i1,i2,i3,i4,i5) + mu * ym1(i1,i2,i3,i4,i5) + nu * y(i1,i2,i3,i4,i5) + &
                                      dt * (mut * r(i1,i2,i3,i4,i5) + gamt * r0(i1,i2,i3,i4,i5))
#else
                  y(i1,i2,i3,i4,i5) = c0 * y0(i1,i2,i3,i4,i5) + mu * ym1(i1,i2,i3,i4,i5) + nu * ym2(i1,i2,i3,i4,i5) + &
                                      dt * (mut * r(i1,i2,i3,i4,i5) + gamt * r0(i1,i2,i3,i4,i5))
#endif
#ifdef SELAH_ACTIVE
                  else
                     y(i1,i2,i3,i4,i5) = y0(i1,i2,i3,i4,i5)
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
