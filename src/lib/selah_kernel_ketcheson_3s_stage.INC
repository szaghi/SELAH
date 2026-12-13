   ! Loop of the box kernel ketcheson_3s_stage of SELAH (selah_kernels_box): a stage of Ketcheson's 3S* form (#14 2.4),
   ! the stage state being q (S1), the residual r = F(S1) read once:
   !   s2 = s2 + delta q                                     (SELAH_FIRST: s2 = delta q, s2 not read)
   !   q  = g1 q + g2 s2 + g3 s3 + dt beta r                 s3 = u^n
   !   e  = e + dt w r      with SELAH_3S_ERR: the error accumulator of a pair, w = b_k - b_hat_k (SELAH_FIRST: not read)
   ! Included unmasked, and once per layout with SELAH_ACTIVE the mask condition; SELAH_MASK_ARG and SELAH_E_ARG add the
   ! mask and e to the data clauses. Only the cells of the box are visited: dimension 1 innermost, the contiguous one.
   !$acc parallel loop independent collapse(5) DEVICEVAR(r, s2, s3, q SELAH_E_ARG SELAH_MASK_ARG) private(t2) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(r, s2, s3, q SELAH_E_ARG SELAH_MASK_ARG) private(t2) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(t2)
#endif
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
#ifdef SELAH_FIRST
                  t2 = delta * q(i1,i2,i3,i4,i5)
#else
                  t2 = s2(i1,i2,i3,i4,i5) + delta * q(i1,i2,i3,i4,i5)
#endif
                  s2(i1,i2,i3,i4,i5) = t2
#ifdef SELAH_3S_ERR
#ifdef SELAH_FIRST
                  e(i1,i2,i3,i4,i5) = dt * w * r(i1,i2,i3,i4,i5)
#else
                  e(i1,i2,i3,i4,i5) = e(i1,i2,i3,i4,i5) + dt * w * r(i1,i2,i3,i4,i5)
#endif
#endif
                  q(i1,i2,i3,i4,i5) = g1 * q(i1,i2,i3,i4,i5) + g2 * t2 + g3 * s3(i1,i2,i3,i4,i5) + &
                                      dt * beta * r(i1,i2,i3,i4,i5)
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
