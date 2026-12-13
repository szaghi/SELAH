   ! Loop of the box kernel history of SELAH (selah_kernels_box): y = c0 q + s1 + dt s2, s1 = sum_{m<=na} coef(m)
   ! regs(slot(m)), s2 = sum_{na<m<=n} coef(m) regs(slot(m)), each sum in the order of the list (the logical order of
   ! the levels, whatever slots the ring puts them in). With SELAH_TO_Q y is q, in place, and with SELAH_SAVE the old q
   ! is first stored in regs(ws) (the solution ring takes U^n); else y is regs(sout).
   ! Included unmasked, and once per layout with SELAH_ACTIVE the mask condition; SELAH_MASK_ARG adds the mask to the
   ! data clauses. Only the cells of the box are visited: dimension 1 innermost, the contiguous one.
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, slot, regs, q SELAH_MASK_ARG) private(s1, s2) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, slot, regs, q SELAH_MASK_ARG) private(s1, s2, m) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(m, s1, s2)
#endif
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
                  s1 = 0._R_P
                  !$acc loop seq
                  do m=1, na
                     s1 = s1 + coef(m) * regs(i1,i2,i3,i4,i5,slot(m))
                  enddo
                  s2 = 0._R_P
                  !$acc loop seq
                  do m=na+1, n
                     s2 = s2 + coef(m) * regs(i1,i2,i3,i4,i5,slot(m))
                  enddo
#ifdef SELAH_TO_Q
#ifdef SELAH_SAVE
                  regs(i1,i2,i3,i4,i5,ws) = q(i1,i2,i3,i4,i5)
#endif
                  q(i1,i2,i3,i4,i5) = c0 * q(i1,i2,i3,i4,i5) + s1 + dt * s2
#else
                  regs(i1,i2,i3,i4,i5,sout) = c0 * q(i1,i2,i3,i4,i5) + s1 + dt * s2
#endif
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
