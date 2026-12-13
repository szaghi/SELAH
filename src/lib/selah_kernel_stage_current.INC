   ! Loop of the box kernel stage_current of SELAH (selah_kernels_box): y = (h - sum_{r<n} coef(r) regs(r)) / coef(n),
   ! the stage current of a charge-conserving scheme (selah_stepper `stage_current`): the private sum, then one store.
   ! With selah_sc_inplace (#15 5.2) h is regs(n) on entry and the result goes there: per cell h is read before it is
   ! overwritten, the same arithmetic as out of place.
#ifdef SELAH_SC_INPLACE
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, regs) private(d) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, regs) private(d) SELAH_OMP_DEV
#else
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, h, regs, y) private(d) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, h, regs, y) private(d) SELAH_OMP_DEV
#endif
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d)
#endif
               do i1=lo1, hi1
#ifdef SELAH_SC_INPLACE
                  d = regs(i1,i2,i3,i4,i5,n)
#else
                  d = h(i1,i2,i3,i4,i5)
#endif
                  !$acc loop seq
                  do k=1, n-1
                     d = d - coef(k) * regs(i1,i2,i3,i4,i5,k)
                  enddo
#ifdef SELAH_SC_INPLACE
                  regs(i1,i2,i3,i4,i5,n) = d / coef(n)
#else
                  y(i1,i2,i3,i4,i5) = d / coef(n)
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
