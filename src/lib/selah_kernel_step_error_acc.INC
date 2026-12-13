   ! Loop of the box kernel step_error_acc of SELAH (selah_kernels_box): at each cell, the error estimate e of an embedded
   ! pair accumulated during the stages (the low-storage forms: e = dt sum_k (b_k - b_hat_k) R_k), the scale
   ! sc = atol + rtol max(|q0|, |q|) (q0 = u^n, q = u^{n+1}, both already in memory), and the reductions emax = max
   ! |e|/sc, esum = sum (e/sc)^2, ncells = the cells visited. Nothing is written. Included unmasked, and once per layout
   ! with SELAH_ACTIVE the mask condition; SELAH_MASK_ARG adds the mask to the data clauses. With SELAH_TOL_ARRAY, atol
   ! and rtol are arrays over the components, the cell's component iv = i1 + (i5 - i1) vl + off (as step_error). emax
   ! is exact in any order; esum follows the loop order on the host without OpenMP, the reduction's order otherwise.
   !$acc parallel loop collapse(5) DEVICEVAR(e, q0, q SELAH_MASK_ARG SELAH_TOL_ARG) private(w) &
   !$acc reduction(max:emax) reduction(+:esum) reduction(+:ncells) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(e, q0, q SELAH_MASK_ARG SELAH_TOL_ARG) private(w) &
   !$omp reduction(max:emax) reduction(+:esum) reduction(+:ncells) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
#ifdef SELAH_TOL_ARRAY
                  w = e(i1,i2,i3,i4,i5) / (atol(i1 + (i5 - i1) * vl + off) + rtol(i1 + (i5 - i1) * vl + off) &
                                           * max(abs(q0(i1,i2,i3,i4,i5)), abs(q(i1,i2,i3,i4,i5))))
#else
                  w = e(i1,i2,i3,i4,i5) / (atol + rtol * max(abs(q0(i1,i2,i3,i4,i5)), abs(q(i1,i2,i3,i4,i5))))
#endif
                  emax = max(emax, abs(w))
                  esum = esum + w * w
                  ncells = ncells + 1_I8P
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
