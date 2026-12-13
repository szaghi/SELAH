   ! Loop of the box kernel step_error of SELAH (selah_kernels_box): at each cell, the error estimate of an embedded
   ! The indexed variant (#15 2.2, selah_ix): term k reads regs(slot(k)), selah_slot(k), with coef(k): the terms
   ! with a zero coefficient are not in the list, so their registers are not read.
   ! pair e = dt sum_k coef_e(k) regs(k) (coef_e = b - b_hat), the step's result u = q + dt sum_k coef(k) regs(k)
   ! (coef = b, not written), the scale sc = atol + rtol max(|q|, |u|), and the reductions emax = max |e|/sc,
   ! esum = sum (e/sc)^2, ncells = the cells visited. The registers and q are only read. Included unmasked, and once
   ! per layout with selah_active the mask condition; selah_mask_arg adds the mask to the data clauses. With
   ! selah_tol_array, atol and rtol are arrays over the components: the cell's component is iv = i1 + (i5 - i1) vl + off
   ! (vl = 1 in the layout (b, i, j, k, v), off maps the component dimension's lower bound to 1). emax is exact in
   ! any order; esum is summed in the loop order on the host without OpenMP, in the order of the OpenMP or OpenACC
   ! reduction otherwise (equal to rounding, not bitwise).
   !$acc parallel loop collapse(5) DEVICEVAR(coef, coef_e, regs SELAH_SLOT_ARG, q SELAH_MASK_ARG SELAH_TOL_ARG) private(d, e, w) &
   !$acc reduction(max:emax) reduction(+:esum) reduction(+:ncells) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(coef, coef_e, regs SELAH_SLOT_ARG, q SELAH_MASK_ARG SELAH_TOL_ARG) private(d, e, w) &
   !$omp reduction(max:emax) reduction(+:esum) reduction(+:ncells) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
                  d = 0._R_P
                  e = 0._R_P
                  !$acc loop seq
                  do k=1, n
                     d = d + coef(k) * regs(i1,i2,i3,i4,i5,SELAH_SLOT(k))
                     e = e + coef_e(k) * regs(i1,i2,i3,i4,i5,SELAH_SLOT(k))
                  enddo
#ifdef SELAH_TOL_ARRAY
                  w = dt * e / (atol(i1 + (i5 - i1) * vl + off) + rtol(i1 + (i5 - i1) * vl + off) &
                                * max(abs(q(i1,i2,i3,i4,i5)), abs(q(i1,i2,i3,i4,i5) + dt * d)))
#else
                  w = dt * e / (atol + rtol * max(abs(q(i1,i2,i3,i4,i5)), abs(q(i1,i2,i3,i4,i5) + dt * d)))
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
