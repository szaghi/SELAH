   ! Loop of the box kernel stage_state of SELAH (selah_kernels_box): u = q + sum_k dt coef(k) regs(k): the stage
   ! The indexed variant (#15 2.2, selah_ix): term k reads regs(slot(k)), selah_slot(k), with coef(k): the terms
   ! with a zero coefficient are not in the list, so their registers are not read.
   ! state of a Butcher form (ADAM FNL's compute_stage: the private sum, then one store).
   ! Included unmasked, and once per layout with selah_active the mask condition (and selah_fill: the inactive cells
   ! take q); selah_mask_arg adds the mask to the data clauses. Only the cells of the box are visited: dimension 1
   ! innermost, the contiguous one.
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, q, regs SELAH_SLOT_ARG, u SELAH_MASK_ARG) private(d) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, q, regs SELAH_SLOT_ARG, u SELAH_MASK_ARG) private(d) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d)
#endif
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
                  d = 0._R_P
                  !$acc loop seq
                  do k=1, n
                     d = d + dt * coef(k) * regs(i1,i2,i3,i4,i5,SELAH_SLOT(k))
                  enddo
                  u(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5) + d
#ifdef SELAH_FILL
                  else
                  u(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5)
#endif
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
