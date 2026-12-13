   ! Loop of the box kernel axpy_chain of SELAH (selah_kernels_box, #15 2.4): u = q, then u = u + coef(m) regs(slot(m)),
   ! m = 1..n, term by term in one pass: the copy and the n axpy it replaces, in their order and with their expression
   ! (y + alpha x), the running value held in a private scalar instead of u between the launches.
   ! Included unmasked, and once per layout with selah_active the mask condition; selah_mask_arg adds the mask to the
   ! data clauses. Only the cells of the box are visited: dimension 1 innermost, the contiguous one.
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, slot, regs, q, u SELAH_MASK_ARG) private(d) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, slot, regs, q, u SELAH_MASK_ARG) private(d, m) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, m)
#endif
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
                  d = q(i1,i2,i3,i4,i5)
                  !$acc loop seq
                  do m=1, n
                     d = d + coef(m) * regs(i1,i2,i3,i4,i5,slot(m))
                  enddo
                  u(i1,i2,i3,i4,i5) = d
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
