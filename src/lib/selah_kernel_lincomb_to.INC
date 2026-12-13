   ! Loop of the out-of-place box kernels of SELAH (selah_kernels_box, #15 2.1): z = selah_lt_expr, the expression of
   ! the in-place kernel each replaces after a copy, operand for operand (the same contraction to FMA):
   ! z = alpha x + beta y (lincomb_to: lincomb after z = y), z = y + alpha x (axpy_to: axpy after z = y), z = alpha x
   ! (scale_to: the copy then lincomb with beta = 0 of the linear-SSP start, whose 0 x term is +-0 for a finite x).
   ! selah_lt_y_arg puts y in the data clauses of the forms that read it ("y," or nothing).
   ! Included unmasked, and once per layout with selah_active the mask condition; selah_mask_arg adds the mask to the
   ! data clauses. Only the cells of the box are visited: dimension 1 innermost, the contiguous one.
   !$acc parallel loop independent collapse(5) DEVICEVAR(x, SELAH_LT_Y_ARG z SELAH_MASK_ARG) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(x, SELAH_LT_Y_ARG z SELAH_MASK_ARG) SELAH_OMP_DEV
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
                  z(i1,i2,i3,i4,i5) = SELAH_LT_EXPR
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
