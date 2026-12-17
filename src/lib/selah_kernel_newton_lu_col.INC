   ! One pivot column of a per-cell Gaussian elimination with partial pivoting (selah_newton's fully implicit kernels,
   ! #17 2.2): the column NL_L of the NL_N x NL_N matrix NL_M, the right-hand side NL_D carried along; NL_ABS the pivot's
   ! magnitude, NL_T a swap temporary and NL_P the multiplier, of NL_M's type (real or complex). NL_L a preprocessor
   ! constant in the exact-width kernels (every loop bound then constant: the block stays in registers, as #12 2.4's
   ! selah_magnus_expm_lu.INC), a loop counter otherwise; the row swapped chosen by comparison in both, so that every
   ! instance does the same operations in the same order (bitwise with gfortran: selah_kernel_newton_block.INC).
   piv = NL_L ; pm = NL_ABS(NL_M(NL_L,NL_L))
   !$acc loop seq
   do v=NL_L + 1, NL_N
      if (NL_ABS(NL_M(v,NL_L)) > pm) then
         piv = v ; pm = NL_ABS(NL_M(v,NL_L))
      endif
   enddo
   !$acc loop seq
   do v=NL_L + 1, NL_N
      if (v == piv) then
         !$acc loop seq
         do w=NL_L, NL_N
            NL_T = NL_M(NL_L,w) ; NL_M(NL_L,w) = NL_M(v,w) ; NL_M(v,w) = NL_T
         enddo
         NL_T = NL_D(NL_L) ; NL_D(NL_L) = NL_D(v) ; NL_D(v) = NL_T
      endif
   enddo
   !$acc loop seq
   do v=NL_L + 1, NL_N
      NL_P = NL_M(v,NL_L) / NL_M(NL_L,NL_L)
      !$acc loop seq
      do w=NL_L + 1, NL_N
         NL_M(v,w) = NL_M(v,w) - NL_P * NL_M(NL_L,w)
      enddo
      NL_D(v) = NL_D(v) - NL_P * NL_D(NL_L)
   enddo
