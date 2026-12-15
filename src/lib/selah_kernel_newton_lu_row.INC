   ! One row NL_R of the back substitution after selah_kernel_newton_lu_col.INC: NL_D(NL_R) from the rows below it.
   NL_T = NL_D(NL_R)
   !$acc loop seq
   do w=NL_R + 1, NL_N
      NL_T = NL_T - NL_M(NL_R,w) * NL_D(w)
   enddo
   NL_D(NL_R) = NL_T / NL_M(NL_R,NL_R)
