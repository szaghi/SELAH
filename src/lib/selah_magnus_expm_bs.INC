   ! One row of selah_magnus_expm.INC's back substitution in the exact-N kernels (#12 2.4): the row MX_R, a preprocessor
   ! constant, every column of it (each entry depends only on the rows below in its own column, so the order of the
   ! rows and the columns gives the same values as the generic kernels' column-by-column loop).
   !$acc loop seq
   do mx_j=1, mx_n
      mx_t = mx_f(MX_R,mx_j)
      !$acc loop seq
      do mx_l=MX_R + 1, mx_n
         mx_t = mx_t - mx_v(MX_R,mx_l) * mx_f(mx_l,mx_j)
      enddo
      mx_f(MX_R,mx_j) = mx_t / mx_v(MX_R,MX_R)
   enddo
