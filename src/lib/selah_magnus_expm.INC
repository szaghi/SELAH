   ! The exponential of a small dense matrix for SELAH (selah_magnus): mx_f(1:mx_n,1:mx_n) = exp(mx_x(1:mx_n,1:mx_n)), by
   ! the diagonal Pade approximant r_m(X) = p_m(X) / p_m(-X) of degree m = 3, 5, 7 or 9 with scaling and squaring
   ! (#12 2.1, notes/magnus-expm.md): m the smallest with ||X||_1 <= theta_m, Higham's (2005) backward-error threshold for
   ! the working precision (MX_THETA*), else m = 9 and X / 2^s with ||X / 2^s||_1 <= theta_9; below theta_m, r_m(X) =
   ! exp(X + dX) with ||dX|| <= u ||X||. For a skew-symmetric X, r_m(X)^T = p_m(-X) / p_m(X) = r_m(X)^-1 at every degree:
   ! the result is orthogonal in exact arithmetic, and the squarings keep it so. The including procedure declares, as
   ! locals (device-private in a kernel): mx_n, mx_x, mx_f, mx_x2, mx_x4, mx_v (all mx_* arrays at least mx_n x mx_n),
   ! mx_s, mx_m, mx_i, mx_j, mx_l, mx_piv, mx_nrm, mx_t, mx_p, mx_b2 .. mx_b9; mx_x is overwritten. Every loop is
   ! sequential (one cell's matrix per thread).
   mx_nrm = 0._R_P
   !$acc loop seq
   do mx_j=1, mx_n
      mx_t = 0._R_P
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = mx_t + abs(mx_x(mx_i,mx_j))
      enddo
      mx_nrm = max(mx_nrm, mx_t)
   enddo
   if (mx_nrm <= MX_THETA3) then                   ! the degree from the norm
      mx_m = 3
      mx_b2 = MX_P3(2) ; mx_b3 = MX_P3(3)
   elseif (mx_nrm <= MX_THETA5) then
      mx_m = 5
      mx_b2 = MX_P5(2) ; mx_b3 = MX_P5(3) ; mx_b4 = MX_P5(4) ; mx_b5 = MX_P5(5)
   elseif (mx_nrm <= MX_THETA7) then
      mx_m = 7
      mx_b2 = MX_P7(2) ; mx_b3 = MX_P7(3) ; mx_b4 = MX_P7(4) ; mx_b5 = MX_P7(5) ; mx_b6 = MX_P7(6) ; mx_b7 = MX_P7(7)
   else
      mx_m = 9
      mx_b2 = MX_P9(2) ; mx_b3 = MX_P9(3) ; mx_b4 = MX_P9(4) ; mx_b5 = MX_P9(5) ; mx_b6 = MX_P9(6) ; mx_b7 = MX_P9(7)
      mx_b8 = MX_P9(8) ; mx_b9 = MX_P9(9)
   endif
   mx_s = 0
   mx_t = 1._R_P
   do while (mx_nrm > MX_THETA9)                   ! X / 2^s, the powers of two exact
      mx_nrm = 0.5_R_P * mx_nrm
      mx_t = 0.5_R_P * mx_t
      mx_s = mx_s + 1
   enddo
   if (mx_s > 0) then
      !$acc loop seq
      do mx_j=1, mx_n
         !$acc loop seq
         do mx_i=1, mx_n
            mx_x(mx_i,mx_j) = mx_t * mx_x(mx_i,mx_j)
         enddo
      enddo
   endif
   ! X2 = X X; the even part V = I + b2 X2 + b4 X4 + b6 X6 + b8 X8 and the odd one W = b1 I + b3 X2 + b5 X4 + b7 X6 + b9 X8,
   ! up to the degree's terms (b1 = 1/2 at every degree)
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_l=1, mx_n
            mx_t = mx_t + mx_x(mx_i,mx_l) * mx_x(mx_l,mx_j)
         enddo
         mx_x2(mx_i,mx_j) = mx_t
         mx_v(mx_i,mx_j) = mx_b2 * mx_t
         mx_f(mx_i,mx_j) = mx_b3 * mx_t
      enddo
      mx_v(mx_j,mx_j) = mx_v(mx_j,mx_j) + 1._R_P
      mx_f(mx_j,mx_j) = mx_f(mx_j,mx_j) + 0.5_R_P
   enddo
   if (mx_m >= 5) then
      !$acc loop seq
      do mx_j=1, mx_n                               ! X4 = X2 X2
         !$acc loop seq
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_l=1, mx_n
               mx_t = mx_t + mx_x2(mx_i,mx_l) * mx_x2(mx_l,mx_j)
            enddo
            mx_x4(mx_i,mx_j) = mx_t
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_b4 * mx_t
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + mx_b5 * mx_t
         enddo
      enddo
   endif
   if (mx_m >= 7) then
      !$acc loop seq
      do mx_j=1, mx_n                               ! X6 = X4 X2
         !$acc loop seq
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_l=1, mx_n
               mx_t = mx_t + mx_x4(mx_i,mx_l) * mx_x2(mx_l,mx_j)
            enddo
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_b6 * mx_t
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + mx_b7 * mx_t
         enddo
      enddo
   endif
   if (mx_m >= 9) then
      !$acc loop seq
      do mx_j=1, mx_n                               ! X8 = X4 X4, each entry into V and W (no storage: #12 2.2)
         !$acc loop seq
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_l=1, mx_n
               mx_t = mx_t + mx_x4(mx_i,mx_l) * mx_x4(mx_l,mx_j)
            enddo
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_b8 * mx_t
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) + mx_b9 * mx_t
         enddo
      enddo
   endif
#ifdef MX_EXACT
   ! the exact-N kernels (#12 2.4): X formed again from the blocks and scaled again by 2^-s, the same operations as at
   ! the start, so that X is not live through the powers (one 5 x 5 matrix fewer in registers at the peak)
#include "selah_magnus_dense_form_x.INC"
   if (mx_s > 0) then
      mx_p = 1._R_P
      !$acc loop seq
      do mx_l=1, mx_s
         mx_p = 0.5_R_P * mx_p
      enddo
      !$acc loop seq
      do mx_j=1, mx_n
         !$acc loop seq
         do mx_i=1, mx_n
            mx_x(mx_i,mx_j) = mx_p * mx_x(mx_i,mx_j)
         enddo
      enddo
   endif
#endif
   ! U = X W into X2; then N = V + U into F and D = V - U into V
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=1, mx_n
         mx_t = 0._R_P
         !$acc loop seq
         do mx_l=1, mx_n
            mx_t = mx_t + mx_x(mx_i,mx_l) * mx_f(mx_l,mx_j)
         enddo
         mx_x2(mx_i,mx_j) = mx_t
      enddo
   enddo
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=1, mx_n
         mx_f(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_x2(mx_i,mx_j)
         mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) - mx_x2(mx_i,mx_j)
      enddo
   enddo
#ifdef MX_EXACT
   ! D F = N in the exact-N kernels (#12 2.4): the elimination column by column and the back substitution row by row,
   ! unrolled by the preprocessor (MX_EXACT = n <= 8; the kernels use 2 .. 5), every loop bound a constant
#define MX_L 1
#include "selah_magnus_expm_lu.INC"
#undef MX_L
#if MX_EXACT > 2
#define MX_L 2
#include "selah_magnus_expm_lu.INC"
#undef MX_L
#endif
#if MX_EXACT > 3
#define MX_L 3
#include "selah_magnus_expm_lu.INC"
#undef MX_L
#endif
#if MX_EXACT > 4
#define MX_L 4
#include "selah_magnus_expm_lu.INC"
#undef MX_L
#endif
#if MX_EXACT > 5
#define MX_L 5
#include "selah_magnus_expm_lu.INC"
#undef MX_L
#endif
#if MX_EXACT > 6
#define MX_L 6
#include "selah_magnus_expm_lu.INC"
#undef MX_L
#endif
#if MX_EXACT > 7
#define MX_L 7
#include "selah_magnus_expm_lu.INC"
#undef MX_L
#endif
#if MX_EXACT >= 8
#define MX_R 8
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#if MX_EXACT >= 7
#define MX_R 7
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#if MX_EXACT >= 6
#define MX_R 6
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#if MX_EXACT >= 5
#define MX_R 5
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#if MX_EXACT >= 4
#define MX_R 4
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#if MX_EXACT >= 3
#define MX_R 3
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#if MX_EXACT >= 2
#define MX_R 2
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#if MX_EXACT >= 1
#define MX_R 1
#include "selah_magnus_expm_bs.INC"
#undef MX_R
#endif
#else
   ! D F = N: Gaussian elimination with partial pivoting on D, the n right-hand sides carried along
   !$acc loop seq
   do mx_l=1, mx_n - 1
      mx_piv = mx_l
      !$acc loop seq
      do mx_i=mx_l + 1, mx_n
         if (abs(mx_v(mx_i,mx_l)) > abs(mx_v(mx_piv,mx_l))) mx_piv = mx_i
      enddo
      if (mx_piv /= mx_l) then
         !$acc loop seq
         do mx_j=1, mx_n
            mx_t = mx_v(mx_l,mx_j) ; mx_v(mx_l,mx_j) = mx_v(mx_piv,mx_j) ; mx_v(mx_piv,mx_j) = mx_t
            mx_t = mx_f(mx_l,mx_j) ; mx_f(mx_l,mx_j) = mx_f(mx_piv,mx_j) ; mx_f(mx_piv,mx_j) = mx_t
         enddo
      endif
      !$acc loop seq
      do mx_i=mx_l + 1, mx_n
         mx_p = mx_v(mx_i,mx_l) / mx_v(mx_l,mx_l)
         !$acc loop seq
         do mx_j=mx_l + 1, mx_n
            mx_v(mx_i,mx_j) = mx_v(mx_i,mx_j) - mx_p * mx_v(mx_l,mx_j)
         enddo
         !$acc loop seq
         do mx_j=1, mx_n
            mx_f(mx_i,mx_j) = mx_f(mx_i,mx_j) - mx_p * mx_f(mx_l,mx_j)
         enddo
      enddo
   enddo
   !$acc loop seq
   do mx_j=1, mx_n
      !$acc loop seq
      do mx_i=mx_n, 1, -1
         mx_t = mx_f(mx_i,mx_j)
         !$acc loop seq
         do mx_l=mx_i + 1, mx_n
            mx_t = mx_t - mx_v(mx_i,mx_l) * mx_f(mx_l,mx_j)
         enddo
         mx_f(mx_i,mx_j) = mx_t / mx_v(mx_i,mx_i)
      enddo
   enddo
#endif
   ! the squarings: F = F F, s times (through X4)
   !$acc loop seq
   do mx_l=1, mx_s
      !$acc loop seq
      do mx_j=1, mx_n
         !$acc loop seq
         do mx_i=1, mx_n
            mx_t = 0._R_P
            !$acc loop seq
            do mx_piv=1, mx_n
               mx_t = mx_t + mx_f(mx_i,mx_piv) * mx_f(mx_piv,mx_j)
            enddo
            mx_x4(mx_i,mx_j) = mx_t
         enddo
      enddo
      !$acc loop seq
      do mx_j=1, mx_n
         !$acc loop seq
         do mx_i=1, mx_n
            mx_f(mx_i,mx_j) = mx_x4(mx_i,mx_j)
         enddo
      enddo
   enddo
