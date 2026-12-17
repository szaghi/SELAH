   ! NL_M x = NL_D per cell by Gaussian elimination with partial pivoting, x over NL_D (selah_newton's fully implicit
   ! kernels, #17 2.2): in the exact-width instances (NW_EXACT, NW_W <= 14) every column and row unrolled by the
   ! preprocessor (#12 2.4's form; the last row has no entry to its right), in the classes 8 and 16 loops over the box's
   ! nc; the same operations in both.
   ! The NW_EXACT section is written by scripts/gen_newton_lu.py --width 14: edit the script, not the section.
#ifdef NW_EXACT
#if NW_W > 1
#define NL_L 1
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 2
#define NL_L 2
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 3
#define NL_L 3
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 4
#define NL_L 4
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 5
#define NL_L 5
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 6
#define NL_L 6
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 7
#define NL_L 7
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 8
#define NL_L 8
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 9
#define NL_L 9
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 10
#define NL_L 10
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 11
#define NL_L 11
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 12
#define NL_L 12
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W > 13
#define NL_L 13
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
#endif
#if NW_W == 14
   NL_D(14) = NL_D(14) / NL_M(14,14)
#endif
#if NW_W == 13
   NL_D(13) = NL_D(13) / NL_M(13,13)
#elif NW_W > 13
#define NL_R 13
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 12
   NL_D(12) = NL_D(12) / NL_M(12,12)
#elif NW_W > 12
#define NL_R 12
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 11
   NL_D(11) = NL_D(11) / NL_M(11,11)
#elif NW_W > 11
#define NL_R 11
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 10
   NL_D(10) = NL_D(10) / NL_M(10,10)
#elif NW_W > 10
#define NL_R 10
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 9
   NL_D(9) = NL_D(9) / NL_M(9,9)
#elif NW_W > 9
#define NL_R 9
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 8
   NL_D(8) = NL_D(8) / NL_M(8,8)
#elif NW_W > 8
#define NL_R 8
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 7
   NL_D(7) = NL_D(7) / NL_M(7,7)
#elif NW_W > 7
#define NL_R 7
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 6
   NL_D(6) = NL_D(6) / NL_M(6,6)
#elif NW_W > 6
#define NL_R 6
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 5
   NL_D(5) = NL_D(5) / NL_M(5,5)
#elif NW_W > 5
#define NL_R 5
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 4
   NL_D(4) = NL_D(4) / NL_M(4,4)
#elif NW_W > 4
#define NL_R 4
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 3
   NL_D(3) = NL_D(3) / NL_M(3,3)
#elif NW_W > 3
#define NL_R 3
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 2
   NL_D(2) = NL_D(2) / NL_M(2,2)
#elif NW_W > 2
#define NL_R 2
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#if NW_W == 1
   NL_D(1) = NL_D(1) / NL_M(1,1)
#elif NW_W > 1
#define NL_R 1
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
#endif
#else
   !$acc loop seq
   do l=1, NL_N - 1
#define NL_L l
#include "selah_kernel_newton_lu_col.INC"
#undef NL_L
   enddo
   !$acc loop seq
   do l=NL_N, 1, -1
#define NL_R l
#include "selah_kernel_newton_lu_row.INC"
#undef NL_R
   enddo
#endif
