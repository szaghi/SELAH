/* SELAH's box loops (#15 4.2): a host OpenMP build collapses the four outer loops and vectorises the contiguous one
   (an !$omp simd before it, inside #if !defined DEV_OAC && !defined DEV_OMP); a device build collapses all five. The
   reduction loops keep collapse(5) in every build: simd would reorder their sums. */
#if defined DEV_OAC || defined DEV_OMP
#   define SELAH_OMP_COLLAPSE collapse(5)
#else
#   define SELAH_OMP_COLLAPSE collapse(4)
#endif
