/* SELAH's box loops (#15 4.2): a host OpenMP build collapses the four outer loops and vectorises the contiguous one
   (an !$omp simd before it, inside #if !defined DEV_OAC && !defined DEV_OMP); a device build collapses all five. The
   reduction loops keep collapse(5) in every build: simd would reorder their sums. */
#if defined DEV_OAC || defined DEV_OMP
#   define SELAH_OMP_COLLAPSE collapse(5)
#else
#   define SELAH_OMP_COLLAPSE collapse(4)
#endif
/* Where a box's kernels run and on which queue (#15 4.3, D7; 5.1, D6): the box's on_device and queue. A host build
   has neither clause; OpenMP offload stays synchronous (D7). */
#if defined DEV_OAC
#   define SELAH_ACC_DEV if(bx%on_device) async(bx%queue)
#else
#   define SELAH_ACC_DEV
#endif
#if defined DEV_OMP
#   define SELAH_OMP_DEV if(target: bx%on_device)
#else
#   define SELAH_OMP_DEV
#endif
