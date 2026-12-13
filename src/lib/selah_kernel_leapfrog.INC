   ! Loop of the box kernel leapfrog of SELAH (selah_kernels_box): one leapfrog step with the Robert–Asselin–Williams
   ! filter, in place: w = h + 2 dt r; d = nu/2 (h - 2 q + w); h = q + alpha d; q = w + (alpha - 1) d (h: the filtered
   ! U^{n-1} on entry, the filtered U^n on exit; q: U^n on entry, the singly filtered U^{n+1} on exit). With
   ! SELAH_UNFILTERED (nu = 0): h = q; q = w, bitwise the plain leapfrog.
   ! Included unmasked, and once per layout with SELAH_ACTIVE the mask condition; SELAH_MASK_ARG adds the mask to the
   ! data clauses. Only the cells of the box are visited: dimension 1 innermost, the contiguous one.
#ifdef SELAH_UNFILTERED
   !$acc parallel loop independent collapse(5) DEVICEVAR(h, r, q SELAH_MASK_ARG) private(w) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(h, r, q SELAH_MASK_ARG) private(w) SELAH_OMP_DEV
#else
   !$acc parallel loop independent collapse(5) DEVICEVAR(h, r, q SELAH_MASK_ARG) private(w, d) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(h, r, q SELAH_MASK_ARG) private(w, d) SELAH_OMP_DEV
#endif
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
#ifdef SELAH_UNFILTERED
               !$omp simd private(w)
#else
               !$omp simd private(d, w)
#endif
#endif
               do i1=lo1, hi1
#ifdef SELAH_ACTIVE
                  if (SELAH_ACTIVE) then
#endif
                  w = h(i1,i2,i3,i4,i5) + two_dt * r(i1,i2,i3,i4,i5)
#ifdef SELAH_UNFILTERED
                  h(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5)
                  q(i1,i2,i3,i4,i5) = w
#else
                  d = half_nu * (h(i1,i2,i3,i4,i5) - 2._R_P * q(i1,i2,i3,i4,i5) + w)
                  h(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5) + alpha * d
                  q(i1,i2,i3,i4,i5) = w + am1 * d
#endif
#ifdef SELAH_ACTIVE
                  endif
#endif
               enddo
            enddo
         enddo
      enddo
   enddo
