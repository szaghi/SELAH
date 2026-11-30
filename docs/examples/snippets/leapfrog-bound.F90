do s=1, 2                                                          ! a square wave, 400 steps
   do j=1, 2                                                       ! Courant numbers below and above the bound
      call st%initialize(trim(SCHEMES(s)), FORM_LEAPFROG, lb=lbound(q), ub=ubound(q))
      w(j) = merge(0.95_R_P, 2._R_P, j == 1) * st%imag_axis_bound()  ! omega dt of the fastest mode, 4 cells long
      call leapfrog_roots(leapfrog(trim(SCHEMES(s))), cmplx(0._R_P, w(j), R_P), a_phys, a_comp)
      amp(j,s) = max(abs(a_phys), abs(a_comp))                     ! the larger root of Williams's eq. (11)
      call initial(q, smooth=.false.)
      call advance(st, q, w(j) * DX, 400_I4P)
      grow(j,s) = maxval(abs(q(1,1:NI,1,1,:)))
      call st%destroy
   enddo
enddo
print '(A)', 'Courant number / bound:            0.95                     2'
print '(A)', '              largest |root|   max |q| at step 400   largest |root|   max |q| at step 400'
do s=1, 2
   print '(A12,2(F17.4,ES20.3E3))', SCHEMES(s), (amp(j,s), grow(j,s), j=1, 2)
enddo
