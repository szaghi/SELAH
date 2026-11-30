real(R_P), parameter  :: OMEGA=100._R_P, LAMBDA=1000._R_P   ! your fastest oscillation and fastest decay
type(butcher_tableau) :: bt
type(leapfrog_filter) :: lf
type(stepper)         :: st
real(R_P)             :: bi, br
integer(I4P)          :: s
character(14)         :: label

print '(A)', 'scheme          imag bound  real bound   dt_max, oscillation   dt_max, decay   stepper agrees'
do s=1, size(RK_SCHEMES)                                       ! the free functions, on the tableau
   bt = butcher(trim(RK_SCHEMES(s)))
   bi = imag_axis_bound(bt) ; br = real_axis_bound(bt)
   call st%initialize(trim(RK_SCHEMES(s)), FORM_BUTCHER, lb=[1], ub=[1], components=.false.)
   label = RK_SCHEMES(s)
   print '(A14,2F12.4,ES22.3,ES16.3,L10)', label, bi, br, bi / OMEGA, br / LAMBDA, &
         st%imag_axis_bound() == bi .and. st%real_axis_bound() == br
   call st%destroy
enddo
do s=1, size(LEAPFROG_SCHEMES)                                 ! the leapfrog's bounds are its filter's
   lf = leapfrog(trim(LEAPFROG_SCHEMES(s)))
   bi = leapfrog_imag_axis_bound(lf) ; br = leapfrog_real_axis_bound(lf)
   call st%initialize(trim(LEAPFROG_SCHEMES(s)), FORM_LEAPFROG, lb=[1], ub=[1], components=.false.)
   label = LEAPFROG_SCHEMES(s)
   print '(A14,2F12.4,ES22.3,ES16.3,L10)', label, bi, br, bi / OMEGA, br / LAMBDA, &
         st%imag_axis_bound() == bi .and. st%real_axis_bound() == br
   call st%destroy
enddo
lf = leapfrog_filter(nu=0.1_R_P, alpha=1._R_P)                 ! a filter of your own: Robert–Asselin, nu = 0.1
bi = leapfrog_imag_axis_bound(lf) ; br = leapfrog_real_axis_bound(lf)
call st%initialize(SCHEME_LEAPFROG, FORM_LEAPFROG, lb=[1], ub=[1], components=.false., nu=lf%nu, alpha=lf%alpha)
label = 'RA, nu = 0.1'
print '(A14,2F12.4,ES22.3,ES16.3,L10)', label, bi, br, bi / OMEGA, br / LAMBDA, &
      st%imag_axis_bound() == bi .and. st%real_axis_bound() == br
call st%destroy
