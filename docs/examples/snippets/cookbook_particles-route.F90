type(stepper) :: st
integer(I4P)  :: s

print '(A)', 'scheme          stage currents   largest omega dt'
do s=1, size(RK_SCHEMES)
   call st%initialize(trim(RK_SCHEMES(s)), FORM_BUTCHER, lb=[1, 1], ub=[8, 1], components=.true.)
   print '(A16,L10,F18.4)', RK_SCHEMES(s), st%stage_current_admissible(), st%imag_axis_bound()
   call st%destroy
enddo
