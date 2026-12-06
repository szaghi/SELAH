type(stepper)      :: st
type(box)          :: bx
real(R_P), target  :: q(1,1,1,1,1)
real(R_P), pointer :: ri(:,:,:,:,:)
integer(I4P)       :: mode, k

bx = box_interior(LAYOUT_V_FIRST, 1_I4P, 1_I4P, 1_I4P, 1_I4P, 0_I4P, 1_I4P)
q = 1._R_P
do mode=0, 2, 2                                      ! iterations=0: your solver; 2: fixed-point stages
   call st%initialize('ars-222', FORM_BUTCHER, lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=bx%hi, iterations=mode)
   print '(A,I0,A)', 'ars-222, iterations=', mode, ':'
   print '(A)', '  k   c^E     c^I     b^E     b^I     gamma   writes'
   call st%begin_step(bx, q)
   do k=1, st%stages()
      call st%begin_stage(k, bx, 1._R_P, q)
      ri => st%rhs_implicit_register()             ! associated inside every stage window of a pair
      if (.not. associated(ri)) error stop 'stages: a pair has an implicit residual register'
      print '(I3,5F8.4,3X,A)', k, st%stage_time(k), st%stage_time_implicit(k), st%stage_weight(k), &
            st%stage_weight_implicit(k), st%stage_gamma(k), &
            trim(merge('R^I  ', 'solve', st%stage_needs_residual(k))// &
                 merge(' R^E', '    ', st%stage_needs_explicit_residual(k)))
      call st%end_stage(k, bx, 1._R_P, q)
   enddo
enddo
call st%destroy
