do s=1, size(DW)
   call st%initialize(trim(DW(s)), FORM_BUTCHER, lb=lbound(q), ub=ubound(q))
   print '(A16,A,L2,A,*(L2))', DW(s), ' requires_downwind()', st%requires_downwind(), &
         ';  stage_residual_is_downwind(k)', [(st%stage_residual_is_downwind(k), k=1, st%stages())]
   print '(A16,A,F12.9,A,L2)', '', ' ssp_coefficient() =', st%ssp_coefficient(), &  ! C with F~ on those stages
         ';  one sign per column:', one_sign_columns(st%bt)
   call st%destroy
enddo
