do c=1, size(CONTROLLERS)
   name = CONTROLLERS(c)
   call run(name, accepted, rejected)
   print '(A12,2I10)', trim(name), accepted, rejected
enddo
call run('foodie', accepted, rejected)                       ! embedded_step_size: it only shrinks the step
print '(A12,2I10)', 'foodie', accepted, rejected
