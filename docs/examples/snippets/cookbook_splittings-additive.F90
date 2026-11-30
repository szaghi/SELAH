type(additive_splitting) :: sp
integer(I4P)             :: s, m

print '(A)', 'scheme           substeps  order  a substep backward'
do s=1, size(ADDITIVE_SCHEMES)
   call sp%initialize(trim(ADDITIVE_SCHEMES(s)), reversible=.true.)
   print '(A15,I9,I7,L12)', ADDITIVE_SCHEMES(s), sp%substeps(), sp%order(), sp%backward()
enddo
call sp%initialize(SCHEME_YOSHIDA_4, reversible=.true.)
print '(/,A)', 'yoshida-4  substep  operator  fraction  starts at'
do m=1, sp%substeps()
   print '(I17,A10,2F10.4)', m, merge('flow ', 'field', sp%substep_operator(m) == OPERATOR_FLOW), &
         sp%substep_fraction(m), sp%substep_time(m)
enddo
