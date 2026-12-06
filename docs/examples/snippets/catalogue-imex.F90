print '(/,A)', 'imex pair        stages order  butcher  depth  low-storage  a_im(2,2)     additive'
do s=1, size(IMEX_SCHEMES)                                      ! the IMEX (additive) pairs (#13)
   bt = butcher(trim(IMEX_SCHEMES(s)))
   print '(A16,I6,I6,I9,I7,I13,F14.10,L9)', IMEX_SCHEMES(s), bt%stages, bt%order, &
         registers_needed(trim(IMEX_SCHEMES(s)), FORM_BUTCHER), imex_low_storage_depth(bt), &
         registers_needed(trim(IMEX_SCHEMES(s)), FORM_IMEX_LOW_STORAGE), bt%a_im(2,2), is_additive(bt)
enddo
