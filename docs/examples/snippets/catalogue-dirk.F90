print '(/,A)', 'implicit         stages order  butcher  a(1,1)        explicit'
do s=1, size(DIRK_SCHEMES)                                      ! the diagonally implicit schemes (#13)
   bt = butcher(trim(DIRK_SCHEMES(s)))
   print '(A16,I6,I6,I9,F14.10,L9)', DIRK_SCHEMES(s), bt%stages, bt%order, &
         registers_needed(trim(DIRK_SCHEMES(s)), FORM_BUTCHER), bt%a(1,1), is_explicit(bt)
enddo
