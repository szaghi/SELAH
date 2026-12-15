print '(/,A)', 'fully implicit   stages order  fully-implicit  a(1,2)        coupled'
do s=1, size(FIRK_SCHEMES)                                      ! the fully implicit schemes (#17)
   bt = butcher(trim(FIRK_SCHEMES(s)))
   print '(A16,I6,I6,I16,F14.10,L9)', FIRK_SCHEMES(s), bt%stages, bt%order, &
         registers_needed(trim(FIRK_SCHEMES(s)), FORM_FULLY_IMPLICIT), bt%a(1,2), is_fully_implicit(bt)
enddo
