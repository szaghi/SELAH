print '(A)', 'scheme           stages  order  embedded  registers'
do s=1, size(PAIRS)
   bt = butcher(trim(PAIRS(s)))
   print '(A16,I7,I7,I10,I11)', PAIRS(s), bt%stages, bt%order, bt%embedded_order, &
         registers_needed(trim(PAIRS(s)), FORM_BUTCHER)
enddo
do s=1, size(IDC)
   bt = butcher(trim(IDC(s)))
   print '(A16,I7,I7,I10,I11)', IDC(s), bt%stages, bt%order, bt%embedded_order, &
         registers_needed(trim(IDC(s)), FORM_BUTCHER)
enddo
