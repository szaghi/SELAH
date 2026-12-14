print '(A)', 'the IDC schemes at dt = 1/8 and 1/16 (no estimate):'
do s=1, size(IDC)
   bt = butcher(trim(IDC(s)))
   e1 = fixed(trim(IDC(s)), 8_I4P) ; e2 = fixed(trim(IDC(s)), 16_I4P)
   print '(2X,A16,A,2ES10.2,A,F6.2)', IDC(s), ' errors', e1, e2, ', observed order', log(e1 / e2) / log(2._R_P)
   if (abs(log(e1 / e2) / log(2._R_P) - bt%order) > 0.3_R_P) error stop 'extrapolation: IDC order off'
enddo
