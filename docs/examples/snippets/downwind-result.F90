print '(A,ES9.2)', 'dt = C dx, F~ on its stages:  largest one-step TV growth / TV0 =', growth(1)
print '(A,ES9.2)', 'dt = C dx, F on every stage:  largest one-step TV growth / TV0 =', growth(2)
if (growth(1) > 1.e-12_R_P) error stop 'downwind: the total variation grew with F~'
if (growth(2) <= 1.e-8_R_P) error stop 'downwind: no growth with F on every stage'
