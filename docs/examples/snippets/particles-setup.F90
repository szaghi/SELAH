bx = box_interior(LAYOUT_V_FIRST, 1_I4P, NI, 1_I4P, 1_I4P, 0_I4P, NB)
bp = box_range(lb=[1_I4P, 1_I4P], lo=[1_I4P, 1_I4P], hi=[6_I4P, NP], components=.true.) ! q, m do not evolve
call st%initialize(SCHEME, FORM_BUTCHER, lb=lbound(e), ub=ubound(e))
call sp%initialize_companion(st, lb=[1_I4P, 1_I4P], ub=[8_I4P, NP], components=.true.)
ns = st%stages()
allocate(h, mold=e) ; allocate(jk, mold=e) ; allocate(jall(1:1, 1:NI, 1:1, 1:1, 1:NB, 1:ns))
