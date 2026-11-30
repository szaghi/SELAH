mask = -1._R_P
mask(:,:,:,:,4) = 1._R_P                                          ! block 4 is solid
call st%initialize(SCHEME, FORM_BUTCHER, lb=lbound(q), ub=ubound(q), masked_q=.true.) ! solid cells of a stage: q^n
