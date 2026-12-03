call rk%initialize(SCHEME_SSP_33, FORM_SHU_OSHER_2R, lb=[0], ub=[NC+1], components=.false.)
do j=st%history_levels(), 1, -1
   call st%history_view(h, j)
   call residual(q, t, h)                                     ! R(t^m, U^m) into the level it will be
   call advance(rk, q, t, 1)
enddo
call st%resume_history(DT)
call rk%destroy
