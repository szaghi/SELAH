r2 = shu_osher_2r_form(stages=4, a=[0._R_P, 0._R_P, 2._R_P/3, 0._R_P], b=[1._R_P, 1._R_P, 1._R_P/3, 1._R_P], &
                       c=[0.5_R_P, 0.5_R_P, 1._R_P/6, 0.5_R_P])  ! the SSP(4,3) of the forms recipe
do step=1, nsteps
   call selah_copy(y, y0)                                   ! u^n: the second register
   do k=1, r2%stages
      r = f(y)                                              ! the residual of the current stage, y itself
      call selah_shu_osher_2r_stage(dt, r2%a(k), r2%b(k), r2%c(k), y0, r, y)
   enddo
enddo
