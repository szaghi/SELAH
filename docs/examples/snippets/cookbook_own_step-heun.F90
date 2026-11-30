do step=1, nsteps                                           ! ssp-22: u = y + dt F(y); y = (y + u + dt F(u)) / 2
   call selah_copy(y, u)
   call selah_axpy(dt, f(y), u)
   call selah_axpy(dt, f(u), u)
   call selah_lincomb(0.5_R_P, u, 0.5_R_P, y)               ! y = 0.5 u + 0.5 y
enddo
