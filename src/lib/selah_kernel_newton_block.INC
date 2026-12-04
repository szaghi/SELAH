   ! Loop of the block-diagonal Newton update of SELAH (selah_newton): at each cell, the components lo..hi of the
   ! nonlinear residual f = y - e - gam r, the matrix m = I - gam J (J the cell's block, jac(cell, v, w) = dR_v/dy_w),
   ! the solve m d = f by Gaussian elimination with partial pivoting, y = y - d, and the reduction dmax = max over the
   ! components of |d| / (atol + rtol |y|). NW_CELL(v) is the element of component v of the cell (ia, ib, ic, id):
   ! the component dimension first or last (the box's layout), defined by the including procedure.
   !$acc parallel loop independent collapse(4) DEVICEVAR(y, e, r, jac) private(m, d, p, piv, t, v, w, l) &
   !$acc reduction(max:dmax)
   !$omp OMPLOOP collapse(4) DEVICEPTR(y, e, r, jac) private(m, d, p, piv, t, v, w, l) reduction(max:dmax)
   do id=lod, hid
      do ic=loc, hic
         do ib=lob, hib
            do ia=loa, hia
               !$acc loop seq
               do v=1, nc
                  d(v) = y(NW_CELL(vlo + v - 1)) - e(NW_CELL(vlo + v - 1)) - gam * r(NW_CELL(vlo + v - 1))
                  !$acc loop seq
                  do w=1, nc
                     m(v,w) = -gam * jac(NW_CELL(vlo + v - 1), w)
                  enddo
                  m(v,v) = m(v,v) + 1._R_P
               enddo
               ! elimination with partial pivoting, the right-hand side d carried along
               !$acc loop seq
               do l=1, nc - 1
                  piv = l
                  !$acc loop seq
                  do v=l + 1, nc
                     if (abs(m(v,l)) > abs(m(piv,l))) piv = v
                  enddo
                  if (piv /= l) then
                     !$acc loop seq
                     do w=l, nc
                        t = m(l,w) ; m(l,w) = m(piv,w) ; m(piv,w) = t
                     enddo
                     t = d(l) ; d(l) = d(piv) ; d(piv) = t
                  endif
                  !$acc loop seq
                  do v=l + 1, nc
                     p = m(v,l) / m(l,l)
                     !$acc loop seq
                     do w=l + 1, nc
                        m(v,w) = m(v,w) - p * m(l,w)
                     enddo
                     d(v) = d(v) - p * d(l)
                  enddo
               enddo
               !$acc loop seq
               do v=nc, 1, -1
                  t = d(v)
                  !$acc loop seq
                  do w=v + 1, nc
                     t = t - m(v,w) * d(w)
                  enddo
                  d(v) = t / m(v,v)
               enddo
               !$acc loop seq
               do v=1, nc
                  y(NW_CELL(vlo + v - 1)) = y(NW_CELL(vlo + v - 1)) - d(v)
                  dmax = max(dmax, abs(d(v)) / (atol + rtol * abs(y(NW_CELL(vlo + v - 1)))))
               enddo
            enddo
         enddo
      enddo
   enddo
