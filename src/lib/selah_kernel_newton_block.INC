   ! Loop of the block-diagonal Newton update of SELAH (selah_newton): at each cell, the components lo..hi of the
   ! nonlinear residual f = y - e - gam r, the matrix m = I - gam J (J the cell's block, jac(cell, v, w) = dR_v/dy_w),
   ! the solve m d = f by Gaussian elimination with partial pivoting, y = y - d, and the reduction dmax = max over the
   ! components of |d| / (atol + rtol |y|). nw_cell(v) is the element of component v of the cell (ia, ib, ic, id):
   ! the component dimension first or last (the box's layout), defined by the including procedure. nw_n is the loops'
   ! width: nw_w for an exact-width instance (#15 3.1: constant trip counts, the pivot row chosen by comparison so
   ! that every index of m and d is a constant once the loops are unrolled, and the block stays in registers), nc
   ! otherwise. The same operations in the same order in every instance: bitwise.
   !$acc parallel loop independent collapse(4) DEVICEVAR(y, e, r, jac) private(m, d, p, piv, t, pm, v, w, l) &
   !$acc reduction(max:dmax) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(4) DEVICEPTR(y, e, r, jac) private(m, d, p, piv, t, pm, v, w, l) reduction(max:dmax) SELAH_OMP_DEV
   do id=lod, hid
      do ic=loc, hic
         do ib=lob, hib
            do ia=loa, hia
               !$acc loop seq
               do v=1, NW_N
                  d(v) = y(NW_CELL(vlo + v - 1)) - e(NW_CELL(vlo + v - 1)) - gam * r(NW_CELL(vlo + v - 1))
                  !$acc loop seq
                  do w=1, NW_N
                     m(v,w) = -gam * jac(NW_CELL(vlo + v - 1), w)
                  enddo
                  m(v,v) = m(v,v) + 1._R_P
               enddo
               ! elimination with partial pivoting, the right-hand side d carried along
               !$acc loop seq
               do l=1, NW_N - 1
                  piv = l ; pm = abs(m(l,l)) ! pm = abs(m(piv,l)): the same choices as comparing with m(piv,l)
                  !$acc loop seq
                  do v=l + 1, NW_N
                     if (abs(m(v,l)) > pm) then
                        piv = v ; pm = abs(m(v,l))
                     endif
                  enddo
                  if (piv /= l) then
#ifdef NW_EXACT
                     !$acc loop seq
                     do v=l + 1, NW_N ! the row swapped chosen by comparison: constant indices once unrolled
                        if (v == piv) then
                           !$acc loop seq
                           do w=l, NW_N
                              t = m(l,w) ; m(l,w) = m(v,w) ; m(v,w) = t
                           enddo
                           t = d(l) ; d(l) = d(v) ; d(v) = t
                        endif
                     enddo
#else
                     !$acc loop seq
                     do w=l, NW_N
                        t = m(l,w) ; m(l,w) = m(piv,w) ; m(piv,w) = t
                     enddo
                     t = d(l) ; d(l) = d(piv) ; d(piv) = t
#endif
                  endif
                  !$acc loop seq
                  do v=l + 1, NW_N
                     p = m(v,l) / m(l,l)
                     !$acc loop seq
                     do w=l + 1, NW_N
                        m(v,w) = m(v,w) - p * m(l,w)
                     enddo
                     d(v) = d(v) - p * d(l)
                  enddo
               enddo
               !$acc loop seq
               do v=NW_N, 1, -1
                  t = d(v)
                  !$acc loop seq
                  do w=v + 1, NW_N
                     t = t - m(v,w) * d(w)
                  enddo
                  d(v) = t / m(v,v)
               enddo
               !$acc loop seq
               do v=1, NW_N
                  y(NW_CELL(vlo + v - 1)) = y(NW_CELL(vlo + v - 1)) - d(v)
                  dmax = max(dmax, abs(d(v)) / (atol + rtol * abs(y(NW_CELL(vlo + v - 1)))))
               enddo
            enddo
         enddo
      enddo
   enddo
