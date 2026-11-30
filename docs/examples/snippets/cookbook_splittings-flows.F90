do m=1, sc%flows                                            ! flow 1 first
   select case(sc%partition(m))
   case(1) ; x = x + sc%coefficient(m) * h * v              ! exact: x' = v does not depend on x
   case(2) ; v = v - sc%coefficient(m) * h * x              ! exact: v' = -x does not depend on v
   endselect
enddo
