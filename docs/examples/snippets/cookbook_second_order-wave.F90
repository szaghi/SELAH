real(R_P)               :: w
integer(I4P)            :: n

w = 2._R_P / DX * sin(PI2 / 2._R_P * DX)
print '(A)', ' form            steps   evaluations   error to t = 1'
do n=32, 96, 16
   call wave_row(' Nystrom rkn-64 ', n, 6 * n, wave_nystrom(n, w))
enddo
do n=32, 96, 16
   call wave_row(' first order b6 ', n, 7 * n, wave_first_order(n, w))
enddo
