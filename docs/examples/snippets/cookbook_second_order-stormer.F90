character(9), parameter :: NAMES(6) = [character(9) :: 'stormer-2', 'stormer-4', 'stormer-8', &
                                                       'cowell-2', 'cowell-4', 'cowell-8']
real(R_P), allocatable  :: wt(:)
real(R_P)               :: w
integer(I4P)            :: s, n, order

w = 2._R_P / DX * sin(PI2 / 2._R_P * DX)
print '(A,I3)', ' k-step schemes available: k = 1 ..', STORMER_MAX_STEPS
print '(A)', ' scheme     order   steps   evaluations   error to t = 1'
do s=1, size(NAMES)
   call stormer_weights(trim(NAMES(s)), wt, order)               ! the weights and the order
   do n=64, 256, 64
      call stormer_row(NAMES(s), order, n, wave_stormer(trim(NAMES(s)), n, w))
   enddo
enddo
