type(splitting_composition) :: sc(3)
character(16)               :: names(3) = [character(16) :: 'strang', 'suzuki (own)', 'blanes-moan-s6']
real(R_P)                   :: p, err(3)
integer(I4P)                :: s, l

p = 1._R_P / (4._R_P - 4._R_P**(1._R_P/3._R_P))
sc(1) = splitting(SCHEME_STRANG)
sc(2) = palindrome(first=1, half=[p/2, p, p, p, (1 - 3*p)/2, 1 - 4*p], order=4)  ! up to the middle flow
sc(3) = splitting(SCHEME_BLANES_MOAN_S6)
print '(A)', 'composition     flows  order  sum of fractions 1, 2   error, 8 steps  16 steps  observed order'
do s=1, 3
   do l=1, 2
      err(l) = oscillate(sc(s), 8 * l)
   enddo
   print '(A16,I5,I7,2F10.4,ES17.2,ES10.2,F9.2)', names(s), sc(s)%flows, sc(s)%order, &
         sum(sc(s)%coefficient, mask=sc(s)%partition == 1), sum(sc(s)%coefficient, mask=sc(s)%partition == 2), &
         err(1:2), log(err(1) / err(2)) / log(2._R_P)
enddo
