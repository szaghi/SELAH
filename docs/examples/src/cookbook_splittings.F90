!run splittings-own cookbook_splittings own
!run splittings-additive cookbook_splittings additive
!run -s splittings-refused cookbook_splittings refused
program cookbook_splittings
!< Cookbook, splittings: a composition of your own from its half sequence, driven by hand on the oscillator; the
!< additive compositions, which run a substep backward and the clock of each operator.
use selah
implicit none
character(16) :: recipe

call get_command_argument(1, recipe)
select case(trim(recipe))
case('own')      ; call own
case('additive') ; call additive
case('refused')  ; call refused
case default     ; error stop 'usage: cookbook_splittings own|additive|refused'
endselect

contains
   subroutine own
   !< Suzuki's fivefold Strang, S(p h) S(p h) S((1 - 4p) h) S(p h) S(p h), p = 1/(4 - 4^(1/3)), against strang and
   !< blanes-moan-s6; each flow exact on x' = v (partition 1) and v' = -x (partition 2).
   !region own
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
   !endregion own
   endsubroutine own

   function oscillate(sc, nsteps) result(err)
   !< nsteps steps to t = 1 from (x, v) = (0, 1); the error against (sin t, cos t).
   type(splitting_composition), intent(in) :: sc
   integer(I4P),                intent(in) :: nsteps
   real(R_P)                               :: err
   real(R_P)                               :: x, v, h
   integer(I4P)                            :: step, m

   x = 0._R_P ; v = 1._R_P ; h = 1._R_P / nsteps
   do step=1, nsteps
      !region flows
      do m=1, sc%flows                                            ! flow 1 first
         select case(sc%partition(m))
         case(1) ; x = x + sc%coefficient(m) * h * v              ! exact: x' = v does not depend on x
         case(2) ; v = v - sc%coefficient(m) * h * x              ! exact: v' = -x does not depend on v
         endselect
      enddo
      !endregion flows
   enddo
   err = max(abs(x - sin(1._R_P)), abs(v - cos(1._R_P)))
   endfunction oscillate

   subroutine additive
   !< Every additive composition (both operators declared reversible, so that none is refused), and the substeps of
   !< yoshida-4: its operator, its fraction, the time it starts at (the same operator's fractions before it).
   !region additive
   type(additive_splitting) :: sp
   integer(I4P)             :: s, m

   print '(A)', 'scheme           substeps  order  a substep backward'
   do s=1, size(ADDITIVE_SCHEMES)
      call sp%initialize(trim(ADDITIVE_SCHEMES(s)), reversible=.true.)
      print '(A15,I9,I7,L12)', ADDITIVE_SCHEMES(s), sp%substeps(), sp%order(), sp%backward()
   enddo
   call sp%initialize(SCHEME_YOSHIDA_4, reversible=.true.)
   print '(/,A)', 'yoshida-4  substep  operator  fraction  starts at'
   do m=1, sp%substeps()
      print '(I17,A10,2F10.4)', m, merge('flow ', 'field', sp%substep_operator(m) == OPERATOR_FLOW), &
            sp%substep_fraction(m), sp%substep_time(m)
   enddo
   !endregion additive
   endsubroutine additive

   subroutine refused
   !< An irreversible flow (cooling, an upwind field step) in a composition with a backward substep: refused.
   !region refused
   type(additive_splitting) :: sp

   call sp%initialize(SCHEME_BLANES_MOAN_S6)                      ! reversible= not given: .false.
   !endregion refused
   endsubroutine refused
endprogram cookbook_splittings
