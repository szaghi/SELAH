!< SELAH test: the splitting schemes.
program selah_test_splittings
!< SELAH test: the splitting schemes.
!<
!< For every scheme: each partition's coefficients sum to 1, the composition is a palindrome and alternates the
!< partitions. In R8P builds, the observed order on two separable problems q' = p, p' = -V'(q), with exact sub-flows
!< (drift q += c dt p, kick p -= c dt V'(q)), reaches the declared order, with either partition first: the harmonic
!< oscillator (V = q²/2, exact solution) and the pendulum (V = -cos q, reference by the classic RK4 at 40000 steps in
!< QP).
!<
!< ADAM's Blanes–Moan loop (szaghi/adam#134, `integrate_blanesmoan` at ADAM ba801226; SELAH #3), rebuilt from SELAH's
!< coefficients: nc pairs (partition 2 += b_s dt R_2, then partition 1 += a_s dt R_1) with b_nc = 0, the first half of
!< the palindrome run b first. Its sums are not 1 (sum b = 1/2, sum a = 0.6097 / 0.1372) and its error does not decrease
!< with the step: the defect is checked as such, beside SELAH's composition on the same problem.
use penf, only : I4P, R8P
use selah_kind_parameters, only : R_P
use selah_splittings
use selah_test_tools, only : QP, TOL_COEF, check, failures, observed_orders
use selah_vv_cases
implicit none
integer                     :: u_ord   !< Report file (SELAH_VV_DIR): splitting-orders.dat.
type(splitting_composition) :: sc
character(:), allocatable   :: name ! not associate(name=>trim(...)): gfortran 15.1-16.2 frees that temporary
                                    ! twice in a loop (a reduced reproducer is in the night log of 2026-11-17)
integer(I4P)                :: s, i

if (vv_report()) call vv_open('splitting-orders.dat', u_ord, &
                              'scheme first problem(1 oscillator, 2 pendulum) steps error, 4 halvings')
do s=1, size(SPLITTING_SCHEMES)
   sc = splitting(SPLITTING_SCHEMES(s))
   name = trim(SPLITTING_SCHEMES(s))
   print '(A)', name//':'
   call check(sc%flows > 0 .and. sc%order >= 2, name//': known, order declared')
   call check(abs(sum(sc%coefficient, mask=sc%partition==1) - 1._R_P) <= TOL_COEF, name//': partition 1 sums to 1')
   call check(abs(sum(sc%coefficient, mask=sc%partition==2) - 1._R_P) <= TOL_COEF, name//': partition 2 sums to 1')
   call check(all(sc%coefficient == sc%coefficient(sc%flows:1:-1)) .and. &
              all(sc%partition == sc%partition(sc%flows:1:-1)), name//': palindrome')
   call check(all([(sc%partition(i) /= sc%partition(i+1), i=1, sc%flows-1)]), name//': partitions alternate')
#if defined _R_P_IS_R4P
   print '(A)', '  skip  '//name//': observed order (R4P coefficients cannot show the order of the exact ones)'
#else
   call check_orders(name, sc%order)
#endif
enddo
if (vv_report()) close(u_ord)
#if !defined _R_P_IS_R4P
call check_adam_loop(SCHEME_BLANES_MOAN_S6,  0.6096884778767497_R8P)
call check_adam_loop(SCHEME_BLANES_MOAN_S10, 0.1372372207456551_R8P)
#endif
sc = splitting('no-such-scheme')
call check(sc%flows == 0, 'unknown name: 0 flows')

if (failures > 0) error stop 'selah_test_splittings: failed'
print '(A)', 'selah_test_splittings: ok'

contains
   subroutine check_adam_loop(name, sum_a)
   !< ADAM's half-composition of `name`: sum b = 1/2, sum a = `sum_a` (to 1e-12), observed order <= 0.2 on the harmonic
   !< oscillator with partition 1 = drift; SELAH's composition of the same scheme keeps its order there.
   character(*), intent(in) :: name  !< Blanes–Moan scheme.
   real(R8P),    intent(in) :: sum_a !< ADAM's sum of a (notes/integrators-adam-move-check.txt).
   type(splitting_composition) :: full, adam
   real(R8P)    :: errors(4), orders(3)
   integer(I4P) :: nc, s, k, n0

   full = splitting(name, first=1_I4P)
   nc = ((full%flows + 1_I4P) / 2_I4P + 1_I4P) / 2_I4P ! a's in the half sequence a1 b1 ... a_nc
   adam%flows = 2_I4P * nc
   adam%order = 0_I4P
   allocate(adam%partition(adam%flows), adam%coefficient(adam%flows))
   do s=1, nc
      adam%partition(2*s-1) = 2_I4P ! B (the kick) first, with b_s; b_nc = 0
      adam%coefficient(2*s-1) = merge(full%coefficient(2*s), 0._R_P, s < nc)
      adam%partition(2*s) = 1_I4P   ! then D (the drift), with a_s
      adam%coefficient(2*s) = full%coefficient(2*s-1)
   enddo
   call check(abs(sum(adam%coefficient, mask=adam%partition==2) - 0.5_R_P) <= 1.e-12_R_P, &
              name//' as ADAM ran it: sum b = 1/2')
   call check(abs(real(sum(adam%coefficient, mask=adam%partition==1), R8P) - sum_a) <= 1.e-12_R8P, &
              name//' as ADAM ran it: sum a as computed in 80 digits')
   do k=1, 4
      errors(k) = error_at_one(adam, 1_I4P, 8_I4P * 2_I4P**(k-1))
   enddo
   orders = observed_orders(errors)
   print '(A,3F7.3,A,ES9.2)', '        '//name//' as ADAM ran it: observed orders', orders, '  finest error', errors(4)
   call check(maxval(abs(orders)) <= 0.2_R8P, name//' as ADAM ran it: no order (the step is not consistent)')
   n0 = merge(2_I4P, 8_I4P, full%order >= 6) ! the steps of check_orders: order 6 starts coarser, above the R8P floor
   do k=1, 4
      errors(k) = error_at_one(full, 1_I4P, n0 * 2_I4P**(k-1))
   enddo
   orders = observed_orders(errors)
   call check(orders(3) >= real(full%order, R8P) - 0.2_R8P, name//' as SELAH runs it: its order on the same problem')
   endsubroutine check_adam_loop

   subroutine check_orders(name, p)
   !< Observed order with partition 1 = drift and with partition 1 = kick, on both problems.
   character(*), intent(in) :: name !< Scheme name.
   integer(I4P), intent(in) :: p    !< Declared order.
   type(splitting_composition) :: sc
   real(R8P)    :: errors(4), orders(3)
   integer(I4P) :: problem, first, k, n0
   character(1) :: tag(2) = ['1', '2']

   n0 = merge(2_I4P, 8_I4P, p >= 6)   ! order 6 reaches the R8P floor sooner: its finest step (16 per unit time) keeps
                                      ! the error near 1e-13, above the rounding of an R8P-only build (nvfortran)
   do first=1, 2
      sc = splitting(name, first=first)
      do problem=1, 2
         do k=1, 4
            errors(k) = error_at_one(sc, problem, n0 * 2_I4P**(k-1))
         enddo
         orders = observed_orders(errors)
         if (vv_report()) write(u_ord, '(A,2I3,4(I5,ES14.6))') name, first, problem, (n0 * 2**(k-1), errors(k), k=1, 4)
         print '(A,I1,A,I1,A,3F7.3,A,ES9.2)', '        '//name//' first=', first, ' problem ', problem, &
                                             ' observed orders:', orders, '  finest error', errors(4)
         call check(orders(3) >= real(p, R8P) - 0.2_R8P, &
                    name//': observed order, first partition '//tag(first)//', problem '//tag(problem))
      enddo
   enddo
   endsubroutine check_orders

   function error_at_one(sc, problem, n) result(err)
   !< |(q, p)(1) - reference| after n steps of the composition; partition 1 = drift, 2 = kick.
   type(splitting_composition), intent(in) :: sc      !< Composition.
   integer(I4P),                intent(in) :: problem !< 1: harmonic oscillator, 2: pendulum.
   integer(I4P),                intent(in) :: n       !< Steps.
   real(R8P)                               :: err     !< Error at t = 1.
   real(QP)                                :: q, pm, dt, qr, pr
   integer(I4P)                            :: step, m

   dt = 1._QP / real(n, QP)
   q = 1._QP ; pm = 0._QP
   do step=1, n
      do m=1, sc%flows
         if (sc%partition(m) == 1) then
            q = q + real(sc%coefficient(m), QP) * dt * pm
         else
            pm = pm - real(sc%coefficient(m), QP) * dt * dvdq(problem, q)
         endif
      enddo
   enddo
   call reference(problem, qr, pr)
   err = real(sqrt((q - qr)**2 + (pm - pr)**2), R8P)
   endfunction error_at_one

   pure function dvdq(problem, q) result(d)
   !< V'(q): q (harmonic) or sin q (pendulum).
   integer(I4P), intent(in) :: problem !< Problem.
   real(QP),     intent(in) :: q       !< Position.
   real(QP)                 :: d       !< V'(q).

   d = merge(q, sin(q), problem == 1)
   endfunction dvdq

   subroutine reference(problem, qr, pr)
   !< (q, p)(1) from (1, 0): exact for the oscillator, classic RK4 at 40000 steps in QP for the pendulum.
   integer(I4P), intent(in)  :: problem !< Problem.
   real(QP),     intent(out) :: qr, pr  !< Reference state.
   real(QP)                  :: h, k1q, k1p, k2q, k2p, k3q, k3p, k4q, k4p
   integer(I4P)              :: step

   if (problem == 1) then
      qr = cos(1._QP) ; pr = -sin(1._QP)
      return
   endif
   h = 1._QP / 40000._QP
   qr = 1._QP ; pr = 0._QP
   do step=1, 40000
      k1q = pr                  ; k1p = -sin(qr)
      k2q = pr + 0.5_QP*h*k1p   ; k2p = -sin(qr + 0.5_QP*h*k1q)
      k3q = pr + 0.5_QP*h*k2p   ; k3p = -sin(qr + 0.5_QP*h*k2q)
      k4q = pr + h*k3p          ; k4p = -sin(qr + h*k3q)
      qr = qr + h/6._QP * (k1q + 2._QP*k2q + 2._QP*k3q + k4q)
      pr = pr + h/6._QP * (k1p + 2._QP*k2p + 2._QP*k3p + k4p)
   enddo
   endsubroutine reference
endprogram selah_test_splittings
