!< SELAH, L2: commutator-free Magnus integrators for linear non-autonomous systems y' = A(t) y.

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):

module selah_magnus
!< SELAH, L2: commutator-free Magnus integrators for linear non-autonomous systems y' = A(t) y.
!<
!< A commutator-free Magnus (CF) scheme advances y' = A(t) y by a product of exponentials of combinations of A at the
!< K Gauss nodes of the step (#6; notes/magnus.md):
!<
!<     y^{n+1} = exp(B_J) ... exp(B_1) y^n,   B_j = h sum_k a_jk A(t^n + c_k h),   B_1 applied first.
!<
!< The catalogue (MAGNUS_SCHEMES): of order 4, every exponential forward in time, `cf4-2` (Blanes & Moan 2006,
!< Thalhammer 2006: 2 exponentials, 2 nodes), `cf4-3opt` (Alvermann & Fehske 2011's CF4:3Opt: 3, 3) and `cf4-4`
!< (Blanes, Casas & Thalhammer 2017: 4, 3); of order 6, `cf6-5` (Alvermann & Fehske's CF6:5: 5, 3), `cf6-5b` (Blanes &
!< Moan's psi_5^[6]: 5, 3) and `cf6-5opt` (CF6:5Opt: 5, 4); of order 8, `cf8-11` (CF8:11: 11, 4). The schemes of
!< order 6 and 8 have an exponential backwards in time (a_j < 0): for reversible problems. notes/magnus-check.py
!< checks every word of the Dyson series up to the order, in 80 digits, on this Gauss-node form, and writes the
!< 40-digit coefficients below.
!<
!< `magnus_stepper` is driven by its caller through requests (as `newton_krylov`): `begin_step(bx, h, q)`, then while
!< `request()` is not MAGNUS_DONE the caller answers it and calls `advance(bx)`:
!<
!<+ MAGNUS_NODE (K times, k = `node()`): A at t^n + `node_time(k)` h; with the dense action, its block per cell into
!<  `block_register()`, blk(cell, v, w) = A_vw, the components v, w of the box (first or last, as the box's layout);
!<+ MAGNUS_APPLY (the Krylov action): `apply_out()` = sum_k `weight(j, k)` A(t^n + c_k h) `apply_in()`, j =
!<  `exponential()`: the caller's operator, its halo exchange included;
!<+ MAGNUS_REDUCE (the Krylov action): sum `sums(1:nsums)` over the boxes and ranks;
!<+ MAGNUS_ACTION (the caller's action, J times, j = `exponential()`): q <- exp(h sum_k `weight(j, k)` A_k) q in place.
!<
!< Three actions of the exponential (D2 of #6: D, then C, and A): MAGNUS_DENSE, a block of ncomp x ncomp per cell
!< (ncomp <= 16, as `newton_solver`'s blocks): every exponential of a cell is made and applied in one kernel, by the
!< diagonal Pade approximant of degree 3, 5, 7 or 9 from the block's norm (Higham's backward-error thresholds, #12) with
!< scaling and squaring (selah_magnus_expm.INC), orthogonal for a
!< skew-symmetric block, so the 2-norm of a skew-symmetric system is kept to rounding; MAGNUS_KRYLOV, for an operator
!< that couples the cells: Arnoldi on the exponential's operator M_j, classical Gram-Schmidt with one fused reduction
!< per iteration (a second pass when the new vector keeps less than a tenth of its norm, as `newton_krylov`), exp(tau h
!< H_m) on the host by the same Pade approximant, Saad's estimate h h_{m+1,m} |[exp(tau h H_m)]_{m,1}| against tol tau
!< (relative to ||q||): the space grows to m (<= 16), then the sub-step tau shrinks on the same space; with `skew`, the
!< Lanczos structure is imposed on H_m (exp(tau h H_m) orthogonal: the norm kept to the basis' orthogonality); and
!< MAGNUS_CALLER, the caller's own. No global sum is done: the library is per box and per rank. Fields of rank 5 (lower ranks through their rank-5 view); every array device
!< resident in a device build.
use penf, only : I4P, R8P
use selah_kind_parameters, only : R_P
use selah_box, only : box, LAYOUT_V_LAST, box_wait, box_wait_all, box_device_only
use fundal, only : dev_alloc, dev_free, dev_assign_to_device, dev_memcpy_to_device
implicit none
private
public :: magnus_scheme, magnus, magnus_stepper, MAGNUS_SCHEMES
public :: MAGNUS_DENSE, MAGNUS_KRYLOV, MAGNUS_CALLER, MAGNUS_MAX_BLOCK, MAGNUS_MAX_KRYLOV
public :: MAGNUS_DONE, MAGNUS_NODE, MAGNUS_APPLY, MAGNUS_REDUCE, MAGNUS_ACTION

character(*), parameter :: MAGNUS_SCHEMES(7) = [character(8) :: 'cf4-2', 'cf4-3opt', 'cf4-4', 'cf6-5', 'cf6-5b', &
                                                  'cf6-5opt', 'cf8-11'] !< The catalogue.
integer(I4P), parameter :: MAGNUS_MAX_BLOCK = 16_I4P !< The dense action's largest block.
integer(I4P), parameter :: MAGNUS_MAX_KRYLOV = 16_I4P !< The Krylov action's largest space m.
integer(I4P), parameter :: MAGNUS_DENSE     = 1_I4P  !< The exponentials per cell, dense.
integer(I4P), parameter :: MAGNUS_KRYLOV    = 2_I4P  !< The exponentials' action by Arnoldi (Lanczos), coupled operators.
integer(I4P), parameter :: MAGNUS_CALLER    = 3_I4P  !< The exponentials' action by the caller.
integer(I4P), parameter :: MAGNUS_DONE      = 0_I4P  !< The step is done: q is y^{n+1}.
integer(I4P), parameter :: MAGNUS_NODE      = 1_I4P  !< A at node k = node().
integer(I4P), parameter :: MAGNUS_APPLY     = 2_I4P  !< apply_out() = sum_k a_jk A(t_k) apply_in(), j = exponential().
integer(I4P), parameter :: MAGNUS_REDUCE    = 3_I4P  !< Sum sums(1:nsums) over the boxes and ranks.
integer(I4P), parameter :: MAGNUS_ACTION    = 4_I4P  !< The caller applies exponential j = exponential() to q.

! the Krylov action's states (what the pending request is for)
integer(I4P), parameter :: K_IDLE = 0_I4P, K_NORM = 1_I4P, K_APPLY = 2_I4P, K_CGS1 = 3_I4P, K_CGS2 = 4_I4P

! the diagonal Pade approximants of degree m = 3, 5, 7, 9 (#12 2.1): b_j = (2m - j)! m! / ((2m)! j! (m - j)!), b_0 = 1
! and b_1 = 1/2 for every m; the degree is the smallest whose backward-error threshold theta_m (Higham 2005, recomputed
! for the unit roundoff of R8P and of R4P by notes/magnus-expm-theta.py) holds ||X||_1, else 9 with X scaled to theta_9
integer,   parameter :: MX_MAX = 16
real(R_P), parameter :: MX_THETA3 = merge(1.495585217958292e-2_R_P, 4.258730034898e-1_R_P, R_P == R8P)
real(R_P), parameter :: MX_THETA5 = merge(2.539398330063230e-1_R_P, 1.880152698534_R_P, R_P == R8P)
real(R_P), parameter :: MX_THETA7 = merge(9.504178996162932e-1_R_P, 3.925724846433_R_P, R_P == R8P)
real(R_P), parameter :: MX_THETA9 = merge(2.097847961257068_R_P, 6.249156334514_R_P, R_P == R8P)
real(R_P), parameter :: MX_P3(2:3) = [1._R_P / 10._R_P, 1._R_P / 120._R_P]
real(R_P), parameter :: MX_P5(2:5) = [1._R_P / 9._R_P, 1._R_P / 72._R_P, 1._R_P / 1008._R_P, 1._R_P / 30240._R_P]
real(R_P), parameter :: MX_P7(2:7) = [3._R_P / 26._R_P, 5._R_P / 312._R_P, 5._R_P / 3432._R_P, 1._R_P / 11440._R_P, &
                                      1._R_P / 308880._R_P, 1._R_P / 17297280._R_P]
real(R_P), parameter :: MX_P9(2:9) = [2._R_P / 17._R_P, 7._R_P / 408._R_P, 7._R_P / 4080._R_P, 1._R_P / 8160._R_P, &
                                      1._R_P / 159120._R_P, 1._R_P / 4455360._R_P, 1._R_P / 196035840._R_P, &
                                      1._R_P / 17643225600._R_P]

type :: magnus_scheme
   !< A commutator-free Magnus scheme.
   character(16)          :: name = ''          !< Name.
   integer(I4P)           :: order = 0_I4P      !< Order (0: unknown name).
   integer(I4P)           :: k = 0_I4P          !< Gauss nodes K.
   integer(I4P)           :: j = 0_I4P          !< Exponentials J.
   real(R_P), allocatable :: c(:)               !< The nodes, fractions of the step.
   real(R_P), allocatable :: a(:,:)             !< a(j, k): exponential j's weight of A at node k (j = 1 first applied).
endtype magnus_scheme

type :: magnus_stepper
   !< A commutator-free Magnus scheme driven by requests.
   type(magnus_scheme)    :: ms                          !< The scheme.
   integer(I4P)           :: action = MAGNUS_DENSE       !< MAGNUS_DENSE, MAGNUS_KRYLOV or MAGNUS_CALLER.
   integer(I4P)           :: ncomp = 0_I4P               !< The dense action's block size.
   integer(I4P)           :: m = MAGNUS_MAX_KRYLOV       !< The Krylov action's largest space.
   real(R_P)              :: tol = 0._R_P                !< The Krylov action's error per unit step, relative to ||q||.
   logical                :: skew = .false.              !< The operator is skew-symmetric: the Lanczos structure imposed.
   integer(I4P)           :: krylov = 0_I4P              !< Krylov iterations of the step.
   integer(I4P)           :: reductions = 0_I4P          !< Reductions asked in the step.
   integer(I4P)           :: reorthogonalisations = 0_I4P !< Second Gram-Schmidt passes of the step.
   integer(I4P)           :: applications = 0_I4P        !< Operator applications asked in the step.
   integer(I4P)           :: substeps = 0_I4P            !< Krylov sub-steps of the step (J at least).
   real(R_P)              :: sums(MAGNUS_MAX_KRYLOV + 2) = 0._R_P !< MAGNUS_REDUCE: the partial sums to reduce.
   integer(I4P)           :: nsums = 0_I4P               !< How many.
   integer(I4P)           :: state = K_IDLE              !< The Krylov action's state.
   integer(I4P)           :: i_kry = 0_I4P               !< The Krylov iteration within the sub-step.
   real(R_P)              :: beta = 0._R_P               !< ||q|| at the sub-step's start.
   real(R_P)              :: tdone = 0._R_P              !< The fraction of the active exponential done.
   real(R_P)              :: ww = 0._R_P                 !< w.w of the current iteration.
   real(R_P)              :: hm(MAGNUS_MAX_KRYLOV + 1,MAGNUS_MAX_KRYLOV) = 0._R_P !< Hessenberg matrix.
   real(R_P), pointer, contiguous :: coef_d(:) => null()         !< Coefficients for the Krylov kernels (device).
   integer(I4P)           :: req = MAGNUS_DONE           !< The pending request.
   integer(I4P)           :: k_node = 0_I4P              !< The node of MAGNUS_NODE.
   integer(I4P)           :: j_exp = 0_I4P               !< The exponential of MAGNUS_APPLY and MAGNUS_ACTION.
   real(R_P)              :: h = 0._R_P                  !< The step.
   real(R_P), pointer, contiguous :: regs(:,:,:,:,:,:) => null() !< The blocks at the nodes (dense), the basis (Krylov).
   real(R_P), pointer, contiguous :: a_d(:,:) => null()          !< a, device.
   real(R_P), pointer, contiguous :: q(:,:,:,:,:) => null()      !< The caller's state.
   integer(I4P)           :: lb(5) = 0_I4P, ub(5) = -1_I4P !< The field's bounds.
   contains
      procedure, pass(self) :: initialize     !< The scheme, the field's bounds, the action.
      procedure, pass(self) :: destroy        !< Free the registers.
      procedure, pass(self) :: nodes          !< K.
      procedure, pass(self) :: exponentials   !< J.
      procedure, pass(self) :: node_time      !< c_k.
      procedure, pass(self) :: weight         !< a_jk.
      procedure, pass(self) :: begin_step     !< A step of h on q: the first request.
      procedure, pass(self) :: request        !< The pending request.
      procedure, pass(self) :: advance        !< The request answered: on to the next.
      procedure, pass(self) :: node           !< MAGNUS_NODE's k.
      procedure, pass(self) :: exponential    !< MAGNUS_ACTION's j.
      procedure, pass(self) :: block_register !< MAGNUS_NODE (dense): where the caller writes the blocks.
      procedure, pass(self) :: apply_in       !< MAGNUS_APPLY: the operator's argument.
      procedure, pass(self) :: apply_out      !< MAGNUS_APPLY: where the caller writes its result.
endtype magnus_stepper

contains
   function magnus(name) result(ms)
   !< The scheme of the catalogue named name (ms%order = 0 if unknown).
   character(*), intent(in) :: name !< Scheme name.
   type(magnus_scheme)      :: ms   !< Scheme.

   select case(name)
   case('cf4-2')    ; call alloc(ms, 4_I4P, 2_I4P, 2_I4P)
   case('cf4-3opt') ; call alloc(ms, 4_I4P, 3_I4P, 3_I4P)
   case('cf4-4')    ; call alloc(ms, 4_I4P, 3_I4P, 4_I4P)
   case('cf6-5')    ; call alloc(ms, 6_I4P, 3_I4P, 5_I4P)
   case('cf6-5b')   ; call alloc(ms, 6_I4P, 3_I4P, 5_I4P)
   case('cf6-5opt') ; call alloc(ms, 6_I4P, 4_I4P, 5_I4P)
   case('cf8-11')   ; call alloc(ms, 8_I4P, 4_I4P, 11_I4P)
   case default     ; return
   endselect
   ms%name = name
   ! the coefficients, generated by notes/magnus-check.py --fortran from notes/methods/magnus/<name>.json
   select case(name)
   case('cf4-2')
      ms%c(1) = 0.2113248654051871177454256097490212721762_R_P
      ms%c(2) = 0.7886751345948128822545743902509787278238_R_P
      ms%a(1,1) = 0.5386751345948128822545743902509787278238_R_P
      ms%a(1,2) = -0.03867513459481288225457439025097872782380_R_P
      ms%a(2,1) = -0.03867513459481288225457439025097872782380_R_P
      ms%a(2,2) = 0.5386751345948128822545743902509787278238_R_P
   case('cf4-3opt')
      ms%c(1) = 0.1127016653792583114820734600217600389167_R_P
      ms%c(2) = 0.5000000000000000000000000000000000000000_R_P
      ms%c(3) = 0.8872983346207416885179265399782399610833_R_P
      ms%a(1,1) = 0.3025568331880236354474814329418543912197_R_P
      ms%a(1,2) = -0.03333333333333333333333333333333333333333_R_P
      ms%a(1,3) = 0.005776500145309697885851900391478942113681_R_P
      ms%a(2,1) = -0.03055555555555555555555555555555555555556_R_P
      ms%a(2,2) = 0.5111111111111111111111111111111111111111_R_P
      ms%a(2,3) = -0.03055555555555555555555555555555555555556_R_P
      ms%a(3,1) = 0.005776500145309697885851900391478942113681_R_P
      ms%a(3,2) = -0.03333333333333333333333333333333333333333_R_P
      ms%a(3,3) = 0.3025568331880236354474814329418543912197_R_P
   case('cf4-4')
      ms%c(1) = 0.1127016653792583114820734600217600389167_R_P
      ms%c(2) = 0.5000000000000000000000000000000000000000_R_P
      ms%c(3) = 0.8872983346207416885179265399782399610833_R_P
      ms%a(1,1) = 0.2463347584748154176654342244088293825136_R_P
      ms%a(1,2) = -0.04696108120115269283231680216644917159471_R_P
      ms%a(1,3) = 0.01195118813152439291230818750664106125728_R_P
      ms%a(2,1) = 0.06225000051705143182313352749432827988286_R_P
      ms%a(2,2) = 0.2691833034233749150545390243886713938169_R_P
      ms%a(2,3) = -0.04275816934561346462309816163202094587599_R_P
      ms%a(3,1) = -0.04275816934561346462309816163202094587599_R_P
      ms%a(3,2) = 0.2691833034233749150545390243886713938169_R_P
      ms%a(3,3) = 0.06225000051705143182313352749432827988286_R_P
      ms%a(4,1) = 0.01195118813152439291230818750664106125728_R_P
      ms%a(4,2) = -0.04696108120115269283231680216644917159471_R_P
      ms%a(4,3) = 0.2463347584748154176654342244088293825136_R_P
   case('cf6-5')
      ms%c(1) = 0.1127016653792583114820734600217600389167_R_P
      ms%c(2) = 0.5000000000000000000000000000000000000000_R_P
      ms%c(3) = 0.8872983346207416885179265399782399610833_R_P
      ms%a(1,1) = 0.2039525787163229662783133202679248883025_R_P
      ms%a(1,2) = -0.05958189809047795201671813571630999921959_R_P
      ms%a(1,3) = 0.01562931937415498573840481544838511091711_R_P
      ms%a(2,1) = 0.1339060695448977245862591540327270104368_R_P
      ms%a(2,2) = 0.3145115332225057692103484386752833097808_R_P
      ms%a(2,3) = -0.06089355074209162792000473446371471557658_R_P
      ms%a(3,1) = -0.01481663911550627090519477750754451630203_R_P
      ms%a(3,2) = -0.06541482581961118994281616147350217667794_R_P
      ms%a(3,3) = -0.01481663911550627090519477750754451630203_R_P
      ms%a(4,1) = -0.06089355074209162792000473446371471557658_R_P
      ms%a(4,2) = 0.3145115332225057692103484386752833097808_R_P
      ms%a(4,3) = 0.1339060695448977245862591540327270104368_R_P
      ms%a(5,1) = 0.01562931937415498573840481544838511091711_R_P
      ms%a(5,2) = -0.05958189809047795201671813571630999921959_R_P
      ms%a(5,3) = 0.2039525787163229662783133202679248883025_R_P
   case('cf6-5b')
      ms%c(1) = 0.1127016653792583114820734600217600389167_R_P
      ms%c(2) = 0.5000000000000000000000000000000000000000_R_P
      ms%c(3) = 0.8872983346207416885179265399782399610833_R_P
      ms%a(1,1) = 0.2372404318862121208992854069979233894908_R_P
      ms%a(1,2) = -0.04895973005926207343755696909307623791582_R_P
      ms%a(1,3) = 0.01171929817304995253827156209515284842499_R_P
      ms%a(2,1) = 0.08846415180366016017326772334345138065047_R_P
      ms%a(2,2) = 0.3092036483988385139609909358596066858988_R_P
      ms%a(2,3) = -0.04951287461452475933859807282137768285927_R_P
      ms%a(3,1) = -0.01013322947061969649444884183737215792924_R_P
      ms%a(3,2) = -0.07604339223470843660242348908861645152152_R_P
      ms%a(3,3) = -0.01013322947061969649444884183737215792924_R_P
      ms%a(4,1) = -0.04951287461452475933859807282137768285927_R_P
      ms%a(4,2) = 0.3092036483988385139609909358596066858988_R_P
      ms%a(4,3) = 0.08846415180366016017326772334345138065047_R_P
      ms%a(5,1) = 0.01171929817304995253827156209515284842499_R_P
      ms%a(5,2) = -0.04895973005926207343755696909307623791582_R_P
      ms%a(5,3) = 0.2372404318862121208992854069979233894908_R_P
   case('cf6-5opt')
      ms%c(1) = 0.06943184420297371238802675555359524745214_R_P
      ms%c(2) = 0.3300094782075718675986671204483776563997_R_P
      ms%c(3) = 0.6699905217924281324013328795516223436003_R_P
      ms%c(4) = 0.9305681557970262876119732444464047525479_R_P
      ms%a(1,1) = 0.1893630955839134498485540990883062706389_R_P
      ms%a(1,2) = -0.02410072025508463123685835726628538648125_R_P
      ms%a(1,3) = 0.008639029922663159855731900951094266162129_R_P
      ms%a(1,4) = -0.002501405251491978467427642773115150319815_R_P
      ms%a(2,1) = -0.02079738578886889687070849280250406625988_R_P
      ms%a(2,2) = 0.4364266743440699120627391043763176654673_R_P
      ms%a(2,3) = -0.05247809544349140292024455330664375340688_R_P
      ms%a(2,4) = 0.01181255008775275285885061659835939944752_R_P
      ms%a(3,1) = -0.003949432062578398682736605500046749889097_R_P
      ms%a(3,2) = -0.04241431113688396644790006936548249535898_R_P
      ms%a(3,3) = -0.04241431113688396644790006936548249535898_R_P
      ms%a(3,4) = -0.003949432062578398682736605500046749889097_R_P
      ms%a(4,1) = 0.01181255008775275285885061659835939944752_R_P
      ms%a(4,2) = -0.05247809544349140292024455330664375340688_R_P
      ms%a(4,3) = 0.4364266743440699120627391043763176654673_R_P
      ms%a(4,4) = -0.02079738578886889687070849280250406625988_R_P
      ms%a(5,1) = -0.002501405251491978467427642773115150319815_R_P
      ms%a(5,2) = 0.008639029922663159855731900951094266162129_R_P
      ms%a(5,3) = -0.02410072025508463123685835726628538648125_R_P
      ms%a(5,4) = 0.1893630955839134498485540990883062706389_R_P
   case('cf8-11')
      ms%c(1) = 0.06943184420297371238802675555359524745214_R_P
      ms%c(2) = 0.3300094782075718675986671204483776563997_R_P
      ms%c(3) = 0.6699905217924281324013328795516223436003_R_P
      ms%c(4) = 0.9305681557970262876119732444464047525479_R_P
      ms%a(1,1) = 0.1871220403581153905298424159598321929278_R_P
      ms%a(1,2) = -0.02176493381208336024381409548457182347678_R_P
      ms%a(1,3) = 0.005528920030211244823928785326580517885849_R_P
      ms%a(1,4) = -0.001170495532310095015806090537028357106787_R_P
      ms%a(2,1) = 0.001202743801193888850650932823396963067700_R_P
      ms%a(2,2) = 0.4121257529738910795643618584103289998516_R_P
      ms%a(2,3) = -0.04127336478289490797686362206850736023306_R_P
      ms%a(2,4) = 0.007365675523815371066080868414411931377526_R_P
      ms%a(3,1) = 0.1353455514989851321287586924143400003368_R_P
      ms%a(3,2) = -0.5228565056885168432938313862704373866095_R_P
      ms%a(3,3) = 0.8046245119292845440627340003285666700469_R_P
      ms%a(3,4) = 0.05234574890429774012033259772235401551602_R_P
      ms%a(4,1) = -0.1289464032550477672092932875430276364538_R_P
      ms%a(4,2) = 0.4982636159412724927521499294079516341587_R_P
      ms%a(4,3) = -0.7665392741129302115635830012651944585428_R_P
      ms%a(4,4) = -0.05100386596436540028204010691337963705685_R_P
      ms%a(5,1) = -0.01138577072056166195811883750659257718475_R_P
      ms%a(5,2) = -0.1561161967696133282882328537961679893679_R_P
      ms%a(5,3) = -0.1386177878031468441856511525883776876841_R_P
      ms%a(5,4) = 0.01219528218700422905807968774157273823881_R_P
      ms%a(6,1) = -0.02914308423239989860195489796487993004471_R_P
      ms%a(6,2) = 0.2526978395257992056622695633888291803533_R_P
      ms%a(6,3) = 0.2526978395257992056622695633888291803533_R_P
      ms%a(6,4) = -0.02914308423239989860195489796487993004471_R_P
      ms%a(7,1) = 0.01219528218700422905807968774157273823881_R_P
      ms%a(7,2) = -0.1386177878031468441856511525883776876841_R_P
      ms%a(7,3) = -0.1561161967696133282882328537961679893679_R_P
      ms%a(7,4) = -0.01138577072056166195811883750659257718475_R_P
      ms%a(8,1) = -0.05100386596436540028204010691337963705685_R_P
      ms%a(8,2) = -0.7665392741129302115635830012651944585428_R_P
      ms%a(8,3) = 0.4982636159412724927521499294079516341587_R_P
      ms%a(8,4) = -0.1289464032550477672092932875430276364538_R_P
      ms%a(9,1) = 0.05234574890429774012033259772235401551602_R_P
      ms%a(9,2) = 0.8046245119292845440627340003285666700469_R_P
      ms%a(9,3) = -0.5228565056885168432938313862704373866095_R_P
      ms%a(9,4) = 0.1353455514989851321287586924143400003368_R_P
      ms%a(10,1) = 0.007365675523815371066080868414411931377526_R_P
      ms%a(10,2) = -0.04127336478289490797686362206850736023306_R_P
      ms%a(10,3) = 0.4121257529738910795643618584103289998516_R_P
      ms%a(10,4) = 0.001202743801193888850650932823396963067700_R_P
      ms%a(11,1) = -0.001170495532310095015806090537028357106787_R_P
      ms%a(11,2) = 0.005528920030211244823928785326580517885849_R_P
      ms%a(11,3) = -0.02176493381208336024381409548457182347678_R_P
      ms%a(11,4) = 0.1871220403581153905298424159598321929278_R_P
   endselect
   contains
      subroutine alloc(ms, p, k, j)
      type(magnus_scheme), intent(inout) :: ms      !< Scheme.
      integer(I4P),        intent(in)    :: p, k, j !< Order, nodes, exponentials.

      ms%order = p ; ms%k = k ; ms%j = j
      allocate(ms%c(k), ms%a(j,k)) ; ms%c = 0._R_P ; ms%a = 0._R_P
      endsubroutine alloc
   endfunction magnus

   subroutine initialize(self, scheme, lb, ub, action, ncomp, m, tol, skew)
   !< The scheme (MAGNUS_SCHEMES), the field's bounds (rank 5, ghosts included) and the action: MAGNUS_DENSE, with the
   !< block size ncomp <= MAGNUS_MAX_BLOCK (ncomp x K registers); MAGNUS_KRYLOV, with the largest space m <=
   !< MAGNUS_MAX_KRYLOV (default 16: m + 1 registers), the error per unit step tol relative to ||q|| (default 1000 eps)
   !< and skew (the operator is skew-symmetric: default .false.); MAGNUS_CALLER (none).
   class(magnus_stepper), intent(inout)        :: self   !< Stepper.
   character(*),          intent(in)           :: scheme !< Scheme name.
   integer(I4P),          intent(in)           :: lb(5)  !< Lower bounds.
   integer(I4P),          intent(in)           :: ub(5)  !< Upper bounds.
   integer(I4P),          intent(in)           :: action !< MAGNUS_DENSE, MAGNUS_KRYLOV or MAGNUS_CALLER.
   integer(I4P),          intent(in), optional :: ncomp  !< The dense action's block size.
   integer(I4P),          intent(in), optional :: m      !< The Krylov action's largest space.
   real(R_P),             intent(in), optional :: tol    !< The Krylov action's tolerance.
   logical,               intent(in), optional :: skew   !< The operator is skew-symmetric.
   integer(I4P)                                :: ierr   !< Status.

   call self%destroy
   self%ms = magnus(scheme)
   if (self%ms%order == 0_I4P) error stop 'selah_magnus: unknown scheme (MAGNUS_SCHEMES)'
   if (action /= MAGNUS_DENSE .and. action /= MAGNUS_KRYLOV .and. action /= MAGNUS_CALLER) &
      error stop 'selah_magnus: unknown action'
   self%action = action ; self%lb = lb ; self%ub = ub
   call dev_assign_to_device(dst=self%a_d, src=self%ms%a)
   if (action == MAGNUS_DENSE) then
      if (.not. present(ncomp)) error stop 'selah_magnus: the dense action needs ncomp'
      if (ncomp < 1_I4P .or. ncomp > MAGNUS_MAX_BLOCK) error stop 'selah_magnus: ncomp in 1 .. MAGNUS_MAX_BLOCK'
      self%ncomp = ncomp
      call dev_alloc(fptr_dev=self%regs, ubounds=[ub, ncomp * self%ms%k], lbounds=[lb, 1_I4P], init_value=0._R_P, &
                     ierr=ierr)
      if (ierr /= 0_I4P) error stop 'selah_magnus: the registers could not be allocated'
   elseif (action == MAGNUS_KRYLOV) then
      self%m = MAGNUS_MAX_KRYLOV ; if (present(m)) self%m = m
      if (self%m < 1_I4P .or. self%m > MAGNUS_MAX_KRYLOV) error stop 'selah_magnus: m in 1 .. MAGNUS_MAX_KRYLOV'
      self%tol = 1000._R_P * epsilon(1._R_P) ; if (present(tol)) self%tol = tol
      if (self%tol <= 0._R_P) error stop 'selah_magnus: tol must be positive'
      self%skew = .false. ; if (present(skew)) self%skew = skew
      call dev_alloc(fptr_dev=self%regs, ubounds=[ub, self%m + 1_I4P], lbounds=[lb, 1_I4P], init_value=0._R_P, &
                     ierr=ierr)
      if (ierr /= 0_I4P) error stop 'selah_magnus: the registers could not be allocated'
      call dev_alloc(fptr_dev=self%coef_d, ubounds=[MAGNUS_MAX_KRYLOV + 1_I4P], lbounds=[1_I4P], ierr=ierr)
   endif
   self%req = MAGNUS_DONE ; self%state = K_IDLE
   endsubroutine initialize

   subroutine destroy(self)
   !< Free the registers.
   class(magnus_stepper), intent(inout) :: self !< Stepper.

   call box_wait_all() ! no queue may still read what is freed (#15 D7)
   if (associated(self%regs)) call dev_free(self%regs)
   if (associated(self%a_d)) call dev_free(self%a_d)
   if (associated(self%coef_d)) call dev_free(self%coef_d)
   self%regs => null() ; self%a_d => null() ; self%coef_d => null() ; self%q => null()
   self%req = MAGNUS_DONE ; self%state = K_IDLE ; self%ncomp = 0_I4P
   endsubroutine destroy

   pure function nodes(self) result(k)
   !< The Gauss nodes K: the evaluations of A per step.
   class(magnus_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                      :: k    !< K.

   k = self%ms%k
   endfunction nodes

   pure function exponentials(self) result(j)
   !< The exponentials J per step.
   class(magnus_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                      :: j    !< J.

   j = self%ms%j
   endfunction exponentials

   pure function node_time(self, k) result(c)
   !< Node k's time, as a fraction of the step (c_k).
   class(magnus_stepper), intent(in) :: self !< Stepper.
   integer(I4P),          intent(in) :: k    !< Node.
   real(R_P)                         :: c    !< c_k.

   c = self%ms%c(k)
   endfunction node_time

   pure function weight(self, j, k) result(a)
   !< Exponential j's weight of A at node k (a_jk; j = 1 the first applied).
   class(magnus_stepper), intent(in) :: self !< Stepper.
   integer(I4P),          intent(in) :: j    !< Exponential.
   integer(I4P),          intent(in) :: k    !< Node.
   real(R_P)                         :: a    !< a_jk.

   a = self%ms%a(j,k)
   endfunction weight

   subroutine begin_step(self, bx, h, q)
   !< A step of h on q (the caller's state, updated in place; a pointer with the field's bounds): the first request,
   !< MAGNUS_NODE for node 1.
   class(magnus_stepper), intent(inout) :: self         !< Stepper.
   type(box),             intent(in)    :: bx           !< Box.
   real(R_P),             intent(in)    :: h            !< Step.
   real(R_P), pointer,    intent(in)    :: q(:,:,:,:,:) !< State.

   call box_device_only(bx, 'selah_magnus')
   if (self%ms%order == 0_I4P) error stop 'selah_magnus: initialize first'
   if (self%action == MAGNUS_DENSE) then
      if (box_components(bx) > self%ncomp) error stop 'selah_magnus: the box has more components than ncomp'
   endif
   self%h = h ; self%q => q
   self%k_node = 1_I4P ; self%j_exp = 0_I4P ; self%req = MAGNUS_NODE ; self%state = K_IDLE
   self%krylov = 0_I4P ; self%reductions = 0_I4P ; self%reorthogonalisations = 0_I4P ; self%applications = 0_I4P
   self%substeps = 0_I4P
   endsubroutine begin_step

   pure function request(self) result(req)
   !< The pending request: MAGNUS_NODE, MAGNUS_APPLY, MAGNUS_REDUCE, MAGNUS_ACTION or MAGNUS_DONE.
   class(magnus_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                      :: req  !< Request.

   req = self%req
   endfunction request

   pure function node(self) result(k)
   !< The node of MAGNUS_NODE.
   class(magnus_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                      :: k    !< Node.

   k = self%k_node
   endfunction node

   pure function exponential(self) result(j)
   !< The exponential of MAGNUS_APPLY and MAGNUS_ACTION.
   class(magnus_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                      :: j    !< Exponential.

   j = self%j_exp
   endfunction exponential

   function block_register(self) result(blk)
   !< MAGNUS_NODE with the dense action: where the caller writes A at the node, blk(cell, v, w) = A_vw, with the field's
   !< bounds and the columns w = 1 .. ncomp.
   class(magnus_stepper), intent(in) :: self           !< Stepper.
   real(R_P), pointer                :: blk(:,:,:,:,:,:) !< Blocks.
   integer(I4P)                      :: c0             !< First column.

   if (self%action /= MAGNUS_DENSE .or. self%req /= MAGNUS_NODE) &
      error stop 'selah_magnus: block_register at a node of the dense action'
   c0 = (self%k_node - 1_I4P) * self%ncomp
   blk(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):,1:) => &
      self%regs(:,:,:,:,:,c0 + 1_I4P:c0 + self%ncomp)
   endfunction block_register

   function apply_in(self) result(v)
   !< MAGNUS_APPLY: the vector the operator is applied to (the basis vector v_i), with the field's bounds.
   class(magnus_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                :: v(:,:,:,:,:) !< Argument.

   if (self%req /= MAGNUS_APPLY) error stop 'selah_magnus: apply_in at MAGNUS_APPLY'
   v(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%i_kry)
   endfunction apply_in

   function apply_out(self) result(w)
   !< MAGNUS_APPLY: where the caller writes sum_k a_jk A(t_k) apply_in(), with the field's bounds (its cells of the box).
   class(magnus_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                :: w(:,:,:,:,:) !< Result.

   if (self%req /= MAGNUS_APPLY) error stop 'selah_magnus: apply_out at MAGNUS_APPLY'
   w(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%i_kry + 1)
   endfunction apply_out

   subroutine advance(self, bx)
   !< The pending request answered: the next one (the dense action makes the step after the last node).
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   type(box),             intent(in)    :: bx   !< Box.

   call box_device_only(bx, 'selah_magnus')
   select case(self%req)
   case(MAGNUS_NODE)
      if (self%k_node < self%ms%k) then
         self%k_node = self%k_node + 1_I4P
         return
      endif
      self%k_node = 0_I4P
      if (self%action == MAGNUS_DENSE) then
         call dense_step(self, bx)
         self%req = MAGNUS_DONE
      elseif (self%action == MAGNUS_KRYLOV) then      ! ||q||^2, the step's one extra reduction
         self%sums(1) = k_dot(bx, self%q, self%q)
         call ask_reduce(self, 1_I4P, K_NORM)
      else
         self%j_exp = 1_I4P ; self%req = MAGNUS_ACTION
      endif
   case(MAGNUS_APPLY, MAGNUS_REDUCE)
      call krylov_advance(self, bx)
   case(MAGNUS_ACTION)
      if (self%j_exp < self%ms%j) then
         self%j_exp = self%j_exp + 1_I4P
      else
         self%j_exp = 0_I4P ; self%req = MAGNUS_DONE
      endif
   case default
      error stop 'selah_magnus: advance without a request (call begin_step)'
   endselect
   endsubroutine advance

   ! ---- the Krylov action

   subroutine krylov_advance(self, bx)
   !< The Krylov action's state machine (MAGNUS_KRYLOV): the norm, then per exponential sub-steps of Arnoldi.
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   type(box),             intent(in)    :: bx   !< Box.
   integer(I4P)                         :: i, l !< Counters.
   real(R_P)                            :: hs   !< ||v_{i+1}||^2 by Pythagoras.

   call box_device_only(bx, 'selah_magnus')
   select case(self%state)
   case(K_NORM)                                           ! ||q||^2 reduced: the first exponential's first sub-step
      self%beta = sqrt(max(self%sums(1), 0._R_P))
      self%j_exp = 1_I4P ; self%tdone = 0._R_P
      call substep_begin(self, bx)
   case(K_APPLY)                                          ! w = M v_i in V_{i+1}: the fused reduction (V_l.w, w.w)
      i = self%i_kry
      do l=1, i
         self%sums(l) = k_dot(bx, self%regs(:,:,:,:,:,l), self%regs(:,:,:,:,:,i + 1))
      enddo
      self%sums(i + 1) = k_dot(bx, self%regs(:,:,:,:,:,i + 1), self%regs(:,:,:,:,:,i + 1))
      call ask_reduce(self, i + 1_I4P, K_CGS1)
   case(K_CGS1)                                           ! v = w - sum h_l v_l; Pythagoras, or a second pass
      i = self%i_kry
      self%hm(1:i,i) = self%sums(1:i) ; self%ww = self%sums(i + 1)
      call subtract(self, bx, i, self%sums(1:i))
      hs = self%ww - sum(self%sums(1:i)**2)
      if (hs < 1.e-2_R_P * self%ww) then                 ! ||v|| < ||w||/10: Pythagoras loses 2 digits
         do l=1, i
            self%sums(l) = k_dot(bx, self%regs(:,:,:,:,:,l), self%regs(:,:,:,:,:,i + 1))
         enddo
         self%sums(i + 1) = k_dot(bx, self%regs(:,:,:,:,:,i + 1), self%regs(:,:,:,:,:,i + 1))
         self%reorthogonalisations = self%reorthogonalisations + 1_I4P
         call ask_reduce(self, i + 1_I4P, K_CGS2)
         return
      endif
      call arnoldi_end(self, bx, sqrt(hs))
   case(K_CGS2)
      i = self%i_kry
      self%hm(1:i,i) = self%hm(1:i,i) + self%sums(1:i)
      call subtract(self, bx, i, self%sums(1:i))
      call arnoldi_end(self, bx, sqrt(max(self%sums(i + 1) - sum(self%sums(1:i)**2), 0._R_P)))
   case default
      error stop 'selah_magnus: advance without a request (call begin_step)'
   endselect
   endsubroutine krylov_advance

   subroutine substep_begin(self, bx)
   !< A sub-step of the active exponential from q: v_1 = q / beta, then M v_1 asked (or the step done).
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   type(box),             intent(in)    :: bx   !< Box.

   call box_device_only(bx, 'selah_magnus')
   if (self%beta == 0._R_P) then                         ! q = 0 stays 0
      self%req = MAGNUS_DONE ; self%state = K_IDLE ; self%j_exp = 0_I4P
      return
   endif
   call k_scale_copy(bx, 1._R_P / self%beta, self%q, self%regs(:,:,:,:,:,1))
   self%hm = 0._R_P ; self%i_kry = 1_I4P
   call ask_apply(self)
   endsubroutine substep_begin

   subroutine arnoldi_end(self, bx, hnext)
   !< h_{i+1,i}, v_{i+1} normalised; the error of the sub-step's remaining fraction: the sub-step ends (q updated) or
   !< the space grows.
   class(magnus_stepper), intent(inout) :: self  !< Stepper.
   type(box),             intent(in)    :: bx    !< Box.
   real(R_P),             intent(in)    :: hnext !< ||v_{i+1}||.
   real(R_P)                            :: e(MX_MAX,MX_MAX), tau, err, hnorm
   integer(I4P)                         :: i
   logical                              :: breakdown

   call box_device_only(bx, 'selah_magnus')
   i = self%i_kry
   self%krylov = self%krylov + 1_I4P
   self%hm(i + 1,i) = hnext
   if (self%skew) then                                    ! the Lanczos structure: h_ii = 0, h_{i-1,i} = -h_{i,i-1}
      self%hm(1:i,i) = 0._R_P
      if (i > 1_I4P) self%hm(i - 1,i) = -self%hm(i,i - 1)
   endif
   hnorm = maxval(sum(abs(self%hm(1:i + 1,1:i)), dim=1))
   breakdown = hnext <= 64._R_P * epsilon(1._R_P) * hnorm
   if (.not. breakdown) call k_scale_copy(bx, 1._R_P / hnext, self%regs(:,:,:,:,:,i + 1), self%regs(:,:,:,:,:,i + 1))
   tau = 1._R_P - self%tdone
   call expm_host(i, tau * self%h * self%hm(1:i,1:i), e)
   err = 0._R_P
   if (.not. breakdown) err = self%h * hnext * abs(e(i,1))  ! Saad's estimate, relative to beta
   if (err <= self%tol * tau .or. breakdown) then
      call substep_end(self, bx, i, tau, e)
   elseif (i == self%m) then                             ! the space is full: a shorter sub-step, the same space
      do while (err > self%tol * tau)
         tau = 0.5_R_P * tau
         if (tau < 1.e-12_R_P) error stop 'selah_magnus: the Krylov action does not converge (raise m or lower h)'
         call expm_host(i, tau * self%h * self%hm(1:i,1:i), e)
         err = self%h * hnext * abs(e(i,1))
      enddo
      call substep_end(self, bx, i, tau, e)
   else
      self%i_kry = i + 1_I4P
      call ask_apply(self)
   endif
   endsubroutine arnoldi_end

   subroutine substep_end(self, bx, i, tau, e)
   !< q = beta V_i exp(tau h H_i) e_1; beta = beta ||exp(tau h H_i) e_1||; the next sub-step, exponential, or done.
   class(magnus_stepper), intent(inout) :: self          !< Stepper.
   type(box),             intent(in)    :: bx            !< Box.
   integer(I4P),          intent(in)    :: i             !< Krylov dimension.
   real(R_P),             intent(in)    :: tau           !< The sub-step's fraction.
   real(R_P),             intent(in)    :: e(:,:)        !< exp(tau h H_i).
   real(R_P)                            :: cc(MAGNUS_MAX_KRYLOV + 1) !< The combination's coefficients.

   call box_device_only(bx, 'selah_magnus')
   cc = 0._R_P ; cc(1:i) = self%beta * e(1:i,1)
   call box_wait(bx) ! the queue may still read the coefficients (#15 D7)
   call dev_memcpy_to_device(dst=self%coef_d, src=cc)
   call k_combine(bx, i, self%coef_d, self%regs, self%q)
   self%beta = self%beta * norm2(e(1:i,1))
   self%substeps = self%substeps + 1_I4P
   self%tdone = self%tdone + tau
   if (self%tdone < 1._R_P - 64._R_P * epsilon(1._R_P)) then
      call substep_begin(self, bx)
   elseif (self%j_exp < self%ms%j) then
      self%j_exp = self%j_exp + 1_I4P ; self%tdone = 0._R_P
      call substep_begin(self, bx)
   else
      self%j_exp = 0_I4P ; self%req = MAGNUS_DONE ; self%state = K_IDLE
   endif
   endsubroutine substep_end

   subroutine ask_apply(self)
   !< M v_i into V_{i+1}, asked of the caller.
   class(magnus_stepper), intent(inout) :: self !< Stepper.

   self%req = MAGNUS_APPLY ; self%state = K_APPLY
   self%applications = self%applications + 1_I4P
   endsubroutine ask_apply

   subroutine ask_reduce(self, n, next)
   !< sums(1:n) to the caller, for its reduction.
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   integer(I4P),          intent(in)    :: n    !< Sums.
   integer(I4P),          intent(in)    :: next !< The state after it.

   self%nsums = n ; self%state = next ; self%req = MAGNUS_REDUCE
   self%reductions = self%reductions + 1_I4P
   endsubroutine ask_reduce

   subroutine subtract(self, bx, n, c)
   !< V_{n+1} = V_{n+1} - sum_{l<=n} c_l V_l.
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   type(box),             intent(in)    :: bx   !< Box.
   integer(I4P),          intent(in)    :: n    !< Vectors.
   real(R_P),             intent(in)    :: c(:) !< Coefficients.
   real(R_P)                            :: cc(MAGNUS_MAX_KRYLOV + 1) !< Padded.

   call box_device_only(bx, 'selah_magnus')
   cc = 0._R_P ; cc(1:n) = c(1:n)
   call box_wait(bx) ! the queue may still read the coefficients (#15 D7)
   call dev_memcpy_to_device(dst=self%coef_d, src=cc)
   call k_subtract(bx, n, self%coef_d, self%regs)
   endsubroutine subtract

   subroutine expm_host(n, x_in, f)
   !< f(1:n,1:n) = exp(x_in) on the host (the Krylov space's matrix), by selah_magnus_expm.INC.
   integer(I4P), intent(in)  :: n           !< Order.
   real(R_P),    intent(in)  :: x_in(:,:)   !< Matrix.
   real(R_P),    intent(out) :: f(:,:)      !< exp.
   real(R_P)                 :: mx_x(MX_MAX,MX_MAX), mx_f(MX_MAX,MX_MAX), mx_x2(MX_MAX,MX_MAX)
   real(R_P)                 :: mx_x4(MX_MAX,MX_MAX), mx_v(MX_MAX,MX_MAX)
   real(R_P)                 :: mx_nrm, mx_t, mx_p
   real(R_P)                 :: mx_b2, mx_b3, mx_b4, mx_b5, mx_b6, mx_b7, mx_b8, mx_b9
   integer                   :: mx_n, mx_s, mx_m, mx_i, mx_j, mx_l, mx_piv

   mx_n = n ; mx_x = 0._R_P ; mx_x(1:n,1:n) = x_in(1:n,1:n)
#include "selah_magnus_expm.INC"
   f = 0._R_P ; f(1:n,1:n) = mx_f(1:n,1:n)
   endsubroutine expm_host

   ! ---- the Krylov action's kernels

   subroutine k_scale_copy(bx, a, x, y)
   !< y = a x (x and y may be the same register).
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(in)    :: a               !< Factor.
   real(R_P), intent(in)    :: x(SELAH_BOUNDS) !< Source.
   real(R_P), intent(inout) :: y(SELAH_BOUNDS) !< Result.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(x, y) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(x, y) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  y(i1,i2,i3,i4,i5) = a * x(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_scale_copy

   subroutine k_subtract(bx, n, coef, regs)
   !< regs(n+1) = regs(n+1) - sum_{l<=n} coef(l) regs(l).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: n                     !< Vectors.
   real(R_P),    intent(in)    :: coef(1:)              !< Coefficients (device).
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Basis.
   real(R_P)                   :: d                     !< Sum.
   integer(I4P)                :: l                     !< Vector.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, regs) private(d, l) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, regs) private(d, l) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, l)
#endif
               do i1=lo1, hi1
                  d = 0._R_P
                  !$acc loop seq
                  do l=1, n
                     d = d + coef(l) * regs(i1,i2,i3,i4,i5,l)
                  enddo
                  regs(i1,i2,i3,i4,i5,n+1) = regs(i1,i2,i3,i4,i5,n+1) - d
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_subtract

   subroutine k_combine(bx, n, coef, regs, q)
   !< q = sum_{l<=n} coef(l) regs(l).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: n                     !< Vectors.
   real(R_P),    intent(in)    :: coef(1:)              !< Coefficients (device).
   real(R_P),    intent(in)    :: regs(SELAH_BOUNDS,1:) !< Basis.
   real(R_P),    intent(inout) :: q(SELAH_BOUNDS)       !< State.
   real(R_P)                   :: d                     !< Sum.
   integer(I4P)                :: l                     !< Vector.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, regs, q) private(d, l) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, regs, q) private(d, l) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, l)
#endif
               do i1=lo1, hi1
                  d = 0._R_P
                  !$acc loop seq
                  do l=1, n
                     d = d + coef(l) * regs(i1,i2,i3,i4,i5,l)
                  enddo
                  q(i1,i2,i3,i4,i5) = d
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_combine

   function k_dot(bx, a, b) result(s)
   !< sum a b over the box.
   type(box), intent(in) :: bx              !< Box.
   real(R_P), intent(in) :: a(SELAH_BOUNDS) !< First field.
   real(R_P), intent(in) :: b(SELAH_BOUNDS) !< Second field.
   real(R_P)             :: s               !< Sum.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   s = 0._R_P
   !$acc parallel loop collapse(5) DEVICEVAR(a, b) reduction(+:s) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(a, b) reduction(+:s) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
                  s = s + a(i1,i2,i3,i4,i5) * b(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
   endfunction k_dot

   subroutine dense_step(self, bx)
   !< Every exponential of the step, per cell, in one kernel, in the box's layout.
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   type(box),             intent(in)    :: bx   !< Box.

   call box_device_only(bx, 'selah_magnus')
   ! the kernel of the block's class (#12 2.2): the thread's work arrays sized to 4, 8 or 16
#if defined DEV_OAC
   ! on the OpenACC device (#12 2.4, D4): a kernel per exact block size 2 .. 5, its loop bounds constants, the cell's
   ! matrices in registers (0 to 56 bytes of frame; from 6 on they spill kilobytes: notes/magnus-dense-gpu.md); the
   ! other sizes take the class kernels below
   if (bx%on_device .and. box_components(bx) >= 2_I4P .and. box_components(bx) <= 5_I4P) then
      if (bx%layout == LAYOUT_V_LAST .and. bx%rank == 5_I4P) then
         select case(box_components(bx))
         case(2_I4P) ; call dense_exact_last_2(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         case(3_I4P) ; call dense_exact_last_3(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         case(4_I4P) ; call dense_exact_last_4(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         case(5_I4P) ; call dense_exact_last_5(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         endselect
      else
         select case(box_components(bx))
         case(2_I4P) ; call dense_exact_first_2(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         case(3_I4P) ; call dense_exact_first_3(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         case(4_I4P) ; call dense_exact_first_4(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         case(5_I4P) ; call dense_exact_first_5(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
         endselect
      endif
      return
   endif
#endif
   if (bx%layout == LAYOUT_V_LAST .and. bx%rank == 5_I4P) then
      if (box_components(bx) <= 4_I4P) then
         call dense_last_4(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
      elseif (box_components(bx) <= 8_I4P) then
         call dense_last_8(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
      else
         call dense_last(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
      endif
   else
      if (box_components(bx) <= 4_I4P) then
         call dense_first_4(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
      elseif (box_components(bx) <= 8_I4P) then
         call dense_first_8(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
      else
         call dense_first(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
      endif
   endif
   endsubroutine dense_step

   pure function box_components(bx) result(nc)
   !< The components of the box.
   type(box), intent(in) :: bx !< Box.
   integer(I4P)          :: nc !< Components.

   if (bx%layout == LAYOUT_V_LAST .and. bx%rank == 5_I4P) then
      nc = bx%hi(5) - bx%lo(5) + 1_I4P
   else
      nc = bx%hi(1) - bx%lo(1) + 1_I4P
   endif
   endfunction box_components

   subroutine dense_first(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step, the components first (v, i, j, k, b): the cells are (i, j, k, b); blocks up to 16.
#define MG_CELL(v) v,ia,ib,ic,id
#define MX_DIM MX_MAX
#include "selah_magnus_dense_proc.INC"
#undef MX_DIM
#undef MG_CELL
   endsubroutine dense_first

   subroutine dense_first_8(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step, the components first (v, i, j, k, b): the cells are (i, j, k, b); blocks up to 8.
#define MG_CELL(v) v,ia,ib,ic,id
#define MX_DIM 8
#include "selah_magnus_dense_proc.INC"
#undef MX_DIM
#undef MG_CELL
   endsubroutine dense_first_8

   subroutine dense_first_4(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step, the components first (v, i, j, k, b): the cells are (i, j, k, b); blocks up to 4.
#define MG_CELL(v) v,ia,ib,ic,id
#define MX_DIM 4
#include "selah_magnus_dense_proc.INC"
#undef MX_DIM
#undef MG_CELL
   endsubroutine dense_first_4

   subroutine dense_last(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step, the components last (b, i, j, k, v): the cells are (b, i, j, k); blocks up to 16.
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#define MX_DIM MX_MAX
#include "selah_magnus_dense_proc.INC"
#undef MX_DIM
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_last

   subroutine dense_last_8(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step, the components last (b, i, j, k, v): the cells are (b, i, j, k); blocks up to 8.
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#define MX_DIM 8
#include "selah_magnus_dense_proc.INC"
#undef MX_DIM
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_last_8

   subroutine dense_last_4(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step, the components last (b, i, j, k, v): the cells are (b, i, j, k); blocks up to 4.
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#define MX_DIM 4
#include "selah_magnus_dense_proc.INC"
#undef MX_DIM
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_last_4

#if defined DEV_OAC
   subroutine dense_exact_first_2(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 2 components (#12 2.4), the components first.
#define MG_CELL(v) v,ia,ib,ic,id
#define MX_DIM 2
#define MX_EXACT 2
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_CELL
   endsubroutine dense_exact_first_2

   subroutine dense_exact_first_3(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 3 components (#12 2.4), the components first.
#define MG_CELL(v) v,ia,ib,ic,id
#define MX_DIM 3
#define MX_EXACT 3
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_CELL
   endsubroutine dense_exact_first_3

   subroutine dense_exact_first_4(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 4 components (#12 2.4), the components first.
#define MG_CELL(v) v,ia,ib,ic,id
#define MX_DIM 4
#define MX_EXACT 4
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_CELL
   endsubroutine dense_exact_first_4

   subroutine dense_exact_first_5(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 5 components (#12 2.4), the components first.
#define MG_CELL(v) v,ia,ib,ic,id
#define MX_DIM 5
#define MX_EXACT 5
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_CELL
   endsubroutine dense_exact_first_5

   subroutine dense_exact_last_2(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 2 components (#12 2.4), the components last.
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#define MX_DIM 2
#define MX_EXACT 2
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_exact_last_2

   subroutine dense_exact_last_3(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 3 components (#12 2.4), the components last.
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#define MX_DIM 3
#define MX_EXACT 3
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_exact_last_3

   subroutine dense_exact_last_4(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 4 components (#12 2.4), the components last.
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#define MX_DIM 4
#define MX_EXACT 4
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_exact_last_4

   subroutine dense_exact_last_5(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step for blocks of exactly 5 components (#12 2.4), the components last.
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#define MX_DIM 5
#define MX_EXACT 5
#include "selah_magnus_dense_proc.INC"
#undef MX_EXACT
#undef MX_DIM
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_exact_last_5

#endif

endmodule selah_magnus
