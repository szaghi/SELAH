!< SELAH, L2: commutator-free Magnus integrators for linear non-autonomous systems y' = A(t) y.

#include "fundal.H"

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
!<+ MAGNUS_ACTION (the caller's action, J times, j = `exponential()`): q <- exp(h sum_k `weight(j, k)` A_k) q in place.
!<
!< Two actions of the exponential (D2 of #6): MAGNUS_DENSE, a block of ncomp x ncomp per cell (ncomp <= 16, as
!< `newton_solver`'s blocks): every exponential of a cell is made and applied in one kernel, by the diagonal Pade
!< approximant of degree 8 with scaling and squaring (selah_magnus_expm.INC), orthogonal for a skew-symmetric block, so
!< the 2-norm of a skew-symmetric system is kept to rounding; MAGNUS_CALLER, the caller's own. No global sum is done:
!< the library is per box and per rank. Fields of rank 5 (lower ranks through their rank-5 view); every array device
!< resident in a device build.
use penf, only : I4P
use selah_kind_parameters, only : R_P
use selah_box, only : box, LAYOUT_V_LAST
use fundal, only : dev_alloc, dev_free, dev_assign_to_device
implicit none
private
public :: magnus_scheme, magnus, magnus_stepper, MAGNUS_SCHEMES
public :: MAGNUS_DENSE, MAGNUS_CALLER, MAGNUS_MAX_BLOCK
public :: MAGNUS_DONE, MAGNUS_NODE, MAGNUS_ACTION

character(*), parameter :: MAGNUS_SCHEMES(7) = [character(8) :: 'cf4-2', 'cf4-3opt', 'cf4-4', 'cf6-5', 'cf6-5b', &
                                                  'cf6-5opt', 'cf8-11'] !< The catalogue.
integer(I4P), parameter :: MAGNUS_MAX_BLOCK = 16_I4P !< The dense action's largest block.
integer(I4P), parameter :: MAGNUS_DENSE     = 1_I4P  !< The exponentials per cell, dense.
integer(I4P), parameter :: MAGNUS_CALLER    = 3_I4P  !< The exponentials' action by the caller.
integer(I4P), parameter :: MAGNUS_DONE      = 0_I4P  !< The step is done: q is y^{n+1}.
integer(I4P), parameter :: MAGNUS_NODE      = 1_I4P  !< A at node k = node().
integer(I4P), parameter :: MAGNUS_ACTION    = 4_I4P  !< The caller applies exponential j = exponential() to q.

! the Pade approximant of degree 8: c_i = (16 - i)! 8! / (16! i! (8 - i)!)
integer,   parameter :: MX_MAX = 16
real(R_P), parameter :: MX_C1 = 0.5_R_P, MX_C2 = 7._R_P / 60._R_P, MX_C3 = 1._R_P / 60._R_P, &
                        MX_C4 = 1._R_P / 624._R_P, MX_C5 = 1._R_P / 9360._R_P, MX_C6 = 1._R_P / 205920._R_P, &
                        MX_C7 = 1._R_P / 7207200._R_P, MX_C8 = 1._R_P / 518918400._R_P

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
   integer(I4P)           :: action = MAGNUS_DENSE       !< MAGNUS_DENSE or MAGNUS_CALLER.
   integer(I4P)           :: ncomp = 0_I4P               !< The dense action's block size.
   integer(I4P)           :: req = MAGNUS_DONE           !< The pending request.
   integer(I4P)           :: k_node = 0_I4P              !< The node of MAGNUS_NODE.
   integer(I4P)           :: j_exp = 0_I4P               !< The exponential of MAGNUS_ACTION.
   real(R_P)              :: h = 0._R_P                  !< The step.
   real(R_P), pointer     :: regs(:,:,:,:,:,:) => null() !< The blocks at the nodes (dense).
   real(R_P), pointer     :: a_d(:,:) => null()          !< a, device.
   real(R_P), pointer     :: q(:,:,:,:,:) => null()      !< The caller's state.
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

   subroutine initialize(self, scheme, lb, ub, action, ncomp)
   !< The scheme (MAGNUS_SCHEMES), the field's bounds (rank 5, ghosts included) and the action (MAGNUS_DENSE, with
   !< the block size ncomp <= MAGNUS_MAX_BLOCK: ncomp x K registers; MAGNUS_CALLER: none).
   class(magnus_stepper), intent(inout)        :: self   !< Stepper.
   character(*),          intent(in)           :: scheme !< Scheme name.
   integer(I4P),          intent(in)           :: lb(5)  !< Lower bounds.
   integer(I4P),          intent(in)           :: ub(5)  !< Upper bounds.
   integer(I4P),          intent(in)           :: action !< MAGNUS_DENSE or MAGNUS_CALLER.
   integer(I4P),          intent(in), optional :: ncomp  !< The dense action's block size.
   integer(I4P)                                :: ierr   !< Status.

   call self%destroy
   self%ms = magnus(scheme)
   if (self%ms%order == 0_I4P) error stop 'selah_magnus: unknown scheme (MAGNUS_SCHEMES)'
   if (action /= MAGNUS_DENSE .and. action /= MAGNUS_CALLER) error stop 'selah_magnus: unknown action'
   self%action = action ; self%lb = lb ; self%ub = ub
   call dev_assign_to_device(dst=self%a_d, src=self%ms%a)
   if (action == MAGNUS_DENSE) then
      if (.not. present(ncomp)) error stop 'selah_magnus: the dense action needs ncomp'
      if (ncomp < 1_I4P .or. ncomp > MAGNUS_MAX_BLOCK) error stop 'selah_magnus: ncomp in 1 .. MAGNUS_MAX_BLOCK'
      self%ncomp = ncomp
      call dev_alloc(fptr_dev=self%regs, ubounds=[ub, ncomp * self%ms%k], lbounds=[lb, 1_I4P], init_value=0._R_P, &
                     ierr=ierr)
      if (ierr /= 0_I4P) error stop 'selah_magnus: the registers could not be allocated'
   endif
   self%req = MAGNUS_DONE
   endsubroutine initialize

   subroutine destroy(self)
   !< Free the registers.
   class(magnus_stepper), intent(inout) :: self !< Stepper.

   if (associated(self%regs)) call dev_free(self%regs)
   if (associated(self%a_d)) call dev_free(self%a_d)
   self%regs => null() ; self%a_d => null() ; self%q => null()
   self%req = MAGNUS_DONE ; self%ncomp = 0_I4P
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

   if (self%ms%order == 0_I4P) error stop 'selah_magnus: initialize first'
   if (self%action == MAGNUS_DENSE) then
      if (box_components(bx) > self%ncomp) error stop 'selah_magnus: the box has more components than ncomp'
   endif
   self%h = h ; self%q => q
   self%k_node = 1_I4P ; self%j_exp = 0_I4P ; self%req = MAGNUS_NODE
   endsubroutine begin_step

   pure function request(self) result(req)
   !< The pending request: MAGNUS_NODE, MAGNUS_ACTION or MAGNUS_DONE.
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
   !< The exponential of MAGNUS_ACTION.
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

   subroutine advance(self, bx)
   !< The pending request answered: the next one (the dense action makes the step after the last node).
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   type(box),             intent(in)    :: bx   !< Box.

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
      else
         self%j_exp = 1_I4P ; self%req = MAGNUS_ACTION
      endif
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

   subroutine dense_step(self, bx)
   !< Every exponential of the step, per cell, in one kernel, in the box's layout.
   class(magnus_stepper), intent(inout) :: self !< Stepper.
   type(box),             intent(in)    :: bx   !< Box.

   if (bx%layout == LAYOUT_V_LAST .and. bx%rank == 5_I4P) then
      call dense_last(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
   else
      call dense_first(bx, self%ms%j, self%ms%k, self%ncomp, self%h, self%a_d, self%regs, self%q)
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
   !< The dense step, the components first (v, i, j, k, b): the cells are (i, j, k, b).
#define MG_CELL(v) v,ia,ib,ic,id
#include "selah_magnus_dense_proc.INC"
#undef MG_CELL
   endsubroutine dense_first

   subroutine dense_last(bx, nj, nk, ncol, h, a, blk, q)
   !< The dense step, the components last (b, i, j, k, v): the cells are (b, i, j, k).
#define MG_CELL(v) ia,ib,ic,id,v
#define MG_LAST
#include "selah_magnus_dense_proc.INC"
#undef MG_LAST
#undef MG_CELL
   endsubroutine dense_last
endmodule selah_magnus
