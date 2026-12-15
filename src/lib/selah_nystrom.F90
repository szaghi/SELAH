!< SELAH, L2: the Nystrom form, Runge-Kutta-Nystrom schemes for second-order systems y'' = f(t, y).

#include "fundal.H"
#include "selah_loop.H"

! the dummy arrays carry the lower bounds of the allocation (ghosts included): no rebasing to 1
#define SELAH_BOUNDS bx%lb(1):,bx%lb(2):,bx%lb(3):,bx%lb(4):,bx%lb(5):

module selah_nystrom
!< SELAH, L2: the Nystrom form, Runge-Kutta-Nystrom schemes for second-order systems y'' = f(t, y).
!<
!< A second-order system y'' = f(t, y) whose force does not depend on y' (decision D6 of #11: a wave equation, the
!< forces of an N-body or a molecular-dynamics system) needs no stage for the velocity. A Runge-Kutta-Nystrom (RKN)
!< scheme of s stages advances the position q and the velocity p together:
!<
!<     Y_k = q + c_k h p + h^2 sum_{j<k} abar_kj F_j,   F_k = f(t + c_k h, Y_k),
!<     q <- q + h p + h^2 sum_k bbar_k F_k,             p <- p + h sum_k b_k F_k.
!<
!< `nystrom_stepper` runs it with the stepper's stage contract (the caller evaluates F at `stage_state()` into
!< `rhs_register()` for each stage, as the forms of `stepper`): s + 1 registers of the field's size (the stage state and
!< the s forces), the stage state and the update each one kernel. The catalogue (NYSTROM_SCHEMES): `rkn-4`,
!< Nystrom's method of order 4 in 3 stages (as Hairer, Norsett & Wanner I, II.14, give it); `rkn-64`, Dormand,
!< El-Mikkawy & Prince's RKN6(4)6FM (1987), 6 stages, an embedded pair of order 4; `rkn-1210`, their RKN12(10)17M
!< (1987), 17 stages, an embedded pair of order 10. notes/nystrom-check.py checks every order condition of each, tree by
!< tree in 60 digits (notes/methods/rkn/, a JSON file per scheme: its coefficients and their sources). `step_error`
!< estimates the embedded pair's error of the position and the velocity.
!<
!< **Stormer and Cowell** (`stormer_stepper`): the k-step schemes y_{n+1} - 2 y_n + y_{n-1} = h^2 sum_j w_j f_{n-j}
!< (`stormer-k`, explicit, order k; k = 1 is Verlet's, order 2 by symmetry) and h^2 sum_j w_j f_{n+1-j}
!< (`cowell-k`, implicit, order k + 1; k = 2 is Numerov's, order 4 by symmetry), k = 1 .. 16 at a constant step
!< (`stormer_weights`: the weights, exact rationals by notes/stormer-check.py, 40 digits). The history, y_{n-1}
!< and the forces f_{n-1} .. f_{n-k+1}, is the caller's (`history(level)`, then `resume`); a step evaluates f_n at q
!< (stage 1) into the ring of forces; a Cowell step's implicit stage, y = E + gamma f(y), gamma = h^2 w_0, is a
!< fixed-point stage (`stage_gamma`, `explicit_part`: a solver of the caller's in stage 2, as for the implicit
!< multistep schemes).
!<
!< Fields of rank 5 (lower ranks through their rank-5 view); every array device resident in a device build.
use penf, only : I4P, I8P
use selah_kind_parameters, only : R_P
use selah_box, only : box, box_wait_all, box_device_only
use fundal, only : dev_alloc, dev_free, dev_assign_to_device, dev_memcpy_to_device
implicit none
private
public :: nystrom_tableau, nystrom, nystrom_stepper, NYSTROM_SCHEMES
public :: stormer_stepper, stormer_weights, STORMER_MAX_STEPS

character(*), parameter :: NYSTROM_SCHEMES(3) = [character(8) :: 'rkn-4', 'rkn-64', 'rkn-1210'] !< The catalogue.
integer(I4P), parameter :: STORMER_MAX_STEPS = 16_I4P !< Stormer and Cowell schemes: k = 1 .. 16.

type :: nystrom_tableau
   !< A Runge-Kutta-Nystrom scheme for y'' = f(t, y).
   integer(I4P)           :: s = 0_I4P              !< Stages (0: unknown name).
   integer(I4P)           :: order = 0_I4P          !< Order (position and velocity).
   integer(I4P)           :: embedded_order = 0_I4P !< The embedded pair's order (0: none).
   real(R_P), allocatable :: c(:)                   !< Abscissae.
   real(R_P), allocatable :: abar(:,:)              !< The stages' weights of the forces (strictly lower).
   real(R_P), allocatable :: bbar(:)                !< The position's weights.
   real(R_P), allocatable :: b(:)                   !< The velocity's weights.
   real(R_P), allocatable :: bbar_hat(:)            !< The embedded position's weights.
   real(R_P), allocatable :: b_hat(:)               !< The embedded velocity's weights.
endtype nystrom_tableau

type :: nystrom_stepper
   !< A Runge-Kutta-Nystrom scheme driven stage by stage.
   type(nystrom_tableau)  :: nt                     !< The scheme.
   real(R_P), pointer     :: regs(:,:,:,:,:,:) => null() !< The stage state, then the s forces.
   real(R_P), pointer     :: at_d(:,:) => null()    !< abar transposed (column k: stage k's row), device.
   real(R_P), pointer     :: w_d(:,:) => null()     !< bbar, b, bbar - bbar_hat, b - b_hat (columns), device.
   integer(I4P)           :: lb(5) = 0_I4P, ub(5) = -1_I4P !< The field's bounds.
   integer(I4P)           :: k_active = 0_I4P       !< The active stage.
   contains
      procedure, pass(self) :: initialize    !< The scheme and the field's bounds.
      procedure, pass(self) :: destroy       !< Free the registers.
      procedure, pass(self) :: stages        !< Stages per step.
      procedure, pass(self) :: begin_step    !< A step begins.
      procedure, pass(self) :: begin_stage   !< Stage k's state.
      procedure, pass(self) :: end_stage     !< Stage k done.
      procedure, pass(self) :: finish_step   !< The update of q and p.
      procedure, pass(self) :: step_error    !< The embedded pair's error estimate.
      procedure, pass(self) :: stage_state   !< The active stage's state (rank-5 view).
      procedure, pass(self) :: rhs_register  !< Where the caller writes the active stage's force.
      procedure, pass(self) :: stage_time    !< c_k.
endtype nystrom_stepper

type :: stormer_stepper
   !< A Stormer (explicit) or Cowell (implicit) k-step scheme for y'' = f(t, y), driven stage by stage.
   character(16)          :: name = ''              !< stormer-k or cowell-k.
   logical                :: implicit = .false.     !< Cowell.
   integer(I4P)           :: k = 0_I4P              !< Steps.
   integer(I4P)           :: order = 0_I4P          !< Order.
   integer(I4P)           :: m = 1_I4P              !< Stages per step (Stormer 1; Cowell 2 or more).
   real(R_P), allocatable :: w(:)                   !< The weights, w(0:k-1) (Stormer) or w(0:k) (Cowell).
   real(R_P), pointer     :: coef_d(:,:) => null()  !< The weights by ring slot, a column per ring head (device): uploaded
                                                    !< once at initialize (#15 3.4), the head chooses the column.
   real(R_P), pointer     :: regs(:,:,:,:,:,:) => null() !< y_{n-1}, the k forces (a ring), the state, E, R.
   integer(I4P)           :: head = 1_I4P           !< The ring slot of f_n (1 .. k).
   integer(I4P)           :: lb(5) = 0_I4P, ub(5) = -1_I4P !< The field's bounds.
   integer(I4P)           :: k_active = 0_I4P       !< The active stage.
   logical                :: ready = .false.        !< The history is written (resume).
   contains
      procedure, pass(self) :: initialize => s_initialize       !< The scheme, the field's bounds, the stages.
      procedure, pass(self) :: destroy => s_destroy             !< Free the registers.
      procedure, pass(self) :: stages => s_stages               !< Stages per step.
      procedure, pass(self) :: history => s_history             !< A history level: 0 y_{n-1}, j f_{n-j}.
      procedure, pass(self) :: resume => s_resume               !< The history is written.
      procedure, pass(self) :: begin_step => s_begin_step       !< A step begins.
      procedure, pass(self) :: begin_stage => s_begin_stage     !< Stage k's state.
      procedure, pass(self) :: stage_state_is_q => s_stage_state_is_q !< Stage 1's state is q itself.
      procedure, pass(self) :: stage_state => s_stage_state     !< The active stage's state (stages >= 2).
      procedure, pass(self) :: rhs_register => s_rhs_register   !< Where the caller writes the stage's force.
      procedure, pass(self) :: stage_gamma => s_stage_gamma     !< Cowell: w_0 for the stages >= 2.
      procedure, pass(self) :: explicit_part => s_explicit_part !< Cowell: E (begin_stage(2) to finish_step).
      procedure, pass(self) :: end_stage => s_end_stage         !< Stage k done.
      procedure, pass(self) :: finish_step => s_finish_step     !< The new q; y_{n-1} and the ring advance.
endtype stormer_stepper

contains
   function nystrom(name) result(nt)
   !< The scheme of the catalogue named name (nt%s = 0 if unknown).
   character(*), intent(in) :: name !< Scheme name.
   type(nystrom_tableau)    :: nt   !< Scheme.

   select case(name)
   case('rkn-4')    ; call alloc(nt, 3_I4P, 4_I4P, 0_I4P)
   case('rkn-64')   ; call alloc(nt, 6_I4P, 6_I4P, 4_I4P)
   case('rkn-1210') ; call alloc(nt, 17_I4P, 12_I4P, 10_I4P)
   case default     ; return
   endselect
   ! the coefficients, generated by notes/nystrom-check.py --fortran from notes/methods/rkn/<name>.json
   select case(name)
   case('rkn-4')
      nt%c(2) = 0.5_R_P
      nt%c(3) = 1.0_R_P
      nt%bbar(1) = 0.1666666666666666666666666666666666666667_R_P
      nt%bbar(2) = 0.3333333333333333333333333333333333333333_R_P
      nt%b(1) = 0.1666666666666666666666666666666666666667_R_P
      nt%b(2) = 0.6666666666666666666666666666666666666667_R_P
      nt%b(3) = 0.1666666666666666666666666666666666666667_R_P
      nt%abar(2,1) = 0.125_R_P
      nt%abar(3,2) = 0.5_R_P
   case('rkn-64')
      nt%c(2) = 0.1_R_P
      nt%c(3) = 0.3_R_P
      nt%c(4) = 0.7_R_P
      nt%c(5) = 0.68_R_P
      nt%c(6) = 1.0_R_P
      nt%bbar(1) = 0.07049486461251167133520074696545284780579_R_P
      nt%bbar(2) = 0.04310344827586206896551724137931034482759_R_P
      nt%bbar(3) = 0.2814327485380116959064327485380116959064_R_P
      nt%bbar(4) = 0.3273809523809523809523809523809523809524_R_P
      nt%bbar(5) = -0.2224120138073378171595316892637272694922_R_P
      nt%b(1) = 0.07049486461251167133520074696545284780579_R_P
      nt%b(2) = 0.04789272030651340996168582375478927203065_R_P
      nt%b(3) = 0.402046783625730994152046783625730994152_R_P
      nt%b(4) = 1.091269841269841269841269841269841269841_R_P
      nt%b(5) = -0.6950375431479306786235365289491477171631_R_P
      nt%b(6) = 0.08333333333333333333333333333333333333333_R_P
      nt%bbar_hat(1) = 0.008565079365079365079365079365079365079365_R_P
      nt%bbar_hat(2) = 0.15746_R_P
      nt%bbar_hat(3) = 0.2135544444444444444444444444444444444444_R_P
      nt%bbar_hat(4) = 0.2484204761904761904761904761904761904762_R_P
      nt%bbar_hat(5) = -0.128_R_P
      nt%b_hat(1) = 0.008565079365079365079365079365079365079365_R_P
      nt%b_hat(2) = 0.1749555555555555555555555555555555555556_R_P
      nt%b_hat(3) = 0.3050777777777777777777777777777777777778_R_P
      nt%b_hat(4) = 0.828068253968253968253968253968253968254_R_P
      nt%b_hat(5) = -0.4_R_P
      nt%b_hat(6) = 0.08333333333333333333333333333333333333333_R_P
      nt%abar(2,1) = 0.005_R_P
      nt%abar(3,1) = -0.0004545454545454545454545454545454545454545_R_P
      nt%abar(3,2) = 0.04545454545454545454545454545454545454545_R_P
      nt%abar(4,1) = 0.09651515151515151515151515151515151515152_R_P
      nt%abar(4,2) = -0.06363636363636363636363636363636363636364_R_P
      nt%abar(4,3) = 0.2121212121212121212121212121212121212121_R_P
      nt%abar(5,1) = 0.1145076825396825396825396825396825396825_R_P
      nt%abar(5,2) = -0.1069262222222222222222222222222222222222_R_P
      nt%abar(5,3) = 0.2331342222222222222222222222222222222222_R_P
      nt%abar(5,4) = -0.00951568253968253968253968253968253968254_R_P
      nt%abar(6,1) = 0.07049486461251167133520074696545284780579_R_P
      nt%abar(6,2) = 0.04310344827586206896551724137931034482759_R_P
      nt%abar(6,3) = 0.2814327485380116959064327485380116959064_R_P
      nt%abar(6,4) = 0.3273809523809523809523809523809523809524_R_P
      nt%abar(6,5) = -0.2224120138073378171595316892637272694922_R_P
   case('rkn-1210')
      nt%c(2) = 0.02_R_P
      nt%c(3) = 0.04_R_P
      nt%c(4) = 0.1_R_P
      nt%c(5) = 0.1333333333333333333333333333333333333333_R_P
      nt%c(6) = 0.16_R_P
      nt%c(7) = 0.05_R_P
      nt%c(8) = 0.2_R_P
      nt%c(9) = 0.25_R_P
      nt%c(10) = 0.3333333333333333333333333333333333333333_R_P
      nt%c(11) = 0.5_R_P
      nt%c(12) = 0.5555555555555555555555555555555555555556_R_P
      nt%c(13) = 0.75_R_P
      nt%c(14) = 0.8571428571428571428571428571428571428571_R_P
      nt%c(15) = 0.9452162222720143401299574277391888863993_R_P
      nt%c(16) = 1.0_R_P
      nt%c(17) = 1.0_R_P
      nt%bbar(1) = 0.01212786851718541497688903954954288801233_R_P
      nt%bbar(7) = 0.08629746251568874443637922744111624697469_R_P
      nt%bbar(8) = 0.2525469581187147194323434493163185776171_R_P
      nt%bbar(9) = -0.1974186799326823033583079548858569280767_R_P
      nt%bbar(10) = 0.2031869190789725908092615610088713014795_R_P
      nt%bbar(11) = -0.02077580807771491661219335546909220230251_R_P
      nt%bbar(12) = 0.1096780487450201362501112378225783637301_R_P
      nt%bbar(13) = 0.03806513252646650573448787191046844353843_R_P
      nt%bbar(14) = 0.01163406880432422964409277092150432335029_R_P
      nt%bbar(15) = 0.00465802970402487868693615238454898567678_R_P
      nt%b(1) = 0.01212786851718541497688903954954288801233_R_P
      nt%b(7) = 0.09083943422704078361724129204328025997335_R_P
      nt%b(8) = 0.3156836976483933992904293116453982220214_R_P
      nt%b(9) = -0.2632249065769097378110772731811425707689_R_P
      nt%b(10) = 0.3047803786184588862138923415133069522192_R_P
      nt%b(11) = -0.04155161615542983322438671093818440460503_R_P
      nt%b(12) = 0.2467756096762953065627502851008013183927_R_P
      nt%b(13) = 0.1522605301058660229379514876418737741537_R_P
      nt%b(14) = 0.081438481630269607508649396450530263452_R_P
      nt%b(15) = 0.08502571193890811280080183268810684284445_R_P
      nt%b(16) = -0.009155189630077962873141002513513545695227_R_P
      nt%b(17) = 0.025_R_P
      nt%bbar_hat(1) = 0.01700870190700699175275446461887139853242_R_P
      nt%bbar_hat(7) = 0.07225933593083140694886000384628917149598_R_P
      nt%bbar_hat(8) = 0.3720261773267530453882105020665750223098_R_P
      nt%bbar_hat(9) = -0.4018211450093035214393402338631191593696_R_P
      nt%bbar_hat(10) = 0.3354550683013516666965840348956183022492_R_P
      nt%bbar_hat(11) = -0.131306501075331808430281840783434475768_R_P
      nt%bbar_hat(12) = 0.1894319066160486527226598364552047093567_R_P
      nt%bbar_hat(13) = 0.02684080204002904790536916558056721439148_R_P
      nt%bbar_hat(14) = 0.01630566560591792389351809331019836631641_R_P
      nt%bbar_hat(15) = 0.003799988356696594561665973873229450485632_R_P
      nt%b_hat(1) = 0.01700870190700699175275446461887139853242_R_P
      nt%b_hat(7) = 0.07606245887455937573564210931188333841682_R_P
      nt%b_hat(8) = 0.4650327216584413067352631275832187778872_R_P
      nt%b_hat(9) = -0.5357615266790713619191203118174922124929_R_P
      nt%b_hat(10) = 0.5031826024520275000448760523434274533738_R_P
      nt%b_hat(11) = -0.262613002150663616860563681566868951536_R_P
      nt%b_hat(12) = 0.4262217898861094686259846320242105960526_R_P
      nt%b_hat(13) = 0.1073632081601161916214766623222688575659_R_P
      nt%b_hat(14) = 0.1141396592414254672546266531713885642148_R_P
      nt%b_hat(15) = 0.06936338665004867700906029200909217798517_R_P
      nt%b_hat(16) = 0.02_R_P
      nt%abar(2,1) = 0.0002_R_P
      nt%abar(3,1) = 0.0002666666666666666666666666666666666666667_R_P
      nt%abar(3,2) = 0.0005333333333333333333333333333333333333333_R_P
      nt%abar(4,1) = 0.002916666666666666666666666666666666666667_R_P
      nt%abar(4,2) = -0.004166666666666666666666666666666666666667_R_P
      nt%abar(4,3) = 0.00625_R_P
      nt%abar(5,1) = 0.001646090534979423868312757201646090534979_R_P
      nt%abar(5,3) = 0.005486968449931412894375857338820301783265_R_P
      nt%abar(5,4) = 0.001755829903978052126200274348422496570645_R_P
      nt%abar(6,1) = 0.0019456_R_P
      nt%abar(6,3) = 0.007151746031746031746031746031746031746032_R_P
      nt%abar(6,4) = 0.002912711111111111111111111111111111111111_R_P
      nt%abar(6,5) = 0.0007899428571428571428571428571428571428571_R_P
      nt%abar(7,1) = 0.00056640625_R_P
      nt%abar(7,3) = 0.0008809730489417989417989417989417989417989_R_P
      nt%abar(7,4) = -0.0004369212962962962962962962962962962962963_R_P
      nt%abar(7,5) = 0.0003390066964285714285714285714285714285714_R_P
      nt%abar(7,6) = -9.946469907407407407407407407407407407407e-5_R_P
      nt%abar(8,1) = 0.003083333333333333333333333333333333333333_R_P
      nt%abar(8,4) = 0.001777777777777777777777777777777777777778_R_P
      nt%abar(8,5) = 0.0027_R_P
      nt%abar(8,6) = 0.001578282828282828282828282828282828282828_R_P
      nt%abar(8,7) = 0.01086060606060606060606060606060606060606_R_P
      nt%abar(9,1) = 0.003651839374801129713751191503375625959359_R_P
      nt%abar(9,3) = 0.003965171714072343066175572898069994202293_R_P
      nt%abar(9,4) = 0.003197258262930628223500934260910338965732_R_P
      nt%abar(9,5) = 0.008221467306855435369687018834012036441646_R_P
      nt%abar(9,6) = -0.001313092695957237983620138848625071279921_R_P
      nt%abar(9,7) = 0.009771586968064867815626094941467837295168_R_P
      nt%abar(9,8) = 0.003755769069232833794879326410789238415723_R_P
      nt%abar(10,1) = 0.003707241068718500810195655305211503611271_R_P
      nt%abar(10,3) = 0.005082045854555285980761081634785038572111_R_P
      nt%abar(10,4) = 0.001174708002175412044735691049426579049337_R_P
      nt%abar(10,5) = -0.02114762991512699149962297663619074820947_R_P
      nt%abar(10,6) = 0.06010463698107880812225735251356118888923_R_P
      nt%abar(10,7) = 0.02010573476850618818467487087769062464064_R_P
      nt%abar(10,8) = -0.02835075012293358084303667743684098896065_R_P
      nt%abar(10,9) = 0.01487956891858193275559055824791235796309_R_P
      nt%abar(11,1) = 0.03512537656073344153113082930519571100761_R_P
      nt%abar(11,3) = -0.008615749195138479103405760785452139821281_R_P
      nt%abar(11,4) = -0.005791448051007916521676322524704932732473_R_P
      nt%abar(11,5) = 1.945554823782615842394388104108221241908_R_P
      nt%abar(11,6) = -3.435123867456513596367871675744637852978_R_P
      nt%abar(11,7) = -0.1093070110747522175838925720009361550817_R_P
      nt%abar(11,8) = 2.349638311899516639432016108802301162017_R_P
      nt%abar(11,9) = -0.7560094086870229780271907297782006785432_R_P
      nt%abar(11,10) = 0.109528972221569264246502018618213644224_R_P
      nt%abar(12,1) = 0.02052779253748249665097205716718746032433_R_P
      nt%abar(12,3) = -0.007286446764480179917782479431492167396782_R_P
      nt%abar(12,4) = -0.002115355607961840240692595625491676640201_R_P
      nt%abar(12,5) = 0.9275807968723522242567680332347458361258_R_P
      nt%abar(12,6) = -1.652282484425736679073026733251558217379_R_P
      nt%abar(12,7) = -0.02107956300568656981919143669124424191196_R_P
      nt%abar(12,8) = 1.206536432620787154477088325363987890208_R_P
      nt%abar(12,9) = -0.4137144770010661413246624636455108499882_R_P
      nt%abar(12,10) = 0.09079873982809653759567957395155000696025_R_P
      nt%abar(12,11) = 0.005355552600533985049168706582146947351641_R_P
      nt%abar(13,1) = -0.143240788755455150458921091631572000393_R_P
      nt%abar(13,3) = 0.01252870377309181727784644802306192257811_R_P
      nt%abar(13,4) = 0.006826019163969827128681124117365636893034_R_P
      nt%abar(13,5) = -4.79955539557438726550216254291512896278_R_P
      nt%abar(13,6) = 5.698625043951941433791697941559404553465_R_P
      nt%abar(13,7) = 0.7553430369523645222494440287163287814126_R_P
      nt%abar(13,8) = -0.1275548785828108371754007965414904311448_R_P
      nt%abar(13,9) = -1.960592605111738432891332554229530643258_R_P
      nt%abar(13,10) = 0.9185609056635262409762342853406600702493_R_P
      nt%abar(13,11) = -0.2388008550528443105348270134019480582676_R_P
      nt%abar(13,12) = 0.1591108135723421551387401709628491312451_R_P
      nt%abar(14,1) = 0.8045019205520489486972307781340797034873_R_P
      nt%abar(14,3) = -0.01665852706701124517785162682612727255181_R_P
      nt%abar(14,4) = -0.0214158340426297348117314371909463613581_R_P
      nt%abar(14,5) = 16.82723592896246587020093535642484908878_R_P
      nt%abar(14,6) = -11.17283535717609792678829842413364179061_R_P
      nt%abar(14,7) = -3.377159297226323741488564755213079281941_R_P
      nt%abar(14,8) = -15.24332665536084564618176829386990073577_R_P
      nt%abar(14,9) = 17.17983573821541656202476840262347394522_R_P
      nt%abar(14,10) = -5.437719239823994645354137385555818108936_R_P
      nt%abar(14,11) = 1.387867161836465575512567788393787322176_R_P
      nt%abar(14,12) = -0.5925827732652811653476770291806483606093_R_P
      nt%abar(14,13) = 0.02960387317129735279615927945519634191302_R_P
      nt%abar(15,1) = -0.9132967666973580820962504826476947407234_R_P
      nt%abar(15,3) = 0.002411272575780517839244899461023598646508_R_P
      nt%abar(15,4) = 0.01765812269386174198206988392256059569249_R_P
      nt%abar(15,5) = -14.85164977972038382461285570879225322778_R_P
      nt%abar(15,6) = 2.158970867004575600307821615612617460773_R_P
      nt%abar(15,7) = 3.997915583117879901152827543367484116752_R_P
      nt%abar(15,8) = 28.43415180023223189845425149875032449248_R_P
      nt%abar(15,9) = -25.25936435494159843788433522354358405778_R_P
      nt%abar(15,10) = 7.733878542362237365534001411394706706106_R_P
      nt%abar(15,11) = -1.891302894847867461038258012897969724552_R_P
      nt%abar(15,12) = 1.001484507022471780366859592482566930179_R_P
      nt%abar(15,13) = 0.00464119959910905190510518247051836913378_R_P
      nt%abar(15,14) = 0.01121875502214895703397504990634168555665_R_P
      nt%abar(16,1) = -0.2751962972055939382060652270387676365146_R_P
      nt%abar(16,3) = 0.03661188877915492013422932855529192323348_R_P
      nt%abar(16,4) = 0.009789519688231562624650996716202314779069_R_P
      nt%abar(16,5) = -12.29306234588621030421472650901098551184_R_P
      nt%abar(16,6) = 14.20722645393790269429296659658848348009_R_P
      nt%abar(16,7) = 1.586647690678953683224819642722838612682_R_P
      nt%abar(16,8) = 2.457773532759594543903243469746394379786_R_P
      nt%abar(16,9) = -8.935193694403271905522590863741025993647_R_P
      nt%abar(16,10) = 4.373672731613406948393270775123931046715_R_P
      nt%abar(16,11) = -1.834718176544949163043444102640770929574_R_P
      nt%abar(16,12) = 1.159208528906149120780831983726127644834_R_P
      nt%abar(16,13) = -0.0172902531653839221518003422953246227118_R_P
      nt%abar(16,14) = 0.01932597790446076667276498753234313305804_R_P
      nt%abar(16,15) = 0.005204442937554993111849264015262159106749_R_P
      nt%abar(17,1) = 1.307639184740405758799945629832338566267_R_P
      nt%abar(17,3) = 0.01736410918974584186708799912955289976317_R_P
      nt%abar(17,4) = -0.01854445645426579502436211558797049585675_R_P
      nt%abar(17,5) = 14.81152203286772689684783562232341208279_R_P
      nt%abar(17,6) = 9.383176308482470907879221771263864818456_R_P
      nt%abar(17,7) = -5.228426199944542254147402455301063361317_R_P
      nt%abar(17,8) = -48.95128052584765080400934827429129894568_R_P
      nt%abar(17,9) = 38.29709603433792256255838758364694015523_R_P
      nt%abar(17,10) = -10.58738133697597970916190375053123568191_R_P
      nt%abar(17,11) = 2.433230437622627635851196187870571003321_R_P
      nt%abar(17,12) = -1.045340604257544428486524565126094844672_R_P
      nt%abar(17,13) = 0.07177320950867259451981848575083494459676_R_P
      nt%abar(17,14) = 0.00216221097080827826905505320026753400151_R_P
      nt%abar(17,15) = 0.007009595759602514236992827819881325015789_R_P
   endselect
   contains
      subroutine alloc(nt, s, p, pe)
      !< Room for s stages, the orders.
      type(nystrom_tableau), intent(inout) :: nt
      integer(I4P),          intent(in)    :: s, p, pe

      nt%s = s ; nt%order = p ; nt%embedded_order = pe
      allocate(nt%c(s), nt%abar(s,s), nt%bbar(s), nt%b(s), nt%bbar_hat(s), nt%b_hat(s))
      nt%c = 0._R_P ; nt%abar = 0._R_P ; nt%bbar = 0._R_P ; nt%b = 0._R_P ; nt%bbar_hat = 0._R_P ; nt%b_hat = 0._R_P
      endsubroutine alloc
   endfunction nystrom

   subroutine initialize(self, scheme, lb, ub)
   !< The scheme (NYSTROM_SCHEMES) and the field's bounds (rank 5, ghosts included): s + 1 registers.
   class(nystrom_stepper), intent(inout) :: self   !< Stepper.
   character(*),           intent(in)    :: scheme !< Scheme name.
   integer(I4P),           intent(in)    :: lb(5)  !< Lower bounds.
   integer(I4P),           intent(in)    :: ub(5)  !< Upper bounds.
   real(R_P), allocatable                :: w(:,:) !< The weights.
   integer(I4P)                          :: ierr   !< Status.

   call self%destroy
   self%nt = nystrom(scheme)
   if (self%nt%s == 0_I4P) error stop 'selah_nystrom: unknown scheme (NYSTROM_SCHEMES)'
   self%lb = lb ; self%ub = ub
   call dev_alloc(fptr_dev=self%regs, ubounds=[ub, self%nt%s + 1_I4P], lbounds=[lb, 1_I4P], init_value=0._R_P, &
                  ierr=ierr)
   if (ierr /= 0_I4P) error stop 'selah_nystrom: the registers could not be allocated'
   call dev_assign_to_device(dst=self%at_d, src=transpose(self%nt%abar))
   allocate(w(self%nt%s,4))
   w(:,1) = self%nt%bbar ; w(:,2) = self%nt%b
   w(:,3) = self%nt%bbar - self%nt%bbar_hat ; w(:,4) = self%nt%b - self%nt%b_hat
   call dev_assign_to_device(dst=self%w_d, src=w)
   self%k_active = 0_I4P
   endsubroutine initialize

   subroutine destroy(self)
   !< Free the registers.
   class(nystrom_stepper), intent(inout) :: self !< Stepper.

   call box_wait_all() ! no queue may still read what is freed (#15 D7)
   if (associated(self%regs)) call dev_free(self%regs)
   if (associated(self%at_d)) call dev_free(self%at_d)
   if (associated(self%w_d)) call dev_free(self%w_d)
   self%regs => null() ; self%at_d => null() ; self%w_d => null()
   self%k_active = 0_I4P
   endsubroutine destroy

   pure function stages(self) result(s)
   !< Stages (force evaluations) per step.
   class(nystrom_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                       :: s    !< Stages.

   s = self%nt%s
   endfunction stages

   pure function stage_time(self, k) result(c)
   !< Stage k's time, as a fraction of the step (c_k).
   class(nystrom_stepper), intent(in) :: self !< Stepper.
   integer(I4P),           intent(in) :: k    !< Stage.
   real(R_P)                          :: c    !< c_k.

   c = self%nt%c(k)
   endfunction stage_time

   subroutine begin_step(self)
   !< A step begins (stage 1 next).
   class(nystrom_stepper), intent(inout) :: self !< Stepper.

   if (.not. associated(self%regs)) error stop 'selah_nystrom: initialize first'
   self%k_active = 0_I4P
   endsubroutine begin_step

   subroutine begin_stage(self, k, bx, h, q, p)
   !< Stage k's state, Y_k = q + c_k h p + h^2 sum_{j<k} abar_kj F_j, into the stage-state register.
   class(nystrom_stepper), intent(inout) :: self            !< Stepper.
   integer(I4P),           intent(in)    :: k               !< Stage.
   type(box),              intent(in)    :: bx              !< Box.
   real(R_P),              intent(in)    :: h               !< Step.
   real(R_P),              intent(in)    :: q(SELAH_BOUNDS) !< Position.
   real(R_P),              intent(in)    :: p(SELAH_BOUNDS) !< Velocity.

   call box_device_only(bx, 'selah_nystrom')
   if (k /= self%k_active + 1_I4P .or. k > self%nt%s) error stop 'selah_nystrom: stages in order, 1 .. stages()'
   call k_stage(bx, k - 1_I4P, self%nt%c(k) * h, h * h, self%at_d(:,k), q, p, self%regs)
   self%k_active = k
   endsubroutine begin_stage

   subroutine end_stage(self, k)
   !< Stage k done (its force written).
   class(nystrom_stepper), intent(inout) :: self !< Stepper.
   integer(I4P),           intent(in)    :: k    !< Stage.

   if (k /= self%k_active) error stop 'selah_nystrom: end_stage of the active stage'
   endsubroutine end_stage

   subroutine finish_step(self, bx, h, q, p)
   !< q <- q + h p + h^2 sum bbar_k F_k, p <- p + h sum b_k F_k, after the last stage.
   class(nystrom_stepper), intent(inout) :: self            !< Stepper.
   type(box),              intent(in)    :: bx              !< Box.
   real(R_P),              intent(in)    :: h               !< Step.
   real(R_P),              intent(inout) :: q(SELAH_BOUNDS) !< Position.
   real(R_P),              intent(inout) :: p(SELAH_BOUNDS) !< Velocity.

   call box_device_only(bx, 'selah_nystrom')
   if (self%k_active /= self%nt%s) error stop 'selah_nystrom: finish_step after the last stage'
   call k_update(bx, self%nt%s, h, self%w_d, q, p, self%regs)
   self%k_active = 0_I4P
   endsubroutine finish_step

   subroutine step_error(self, bx, h, q, p, atol, rtol, emax, esum, ncells)
   !< After the last stage, before finish_step: the embedded pair's error of the position, h^2 sum (bbar - bbar_hat)_k
   !< F_k, and of the velocity, h sum (b - b_hat)_k F_k, each scaled by atol + rtol |its value| (q^n, p^n): the
   !< largest, the sum of the squares and the values counted (both quantities), for the caller to reduce.
   class(nystrom_stepper), intent(inout) :: self            !< Stepper.
   type(box),              intent(in)    :: bx              !< Box.
   real(R_P),              intent(in)    :: h               !< Step.
   real(R_P),              intent(in)    :: q(SELAH_BOUNDS) !< Position.
   real(R_P),              intent(in)    :: p(SELAH_BOUNDS) !< Velocity.
   real(R_P),              intent(in)    :: atol, rtol      !< Tolerances.
   real(R_P),              intent(out)   :: emax, esum      !< Largest scaled error, sum of the squares.
   integer(I8P),           intent(out)   :: ncells          !< Values counted.

   call box_device_only(bx, 'selah_nystrom')
   if (self%nt%embedded_order == 0_I4P) error stop 'selah_nystrom: step_error needs an embedded pair'
   if (self%k_active /= self%nt%s) error stop 'selah_nystrom: step_error after the last stage'
   call k_error(bx, self%nt%s, h, self%w_d, q, p, atol, rtol, self%regs, emax, esum, ncells)
   endsubroutine step_error

   function stage_state(self) result(u)
   !< The active stage's state, with the field's bounds.
   class(nystrom_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                 :: u(:,:,:,:,:) !< State.

   u(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,1)
   endfunction stage_state

   function rhs_register(self) result(r)
   !< Where the caller writes the active stage's force, with the field's bounds.
   class(nystrom_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                 :: r(:,:,:,:,:) !< Force.

   if (self%k_active < 1_I4P) error stop 'selah_nystrom: rhs_register inside a stage'
   r(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%k_active+1)
   endfunction rhs_register

   subroutine stormer_weights(name, w, order)
   !< The weights of stormer-k (w(0:k-1)) or cowell-k (w(0:k)), k = 1 .. 16, and the order; w unallocated for any
   !< other name. Generated by notes/stormer-check.py --fortran (exact rationals, 40 digits).
   character(*),           intent(in)  :: name  !< Scheme name.
   real(R_P), allocatable, intent(out) :: w(:)  !< Weights.
   integer(I4P),           intent(out) :: order !< Order.

   order = 0_I4P
   select case(name)
   case('stormer-1')
      allocate(w(0:0)) ; w = 0._R_P ; order = 2
      w(0) = 1.0000000000000000000000000000000000000000e0_R_P
   case('stormer-2')
      allocate(w(0:1)) ; w = 0._R_P ; order = 2
      w(0) = 1.0000000000000000000000000000000000000000e0_R_P
   case('stormer-3')
      allocate(w(0:2)) ; w = 0._R_P ; order = 3
      w(0) = 1.0833333333333333333333333333333333333333e0_R_P
      w(1) = -1.6666666666666666666666666666666666666667e-1_R_P
      w(2) = 8.3333333333333333333333333333333333333333e-2_R_P
   case('stormer-4')
      allocate(w(0:3)) ; w = 0._R_P ; order = 4
      w(0) = 1.1666666666666666666666666666666666666667e0_R_P
      w(1) = -4.1666666666666666666666666666666666666667e-1_R_P
      w(2) = 3.3333333333333333333333333333333333333333e-1_R_P
      w(3) = -8.3333333333333333333333333333333333333333e-2_R_P
   case('stormer-5')
      allocate(w(0:4)) ; w = 0._R_P ; order = 5
      w(0) = 1.2458333333333333333333333333333333333333e0_R_P
      w(1) = -7.3333333333333333333333333333333333333333e-1_R_P
      w(2) = 8.0833333333333333333333333333333333333333e-1_R_P
      w(3) = -4.0000000000000000000000000000000000000000e-1_R_P
      w(4) = 7.9166666666666666666666666666666666666667e-2_R_P
   case('stormer-6')
      allocate(w(0:5)) ; w = 0._R_P ; order = 6
      w(0) = 1.3208333333333333333333333333333333333333e0_R_P
      w(1) = -1.1083333333333333333333333333333333333333e0_R_P
      w(2) = 1.5583333333333333333333333333333333333333e0_R_P
      w(3) = -1.1500000000000000000000000000000000000000e0_R_P
      w(4) = 4.5416666666666666666666666666666666666667e-1_R_P
      w(5) = -7.5000000000000000000000000000000000000000e-2_R_P
   case('stormer-7')
      allocate(w(0:6)) ; w = 0._R_P ; order = 7
      w(0) = 1.3921792328042328042328042328042328042328e0_R_P
      w(1) = -1.5364087301587301587301587301587301587302e0_R_P
      w(2) = 2.6285218253968253968253968253968253968254e0_R_P
      w(3) = -2.5769179894179894179894179894179894179894e0_R_P
      w(4) = 1.5243551587301587301587301587301587301587e0_R_P
      w(5) = -5.0307539682539682539682539682539682539683e-1_R_P
      w(6) = 7.1345899470899470899470899470899470899471e-2_R_P
   case('stormer-8')
      allocate(w(0:7)) ; w = 0._R_P ; order = 8
      w(0) = 1.4603835978835978835978835978835978835979e0_R_P
      w(1) = -2.0138392857142857142857142857142857142857e0_R_P
      w(2) = 4.0608134920634920634920634920634920634921e0_R_P
      w(3) = -4.9640707671957671957671957671957671957672e0_R_P
      w(4) = 3.9115079365079365079365079365079365079365e0_R_P
      w(5) = -1.9353670634920634920634920634920634920635e0_R_P
      w(6) = 5.4877645502645502645502645502645502645503e-1_R_P
      w(7) = -6.8204365079365079365079365079365079365079e-2_R_P
   case('stormer-9')
      allocate(w(0:8)) ; w = 0._R_P ; order = 9
      w(0) = 1.5258793540564373897707231040564373897707e0_R_P
      w(1) = -2.5378053350970017636684303350970017636684e0_R_P
      w(2) = 5.8946946649029982363315696649029982363316e0_R_P
      w(3) = -8.6318331128747795414462081128747795414462e0_R_P
      w(4) = 8.4962108686067019400352733686067019400353e0_R_P
      w(5) = -5.6031294091710758377425044091710758377425e0_R_P
      w(6) = 2.3826576278659611992945326278659611992945e0_R_P
      w(7) = -5.9217041446208112874779541446208112874780e-1_R_P
      w(8) = 6.5495756172839506172839506172839506172840e-2_R_P
   case('stormer-10')
      allocate(w(0:9)) ; w = 0._R_P ; order = 10
      w(0) = 1.5890197861552028218694885361552028218695e0_R_P
      w(1) = -3.1060692239858906525573192239858906525573e0_R_P
      w(2) = 8.1677502204585537918871252204585537918871e0_R_P
      w(3) = -1.3935629409171075837742504409171075837743e1_R_P
      w(4) = 1.6451905313051146384479717813051146384480e1_R_P
      w(5) = -1.3558823853615520282186948853615520282187e1_R_P
      w(6) = 7.6864539241622574955908289241622574955908e0_R_P
      w(7) = -2.8652259700176366843033509700176366843034e0_R_P
      w(8) = 6.3375964506172839506172839506172839506173e-1_R_P
      w(9) = -6.3140432098765432098765432098765432098765e-2_R_P
   case('stormer-11')
      allocate(w(0:10)) ; w = 0._R_P ; order = 11
      w(0) = 1.6500924360169151835818502485169151835819e0_R_P
      w(1) = -3.7167957226030142696809363476030142696809e0_R_P
      w(2) = 1.0916019464235610068943402276735610068943e1_R_P
      w(3) = -2.1264347392576559243225909892576559243226e1_R_P
      w(4) = 2.9277161784010742344075677409010742344076e1_R_P
      w(5) = -2.8949131618767035433702100368767035433702e1_R_P
      w(6) = 2.0511710395121853455186788520121853455187e1_R_P
      w(7) = -1.0193943953423120089786756453423120089787e1_R_P
      w(8) = 3.3820288888387846721180054513387846721180e0_R_P
      w(9) = -6.7386693071588904922238255571588904922238e-1_R_P
      w(10) = 6.1072649861712361712361712361712361712362e-2_R_P
   case('stormer-12')
      allocate(w(0:11)) ; w = 0._R_P ; order = 12
      w(0) = 1.7093330001402918069584736251402918069585e0_R_P
      w(1) = -4.3684419279601571268237934904601571268238e0_R_P
      w(2) = 1.4174250491021324354657687991021324354658e1_R_P
      w(3) = -3.1039040472933702100368767035433702100369e1_R_P
      w(4) = 4.8826547944725028058361391694725028058361e1_R_P
      w(5) = -5.6318272243767035433702100368767035433702e1_R_P
      w(6) = 4.7880851020121853455186788520121853455187e1_R_P
      w(7) = -2.9743330114137405804072470739137405804072e1_R_P
      w(8) = 1.3156721969195927529260862594195927529261e1_R_P
      w(9) = -3.9320979575016033349366682700016033349367e0_R_P
      w(10) = 7.1271885521885521885521885521885521885522e-1_R_P
      w(11) = -5.9240564123376623376623376623376623376623e-2_R_P
   case('stormer-13')
      allocate(w(0:12)) ; w = 0._R_P ; order = 13
      w(0) = 1.7669366259777449426920326391225862125333e0_R_P
      w(1) = -5.0596854380095947556265016582476899937217e0_R_P
      w(2) = 1.7976089796293231313072582913852755122596e1_R_P
      w(3) = -4.3711838157173391961751750111538471326831e1_R_P
      w(4) = 7.7340342734264330246473103615960758817902e1_R_P
      w(5) = -1.0194034390702991893468083944274420464897e2_R_P
      w(6) = 1.0110660129392855087299531743976188420633e2_R_P
      w(7) = -7.5365401777400289305051209813114575019337e1_R_P
      w(8) = 4.1670516758735229717372574515431658288801e1_R_P
      w(9) = -1.6604895641741293196319651346106372561399e1_R_P
      w(10) = 4.5145581604907621772701137780502859867939e0_R_P
      w(11) = -7.5048407417281425217933154441090949027457e-1_R_P
      w(12) = 5.7603625837453135733559013982294405574829e-2_R_P
   case('stormer-14')
      allocate(w(0:13)) ; w = 0._R_P ; order = 14
      w(0) = 1.8230666068622521168817465113761410057706e0_R_P
      w(1) = -5.7893751895081880200927819975439023058071e0_R_P
      w(2) = 2.2354228305284790899870264949630028995108e1_R_P
      w(3) = -5.9765012690142443780009917576055142192708e1_R_P
      w(4) = 1.1747327906668695979211852227725243598259e2_R_P
      w(5) = -1.7417962930539065211684259303306922354541e2_R_P
      w(6) = 1.9742564849174286178254432222686190940159e2_R_P
      w(7) = -1.7168444897521460021460021460021460021460e2_R_P
      w(8) = 1.1390980215709596289953432810575667718525e2_R_P
      w(9) = -5.6737831974163922741965070007398049726092e1_R_P
      w(10) = 2.0567732693459813995528281242566956852671e1_R_P
      w(11) = -5.1286225831643738389770135801881833627865e0_R_P
      w(12) = 7.8729337733604640019983935327850671766016e-1_R_P
      w(13) = -5.6129980884507174189713872253554793237333e-2_R_P
   case('stormer-15')
      allocate(w(0:14)) ; w = 0._R_P ; order = 15
      w(0) = 1.8778609859693232640212358025409171793652e0_R_P
      w(1) = -6.5564964970071840800456320738507687361303e0_R_P
      w(2) = 2.7340516804028265289563790445624660792209e1_R_P
      w(3) = -7.9710166685116341338784019560033669381112e1_R_P
      w(4) = 1.7232245255286517807874730273319338575070e2_R_P
      w(5) = -2.8387797627774708869010015394495112308163e2_R_P
      w(6) = 3.6197316895027751664243066359468475870592e2_R_P
      w(7) = -3.5973875807068277719732746187772642799098e2_R_P
      w(8) = 2.7845732261563061775942066947357952648958e2_R_P
      w(9) = -1.6643617894652035931522263091927994926231e2_R_P
      w(10) = 7.5416906179638032282157061698507906620781e1_R_P
      w(11) = -2.5073776578138271397751115564166710551190e1_R_P
      w(12) = 5.7735818760795207898933648492731385147611e0_R_P
      w(13) = -8.2325128838350323414256394856042122356055e-1_R_P
      w(14) = 5.4794379107071147139489291164776173594516e-2_R_P
   case('stormer-16')
      allocate(w(0:15)) ; w = 0._R_P ; order = 16
      w(0) = 1.9314375797142896459474942720092631909210e0_R_P
      w(1) = -7.3601454031816798089395091158759589094686e0_R_P
      w(2) = 3.2966059147249735391820929739800992005578e1_R_P
      w(3) = -1.0408751683907604511523162316813110463904e2_R_P
      w(4) = 2.4545450301474428940809011355748569152449e2_R_P
      w(5) = -4.4476848729388113361465433775839419578397e2_R_P
      w(6) = 6.3012402064383425818335430328375654654314e2_R_P
      w(7) = -7.0450413881954144489280071290653301235312e2_R_P
      w(8) = 6.2322270336448928545489392050238611085172e2_R_P
      w(9) = -4.3458703064007710085614627060835173709953e2_R_P
      w(10) = 2.3630741719577207720671124551195097932311e2_R_P
      w(11) = -9.8205827040017382727093926388459016324978e1_R_P
      w(12) = 3.0150932030039224566340968457370573772690e1_R_P
      w(13) = -6.4487936316049733363997032427367524369288e0_R_P
      w(14) = 8.5844328528156687603336633318996634693284e-1_R_P
      w(15) = -5.3576593744966381926258469468346011555888e-2_R_P
   case('cowell-1')
      allocate(w(0:1)) ; w = 0._R_P ; order = 2
      w(1) = 1.0000000000000000000000000000000000000000e0_R_P
   case('cowell-2')
      allocate(w(0:2)) ; w = 0._R_P ; order = 4
      w(0) = 8.3333333333333333333333333333333333333333e-2_R_P
      w(1) = 8.3333333333333333333333333333333333333333e-1_R_P
      w(2) = 8.3333333333333333333333333333333333333333e-2_R_P
   case('cowell-3')
      allocate(w(0:3)) ; w = 0._R_P ; order = 4
      w(0) = 8.3333333333333333333333333333333333333333e-2_R_P
      w(1) = 8.3333333333333333333333333333333333333333e-1_R_P
      w(2) = 8.3333333333333333333333333333333333333333e-2_R_P
   case('cowell-4')
      allocate(w(0:4)) ; w = 0._R_P ; order = 5
      w(0) = 7.9166666666666666666666666666666666666667e-2_R_P
      w(1) = 8.5000000000000000000000000000000000000000e-1_R_P
      w(2) = 5.8333333333333333333333333333333333333333e-2_R_P
      w(3) = 1.6666666666666666666666666666666666666667e-2_R_P
      w(4) = -4.1666666666666666666666666666666666666667e-3_R_P
   case('cowell-5')
      allocate(w(0:5)) ; w = 0._R_P ; order = 6
      w(0) = 7.5000000000000000000000000000000000000000e-2_R_P
      w(1) = 8.7083333333333333333333333333333333333333e-1_R_P
      w(2) = 1.6666666666666666666666666666666666666667e-2_R_P
      w(3) = 5.8333333333333333333333333333333333333333e-2_R_P
      w(4) = -2.5000000000000000000000000000000000000000e-2_R_P
      w(5) = 4.1666666666666666666666666666666666666667e-3_R_P
   case('cowell-6')
      allocate(w(0:6)) ; w = 0._R_P ; order = 7
      w(0) = 7.1345899470899470899470899470899470899471e-2_R_P
      w(1) = 8.9275793650793650793650793650793650793651e-1_R_P
      w(2) = -3.8144841269841269841269841269841269841270e-2_R_P
      w(3) = 1.3141534391534391534391534391534391534392e-1_R_P
      w(4) = -7.9811507936507936507936507936507936507937e-2_R_P
      w(5) = 2.6091269841269841269841269841269841269841e-2_R_P
      w(6) = -3.6541005291005291005291005291005291005291e-3_R_P
   case('cowell-7')
      allocate(w(0:7)) ; w = 0._R_P ; order = 8
      w(0) = 6.8204365079365079365079365079365079365079e-2_R_P
      w(1) = 9.1474867724867724867724867724867724867725e-1_R_P
      w(2) = -1.0411706349206349206349206349206349206349e-1_R_P
      w(3) = 2.4136904761904761904761904761904761904762e-1_R_P
      w(4) = -1.8976521164021164021164021164021164021164e-1_R_P
      w(5) = 9.2063492063492063492063492063492063492063e-2_R_P
      w(6) = -2.5644841269841269841269841269841269841270e-2_R_P
      w(7) = 3.1415343915343915343915343915343915343915e-3_R_P
   case('cowell-8')
      allocate(w(0:8)) ; w = 0._R_P ; order = 9
      w(0) = 6.5495756172839506172839506172839506172840e-2_R_P
      w(1) = 9.3641754850088183421516754850088183421517e-1_R_P
      w(2) = -1.7995811287477954144620811287477954144621e-1_R_P
      w(3) = 3.9305114638447971781305114638447971781305e-1_R_P
      w(4) = -3.7936783509700176366843033509700176366843e-1_R_P
      w(5) = 2.4374559082892416225749559082892416225750e-1_R_P
      w(6) = -1.0148589065255731922398589065255731922399e-1_R_P
      w(7) = 2.4810405643738977072310405643738977072310e-2_R_P
      w(8) = -2.7086089065255731922398589065255731922399e-3_R_P
   case('cowell-9')
      allocate(w(0:9)) ; w = 0._R_P ; order = 10
      w(0) = 6.3140432098765432098765432098765432098765e-2_R_P
      w(1) = 9.5761546516754850088183421516754850088183e-1_R_P
      w(2) = -2.6474977954144620811287477954144620811287e-1_R_P
      w(3) = 5.9089836860670194003527336860670194003527e-1_R_P
      w(4) = -6.7613866843033509700176366843033509700176e-1_R_P
      w(5) = 5.4051642416225749559082892416225749559083e-1_R_P
      w(6) = -2.9933311287477954144620811287477954144621e-1_R_P
      w(7) = 1.0960207231040564373897707231040564373898e-1_R_P
      w(8) = -2.3906525573192239858906525573192239858907e-2_R_P
      w(9) = 2.3553240740740740740740740740740740740741e-3_R_P
   case('cowell-10')
      allocate(w(0:10)) ; w = 0._R_P ; order = 11
      w(0) = 6.1072649861712361712361712361712361712362e-2_R_P
      w(1) = 9.7829328753807920474587141253807920474587e-1_R_P
      w(2) = -3.5779998020883437550104216770883437550104e-1_R_P
      w(3) = 8.3903223705307038640371973705307038640372e-1_R_P
      w(4) = -1.1103729382114798781465448132114798781465e0_R_P
      w(5) = 1.0615975478996312329645662978996312329646e0_R_P
      w(6) = -7.3356738265592432259098925765592432259099e-1_R_P
      w(7) = 3.5773594075677409010742344075677409010742e-1_R_P
      w(8) = -1.1695672624058040724707391374058040724707e-1_R_P
      w(9) = 2.3033146444604777938111271444604777938111e-2_R_P
      w(10) = -2.0677822370530703864037197370530703864037e-3_R_P
   case('cowell-11')
      allocate(w(0:11)) ; w = 0._R_P ; order = 12
      w(0) = 5.9240564123376623376623376623376623376623e-2_R_P
      w(1) = 9.9844623065977232643899310565977232643899e-1_R_P
      w(2) = -4.5856469581729998396665063331729998396665e-1_R_P
      w(3) = 1.1413263838784672118005451338784672118005e0_R_P
      w(4) = -1.7149612318622735289401956068622735289402e0_R_P
      w(5) = 1.9080211590107423440756774090107423440757e0_R_P
      w(6) = -1.5799909937670354337021003687670354337021e0_R_P
      w(7) = 9.6232423440756774090107423440756774090107e-1_R_P
      w(8) = -4.1925087306597723264389931056597723264390e-1_R_P
      w(9) = 1.2379786205307038640371973705307038640372e-1_R_P
      w(10) = -2.2220725358746192079525412858746192079525e-2_R_P
      w(11) = 1.8320857383357383357383357383357383357383e-3_R_P
   case('cowell-12')
      allocate(w(0:12)) ; w = 0._R_P ; order = 13
      w(0) = 5.7603625837453135733559013982294405574829e-2_R_P
      w(1) = 1.0180894900908541781557654573527589400605e0_R_P
      w(2) = -5.6660262268825016840889856762872635888509e-1_R_P
      w(3) = 1.5014528067816344932747049149165551281953e0_R_P
      w(4) = -2.5252456833943999122570551141979713408285e0_R_P
      w(5) = 3.2044762814621445573826526207478588430969e0_R_P
      w(6) = -3.0925219699603380158935714491270046825602e0_R_P
      w(7) = 2.2587793568589699542080494461446842399223e0_R_P
      w(8) = -1.2295353245981036159607588179016750445322e0_R_P
      w(9) = 4.8392428495623766787787951809115830279851e-1_R_P
      w(10) = -1.3025865222969637652177334717017256699796e-1_R_P
      w(11) = 2.1475345169417590052510687431322351957273e-2_R_P
      w(12) = -1.6369382859234876430643626410822178017945e-3_R_P
   case('cowell-13')
      allocate(w(0:13)) ; w = 0._R_P ; order = 14
      w(0) = 5.6129980884507174189713872253554793237333e-2_R_P
      w(1) = 1.0372468744791516782257522998263739004480e0_R_P
      w(2) = -6.8154692901803516882881962247041612120977e-1_R_P
      w(3) = 1.9229152633241794948144154493360842567192e0_R_P
      w(4) = -3.5789018247507624161063314502467941621381e0_R_P
      w(5) = 5.1010573359035970643113500256357399214542e0_R_P
      w(6) = -5.6212967092156080251318346556441794537033e0_R_P
      w(7) = 4.7875540961142399634463126526618590110654e0_R_P
      w(8) = -3.1261163790395561228894562227895561228895e0_R_P
      w(9) = 1.5375804263126001717271558541399811241081e0_R_P
      w(10) = -5.5172110877224137806148388158970169552180e-1_R_P
      w(11) = 1.3641965149920259047243174227301211428196e-1_R_P
      w(12) = -2.0794322674220987713051205114697178189242e-2_R_P
      w(13) = 1.4736449529459615438451417287396123374959e-3_R_P
   case('cowell-14')
      allocate(w(0:14)) ; w = 0._R_P ; order = 15
      w(0) = 5.4794379107071147139489291164776173594516e-2_R_P
      w(1) = 1.0559452993632560569288964350692745754474e0_R_P
      w(2) = -8.0308669076471363039925650154927050870613e-1_R_P
      w(3) = 2.4090743103108933410961629656515018067046e0_R_P
      w(4) = -4.9158392039642254933811371201141924245981e0_R_P
      w(5) = 7.7749320943305232188609613653705364463742e0_R_P
      w(6) = -9.6321088468559972569562516652463742410832e0_R_P
      w(7) = 9.3713393962746847998170749493500816252139e0_R_P
      w(8) = -7.1369285166799453547138732323917509102694e0_R_P
      w(9) = 4.2114551847395263262767671938747776490281e0_R_P
      w(10) = -1.8886584879857044553362895514570999579818e0_R_P
      w(11) = 6.2257869848591643675417925858842966426741e-1_R_P
      w(12) = -1.4233408442089944928348808419355156568560e-1_R_P
      w(13) = 2.0172069837050340246989276971640287336936e-2_R_P
      w(14) = -1.3356017774360270502245810887786196428172e-3_R_P
   case('cowell-15')
      allocate(w(0:15)) ; w = 0._R_P ; order = 16
      w(0) = 5.3576593744966381926258469468346011555888e-2_R_P
      w(1) = 1.0742120797948275351273587605157270060268e0_R_P
      w(2) = -9.3095415378571397778849277967443752276204e-1_R_P
      w(3) = 2.9631666500685615131161868375272255342802e0_R_P
      w(4) = -6.5781162232372300094412087357413636073248e0_R_P
      w(5) = 1.1431941536731133154193118919750313048373e1_R_P
      w(6) = -1.5727124584190347149176514255879335244415e1_R_P
      w(7) = 1.7207788201418848946957412565878174343783e1_R_P
      w(8) = -1.4973377321824109501854210848919843628838e1_R_P
      w(9) = 1.0306470922073876218497029784507738652359e1_R_P
      w(10) = -5.5456679303863143906684471058368765599806e0_R_P
      w(11) = 2.2848557177589209528142508742156008469941e0_R_P
      w(12) = -6.9642642417856762130351195606927529326118e-1_R_P
      w(13) = 1.4803953285805068763622555509680730139284e-1_R_P
      w(14) = -1.9602382209007505248686906535231050222232e-2_R_P
      w(15) = 1.2177853621047652132308216964301620386276e-3_R_P
   case('cowell-16')
      allocate(w(0:16)) ; w = 0._R_P ; order = 17
      w(0) = 5.2460247680248764811640887997356510687769e-2_R_P
      w(1) = 1.0920736168303094089612400640515590199167e0_R_P
      w(2) = -1.0649156815518280315426025561931776269363e0_R_P
      w(3) = 3.5883204463104270973020324612813460204268e0_R_P
      w(4) = -8.6098660610232931580452070129422551873014e0_R_P
      w(5) = 1.6308141147417684710842714785032452840317e1_R_P
      w(6) = -2.4666823870449025003034106675563258196311e1_R_P
      w(7) = 2.9978787181788388738182544593998064275064e1_R_P
      w(8) = -2.9340751174739841766982484380554719801530e1_R_P
      w(9) = 2.3077469902443416009722161812627628583641e1_R_P
      w(10) = -1.4485367216644992244526039525520799511877e1_R_P
      w(11) = 7.1610553284454725094638467394977406389379e0_R_P
      w(12) = -2.7281762619646307699075102332701668732377e0_R_P
      w(13) = 7.7319332909991627182207117885092778753947e-1_R_P
      w(14) = -1.5356390997512155900279668305397115439651e-1_R_P
      w(15) = 1.9079322397586639047112125232262175928531e-2_R_P
      w(16) = -1.1163460647176171146175814709895008681190e-3_R_P
   endselect
   endsubroutine stormer_weights

   subroutine s_initialize(self, scheme, lb, ub, stages)
   !< stormer-k or cowell-k, the field's bounds (rank 5), the stages (Cowell: default 2, the fixed point's).
   class(stormer_stepper), intent(inout)        :: self   !< Stepper.
   character(*),           intent(in)           :: scheme !< Scheme name.
   integer(I4P),           intent(in)           :: lb(5)  !< Lower bounds.
   integer(I4P),           intent(in)           :: ub(5)  !< Upper bounds.
   integer(I4P),           intent(in), optional :: stages !< Stages per step (Cowell, >= 2).
   integer(I4P)                                 :: ierr   !< Status.

   call self%destroy
   call stormer_weights(scheme, self%w, self%order)
   if (.not. allocated(self%w)) error stop 'selah_nystrom: unknown scheme (stormer-<k>, cowell-<k>, k = 1 .. 16)'
   self%name = scheme ; self%implicit = scheme(1:6) == 'cowell'
   self%k = merge(size(self%w) - 1, size(self%w), self%implicit)
   self%m = merge(2_I4P, 1_I4P, self%implicit)
   if (present(stages) .and. self%implicit) self%m = max(2_I4P, stages)
   self%lb = lb ; self%ub = ub
   call dev_alloc(fptr_dev=self%regs, ubounds=[ub, self%k + 4_I4P], lbounds=[lb, 1_I4P], init_value=0._R_P, ierr=ierr)
   if (ierr /= 0_I4P) error stop 'selah_nystrom: the registers could not be allocated'
   block ! the weights by ring slot for every head (#15 3.4): Cowell's stage 2 w_{j+1}, Stormer's update w_j, of f_{n-j}
      real(R_P)    :: c(self%k,self%k)
      integer(I4P) :: hd, j
      c = 0._R_P
      do hd=1, self%k
         do j=0, self%k - 1_I4P
            if (self%implicit) then ! not merge: both its arguments are evaluated, and Stormer's w(j + 1) may not exist
               c(mod(hd - 1_I4P + j, self%k) + 1_I4P, hd) = self%w(j + 1)
            else
               c(mod(hd - 1_I4P + j, self%k) + 1_I4P, hd) = self%w(j)
            endif
         enddo
      enddo
      call dev_assign_to_device(dst=self%coef_d, src=c)
   endblock
   self%head = 1_I4P ; self%k_active = 0_I4P ; self%ready = .false.
   endsubroutine s_initialize

   subroutine s_destroy(self)
   !< Free the registers.
   class(stormer_stepper), intent(inout) :: self !< Stepper.

   call box_wait_all() ! no queue may still read what is freed (#15 D7)
   if (associated(self%regs)) call dev_free(self%regs)
   if (associated(self%coef_d)) call dev_free(self%coef_d)
   self%regs => null() ; self%coef_d => null()
   if (allocated(self%w)) deallocate(self%w)
   self%k = 0_I4P ; self%ready = .false.
   endsubroutine s_destroy

   pure function s_stages(self) result(s)
   !< Stages per step.
   class(stormer_stepper), intent(in) :: self !< Stepper.
   integer(I4P)                       :: s    !< Stages.

   s = self%m
   endfunction s_stages

   function s_history(self, level) result(h)
   !< A history level, with the field's bounds: 0, y_{n-1}; j = 1 .. k - 1, f_{n-j}. Written by the caller before the
   !< first step (then `resume`); afterwards the scheme's own.
   class(stormer_stepper), intent(in) :: self         !< Stepper.
   integer(I4P),           intent(in) :: level        !< Level.
   real(R_P), pointer                 :: h(:,:,:,:,:) !< Level.
   integer(I4P)                       :: slot         !< Register.

   if (level < 0_I4P .or. level > self%k - 1_I4P) error stop 'selah_nystrom: history level 0 .. k - 1'
   slot = 1_I4P
   if (level > 0_I4P) slot = 1_I4P + ring(self, level)
   h(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,slot)
   endfunction s_history

   pure function ring(self, j) result(slot)
   !< The ring slot of f_{n-j} (j = 0 .. k - 1).
   class(stormer_stepper), intent(in) :: self !< Stepper.
   integer(I4P),           intent(in) :: j    !< Age.
   integer(I4P)                       :: slot !< Slot, 1 .. k.

   slot = mod(self%head - 1_I4P + j, self%k) + 1_I4P
   endfunction ring

   subroutine s_resume(self)
   !< The history is written: steps may begin.
   class(stormer_stepper), intent(inout) :: self !< Stepper.

   self%ready = .true.
   endsubroutine s_resume

   subroutine s_begin_step(self)
   !< A step begins (stage 1, on q, next).
   class(stormer_stepper), intent(inout) :: self !< Stepper.

   if (.not. self%ready) error stop 'selah_nystrom: write the history, then resume, before the first step'
   self%k_active = 0_I4P
   endsubroutine s_begin_step

   subroutine s_begin_stage(self, k, bx, h, q)
   !< Stage k: 1, on q (its force f_n into the ring); Cowell k = 2, E = 2 q - y_{n-1} + h^2 sum_{j>=1} w_j f_{n+1-j}
   !< and the first iterate E + gamma f_n; k > 2, E + gamma R(the previous state), in place.
   class(stormer_stepper), intent(inout) :: self            !< Stepper.
   integer(I4P),           intent(in)    :: k               !< Stage.
   type(box),              intent(in)    :: bx              !< Box.
   real(R_P),              intent(in)    :: h               !< Step.
   real(R_P),              intent(inout) :: q(SELAH_BOUNDS) !< Solution, y_n.

   call box_device_only(bx, 'selah_nystrom')
   if (k /= self%k_active + 1_I4P .or. k > self%m) error stop 'selah_nystrom: stages in order, 1 .. stages()'
   if (k == 2_I4P) then
      ! w_{j+1} f_{n-j} by ring slot: the head's column, resident since initialize (#15 3.4)
      call k_two_step(bx, self%k, h * h, self%coef_d(:,self%head), q, self%regs, self%k + 3_I4P, .false.)
      call k_axpby(bx, h * h * self%w(0), self%regs(:,:,:,:,:,self%k+3), self%regs(:,:,:,:,:,1+self%head), &
                   self%regs(:,:,:,:,:,self%k+2))
   elseif (k > 2_I4P) then
      call k_axpby(bx, h * h * self%w(0), self%regs(:,:,:,:,:,self%k+3), self%regs(:,:,:,:,:,self%k+4), &
                   self%regs(:,:,:,:,:,self%k+2))
   endif
   self%k_active = k
   endsubroutine s_begin_stage

   pure function s_stage_state_is_q(self, k) result(yes)
   !< Stage 1's state is q.
   class(stormer_stepper), intent(in) :: self !< Stepper.
   integer(I4P),           intent(in) :: k    !< Stage.
   logical                            :: yes  !< On q.

   yes = k == 1_I4P
   endfunction s_stage_state_is_q

   function s_stage_state(self) result(u)
   !< The state of a stage >= 2 (Cowell), with the field's bounds.
   class(stormer_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                 :: u(:,:,:,:,:) !< State.

   u(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%k+2)
   endfunction s_stage_state

   function s_rhs_register(self) result(r)
   !< Where the caller writes the active stage's force: stage 1, f_n (the ring's head); later stages, their own.
   class(stormer_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                 :: r(:,:,:,:,:) !< Force.
   integer(I4P)                       :: slot         !< Register.

   slot = merge(1_I4P + self%head, self%k + 4_I4P, self%k_active == 1_I4P)
   r(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,slot)
   endfunction s_rhs_register

   pure function s_stage_gamma(self, k) result(g)
   !< Cowell: w_0 for the stages >= 2 (the implicit stage is y = E + gamma f(y), gamma = h^2 w_0); 0 otherwise.
   class(stormer_stepper), intent(in) :: self !< Stepper.
   integer(I4P),           intent(in) :: k    !< Stage.
   real(R_P)                          :: g    !< gamma / h^2.

   g = 0._R_P
   if (self%implicit .and. k >= 2_I4P) g = self%w(0)
   endfunction s_stage_gamma

   function s_explicit_part(self) result(e)
   !< Cowell: E, from begin_stage(2) to finish_step, with the field's bounds.
   class(stormer_stepper), intent(in) :: self         !< Stepper.
   real(R_P), pointer                 :: e(:,:,:,:,:) !< E.

   e(self%lb(1):,self%lb(2):,self%lb(3):,self%lb(4):,self%lb(5):) => self%regs(:,:,:,:,:,self%k+3)
   endfunction s_explicit_part

   subroutine s_end_stage(self, k)
   !< Stage k done.
   class(stormer_stepper), intent(inout) :: self !< Stepper.
   integer(I4P),           intent(in)    :: k    !< Stage.

   if (k /= self%k_active) error stop 'selah_nystrom: end_stage of the active stage'
   endsubroutine s_end_stage

   subroutine s_finish_step(self, bx, h, q)
   !< Stormer: q = 2 q - y_{n-1} + h^2 sum_j w_j f_{n-j}; Cowell: q = E + gamma R(the last state); then y_{n-1} = the
   !< old q and the ring advances (f_n becomes f_{n-1}).
   class(stormer_stepper), intent(inout) :: self            !< Stepper.
   type(box),              intent(in)    :: bx              !< Box.
   real(R_P),              intent(in)    :: h               !< Step.
   real(R_P),              intent(inout) :: q(SELAH_BOUNDS) !< Solution.

   call box_device_only(bx, 'selah_nystrom')
   if (self%k_active /= self%m) error stop 'selah_nystrom: finish_step after the last stage'
   if (self%implicit) then
      call k_copy(bx, q, self%regs(:,:,:,:,:,1))
      call k_axpby(bx, h * h * self%w(0), self%regs(:,:,:,:,:,self%k+3), self%regs(:,:,:,:,:,self%k+4), q)
   else
      ! w_j f_{n-j} by ring slot: the head's column, resident since initialize (#15 3.4)
      call k_two_step(bx, self%k, h * h, self%coef_d(:,self%head), q, self%regs, 0_I4P, .true.)
   endif
   self%head = mod(self%head - 2_I4P + self%k, self%k) + 1_I4P ! f_{n+1} next at the oldest slot
   self%k_active = 0_I4P
   endsubroutine s_finish_step

   ! ---- kernels

   subroutine k_stage(bx, n, ch, h2, coef, q, p, regs)
   !< regs(1) = q + ch p + h2 sum_{j<=n} coef(j) regs(j+1).
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: n                     !< Forces summed.
   real(R_P),    intent(in)    :: ch, h2                !< c_k h, h^2.
   real(R_P),    intent(in)    :: coef(1:)              !< Row k of abar (device).
   real(R_P),    intent(in)    :: q(SELAH_BOUNDS)       !< Position.
   real(R_P),    intent(in)    :: p(SELAH_BOUNDS)       !< Velocity.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P)                   :: d                     !< Sum.
   integer(I4P)                :: j                     !< Force.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, q, p, regs) private(d, j) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, q, p, regs) private(d, j) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, j)
#endif
               do i1=lo1, hi1
                  d = 0._R_P
                  !$acc loop seq
                  do j=1, n
                     d = d + coef(j) * regs(i1,i2,i3,i4,i5,j+1)
                  enddo
                  regs(i1,i2,i3,i4,i5,1) = q(i1,i2,i3,i4,i5) + ch * p(i1,i2,i3,i4,i5) + h2 * d
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_stage

   subroutine k_update(bx, s, h, w, q, p, regs)
   !< q = q + h p + h^2 sum w(:,1) F, p = p + h sum w(:,2) F.
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: s                     !< Stages.
   real(R_P),    intent(in)    :: h                     !< Step.
   real(R_P),    intent(in)    :: w(1:,1:)              !< The weights (device).
   real(R_P),    intent(inout) :: q(SELAH_BOUNDS)       !< Position.
   real(R_P),    intent(inout) :: p(SELAH_BOUNDS)       !< Velocity.
   real(R_P),    intent(in)    :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P)                   :: dq, dp, f             !< Sums, a force.
   integer(I4P)                :: k                     !< Stage.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(w, q, p, regs) private(dq, dp, f, k) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(w, q, p, regs) private(dq, dp, f, k) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(f, k, dp, dq)
#endif
               do i1=lo1, hi1
                  dq = 0._R_P ; dp = 0._R_P
                  !$acc loop seq
                  do k=1, s
                     f = regs(i1,i2,i3,i4,i5,k+1)
                     dq = dq + w(k,1) * f
                     dp = dp + w(k,2) * f
                  enddo
                  q(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5) + h * p(i1,i2,i3,i4,i5) + h * h * dq
                  p(i1,i2,i3,i4,i5) = p(i1,i2,i3,i4,i5) + h * dp
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_update

   subroutine k_error(bx, s, h, w, q, p, atol, rtol, regs, emax, esum, ncells)
   !< The embedded estimates (w(:,3) position, w(:,4) velocity), scaled, reduced over the box.
   type(box),    intent(in)  :: bx                    !< Box.
   integer(I4P), intent(in)  :: s                     !< Stages.
   real(R_P),    intent(in)  :: h                     !< Step.
   real(R_P),    intent(in)  :: w(1:,1:)              !< The weights (device).
   real(R_P),    intent(in)  :: q(SELAH_BOUNDS)       !< Position.
   real(R_P),    intent(in)  :: p(SELAH_BOUNDS)       !< Velocity.
   real(R_P),    intent(in)  :: atol, rtol            !< Tolerances.
   real(R_P),    intent(in)  :: regs(SELAH_BOUNDS,1:) !< Registers.
   real(R_P),    intent(out) :: emax, esum            !< Largest, sum of squares.
   integer(I8P), intent(out) :: ncells                !< Values counted.
   real(R_P)                 :: eq, ep, f, xq, xp     !< Sums, a force, scaled errors.
   integer(I4P)              :: k                     !< Stage.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   emax = 0._R_P ; esum = 0._R_P ; ncells = 0_I8P
   !$acc parallel loop collapse(5) DEVICEVAR(w, q, p, regs) private(eq, ep, f, xq, xp, k) &
   !$acc reduction(max:emax) reduction(+:esum) reduction(+:ncells) SELAH_ACC_DEV
   !$omp OMPLOOP collapse(5) DEVICEPTR(w, q, p, regs) private(eq, ep, f, xq, xp, k) &
   !$omp reduction(max:emax) reduction(+:esum) reduction(+:ncells) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
               do i1=lo1, hi1
                  eq = 0._R_P ; ep = 0._R_P
                  !$acc loop seq
                  do k=1, s
                     f = regs(i1,i2,i3,i4,i5,k+1)
                     eq = eq + w(k,3) * f
                     ep = ep + w(k,4) * f
                  enddo
                  xq = h * h * eq / (atol + rtol * abs(q(i1,i2,i3,i4,i5)))
                  xp = h * ep / (atol + rtol * abs(p(i1,i2,i3,i4,i5)))
                  emax = max(emax, abs(xq), abs(xp))
                  esum = esum + xq * xq + xp * xp
                  ncells = ncells + 2_I8P
               enddo
            enddo
         enddo
      enddo
   enddo
   if (bx%on_device .and. bx%queue /= -1_I4P) then ! the reduction read on the host: its queue first (#15 D7)
      !$acc wait(bx%queue)
   endif
   endsubroutine k_error

   subroutine k_two_step(bx, k, h2, coef, q, regs, slot, update)
   !< d = 2 q - y_{n-1} + h2 sum_j coef(j) regs(j+1) (y_{n-1} in register 1): into regs(slot), or (update) into q
   !< with the old q into y_{n-1}.
   type(box),    intent(in)    :: bx                    !< Box.
   integer(I4P), intent(in)    :: k                     !< Ring slots.
   real(R_P),    intent(in)    :: h2                    !< h^2.
   real(R_P),    intent(in)    :: coef(1:)              !< Weights by slot (device).
   real(R_P),    intent(inout) :: q(SELAH_BOUNDS)       !< Solution.
   real(R_P),    intent(inout) :: regs(SELAH_BOUNDS,1:) !< Registers.
   integer(I4P), intent(in)    :: slot                  !< Target register (not update).
   logical,      intent(in)    :: update                !< Advance q and y_{n-1}.
   real(R_P)                   :: d, y                  !< Sum, y_n.
   integer(I4P)                :: j                     !< Slot.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, q, regs) private(d, y, j) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(coef, q, regs) private(d, y, j) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd private(d, j, y)
#endif
               do i1=lo1, hi1
                  d = 0._R_P
                  !$acc loop seq
                  do j=1, k
                     d = d + coef(j) * regs(i1,i2,i3,i4,i5,j+1)
                  enddo
                  y = q(i1,i2,i3,i4,i5)
                  if (update) then
                     q(i1,i2,i3,i4,i5) = 2._R_P * y - regs(i1,i2,i3,i4,i5,1) + h2 * d
                     regs(i1,i2,i3,i4,i5,1) = y
                  else
                     regs(i1,i2,i3,i4,i5,slot) = 2._R_P * y - regs(i1,i2,i3,i4,i5,1) + h2 * d
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_two_step

   subroutine k_axpby(bx, g, e, r, u)
   !< u = e + g r.
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(in)    :: g               !< gamma.
   real(R_P), intent(in)    :: e(SELAH_BOUNDS) !< E.
   real(R_P), intent(in)    :: r(SELAH_BOUNDS) !< R.
   real(R_P), intent(inout) :: u(SELAH_BOUNDS) !< Result.
#include "selah_kernel_decl.INC"

   lo1 = bx%lo(1) ; lo2 = bx%lo(2) ; lo3 = bx%lo(3) ; lo4 = bx%lo(4) ; lo5 = bx%lo(5)
   hi1 = bx%hi(1) ; hi2 = bx%hi(2) ; hi3 = bx%hi(3) ; hi4 = bx%hi(4) ; hi5 = bx%hi(5)
   !$acc parallel loop independent collapse(5) DEVICEVAR(e, r, u) SELAH_ACC_DEV
   !$omp OMPLOOP SELAH_OMP_COLLAPSE DEVICEPTR(e, r, u) SELAH_OMP_DEV
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
#if !defined DEV_OAC && !defined DEV_OMP
               !$omp simd
#endif
               do i1=lo1, hi1
                  u(i1,i2,i3,i4,i5) = e(i1,i2,i3,i4,i5) + g * r(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_axpby

   subroutine k_copy(bx, x, y)
   !< y = x.
   type(box), intent(in)    :: bx              !< Box.
   real(R_P), intent(in)    :: x(SELAH_BOUNDS) !< Source.
   real(R_P), intent(inout) :: y(SELAH_BOUNDS) !< Copy.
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
                  y(i1,i2,i3,i4,i5) = x(i1,i2,i3,i4,i5)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine k_copy
endmodule selah_nystrom
