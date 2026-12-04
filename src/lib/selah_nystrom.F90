!< SELAH, L2: the Nystrom form, Runge-Kutta-Nystrom schemes for second-order systems y'' = f(t, y).

#include "fundal.H"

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
!< Fields of rank 5 (lower ranks through their rank-5 view); every array device resident in a device build.
use penf, only : I4P, I8P
use selah_kind_parameters, only : R_P
use selah_box, only : box
use fundal, only : dev_alloc, dev_free, dev_assign_to_device
implicit none
private
public :: nystrom_tableau, nystrom, nystrom_stepper, NYSTROM_SCHEMES

character(*), parameter :: NYSTROM_SCHEMES(3) = [character(8) :: 'rkn-4', 'rkn-64', 'rkn-1210'] !< The catalogue.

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
   !$acc parallel loop independent collapse(5) DEVICEVAR(coef, q, p, regs) private(d, j)
   !$omp OMPLOOP collapse(5) DEVICEPTR(coef, q, p, regs) private(d, j)
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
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
   !$acc parallel loop independent collapse(5) DEVICEVAR(w, q, p, regs) private(dq, dp, f, k)
   !$omp OMPLOOP collapse(5) DEVICEPTR(w, q, p, regs) private(dq, dp, f, k)
   do i5=lo5, hi5
      do i4=lo4, hi4
         do i3=lo3, hi3
            do i2=lo2, hi2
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
   !$acc reduction(max:emax) reduction(+:esum) reduction(+:ncells)
   !$omp OMPLOOP collapse(5) DEVICEPTR(w, q, p, regs) private(eq, ep, f, xq, xp, k) &
   !$omp reduction(max:emax) reduction(+:esum) reduction(+:ncells)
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
   endsubroutine k_error
endmodule selah_nystrom
