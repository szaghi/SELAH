call st%initialize(SCHEME_SSP_104, FORM_KETCHESON_2R, lb=[0], ub=[NC+1], components=.false.)
if (.not. st%state_aliases_q()) error stop 'the limiter below works on q: a low-storage form'
dt = 4 * DX                                                   ! a Courant number of 4 (imag_axis_bound(): 4.92)
