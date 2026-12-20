#!/usr/bin/env python3
"""Mutation testing of SELAH's test suite: does every test-worthy defect make some test fail? (SETH's tool.)

Each mutant changes one thing in a scratch copy of the tree: a coefficient of the catalogue (Butcher, Shu-Osher,
two-register, 2N, splitting), a kernel body (a sign, a factor, the mask's sign, the empty-sum or a = 0 paths), the box,
the storage counts, the SSP coefficient, the stepper's form logic (the residual slot, the stage weight, the Ketcheson
recipe, the stages on q, the copy of q^n, the splitting sub-flow), and the code v0.3.0 added (the leapfrog's filter,
start-up and dt check, each pusher's rotation and half step, decay='s phi_1 and stage exponent, the stage current's
divisor, the look-ahead's row, the companion's filter and stages on q, the Strang half, the additive splitting's
clocks, the masked_q fill, the forward-Euler fractions), and #14's analyses (notes/analysis.py) and the programs that
measure them. The tests are rebuilt (--force-compile) and run with scripts/run_tests.sh; the mutant is *killed* when at
least one test fails; a mutant of notes/ is killed when notes/analysis-check.py fails or no longer reproduces
notes/analysis-check.txt. A surviving mutant is a defect the
suite cannot see: the report lists them.

Usage (from the repository root, with fobis and the compilers of the mode on PATH, PENF, FUNDAL and GIDEON fetched):

    python3 scripts/mutation_test.py [--mode tests-gnu] [--workdir DIR] [--only NAME ...]

The working tree is never modified: the copy goes to --workdir (default: a new temporary directory). Exit status 0
when every mutant is killed, 1 otherwise.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

L = 'src/lib/'
N = 'notes/'
# (name, file, anchor, old, new): replace the first `old` after `anchor`. Anchors in code, never in comments: a mutated
# comment is an equivalent mutant.
MUTANTS = [
    # L0: coefficients
    ('foodie-name-ssp33', L + 'selah_foodie_names.F90', "case('runge_kutta_ssp_stages_3_order_3')", 'name = SCHEME_SSP_33',
     'name = SCHEME_SSP_22'),
    ('ssp22-weight', L + 'selah_schemes.F90', 'bt%b(1) = 0.5_R_P', '0.5_R_P', '0.5001_R_P'),
    ('ssp33-weight', L + 'selah_schemes.F90', 'bt%b(3) = 2._R_P/3._R_P', '2._R_P/3._R_P', '0.6667_R_P'),
    ('rk4-weight', L + 'selah_schemes.F90', 'bt%b = [1._R_P/6._R_P, 1._R_P/3._R_P', '1._R_P/3._R_P, 1._R_P/3._R_P',
     '0.3334_R_P, 1._R_P/3._R_P'),
    ('ssp54-shu-osher-beta', L + 'selah_schemes.F90', 'so%beta(4,3) = ', '0.251891774271694_R_P', '0.2519_R_P'),
    ('ssp104-alpha', L + 'selah_schemes.F90', 'so%alpha(11,1) = 1._R_P/25._R_P', '1._R_P/25._R_P', '1._R_P/26._R_P'),
    ('ssp33-two-register-c', L + 'selah_schemes.F90', 'r = shu_osher_2r_form(stages=3_I4P',
     'c=[1._R_P, 0.25_R_P, 2._R_P/3._R_P]', 'c=[1._R_P, 0.25_R_P, 0.6667_R_P]'),
    ('lsrk33-A', L + 'selah_schemes.F90', 'w = williamson_2n_form(stages=3_I4P', '-5._R_P/9._R_P', '-5.001_R_P/9._R_P'),
    ('lsrk54-B', L + 'selah_schemes.F90', 'b=[1432997174477._R_P', '1432997174477._R_P', '1432997174478._R_P'),
    ('lsrk64-B', L + 'selah_schemes.F90', 'case(SCHEME_LSRK_64)', '0.122000000000000000000000000000000000_R_P',
     '0.122000001_R_P'),
    ('lsrk124-A', L + 'selah_schemes.F90', 'case(SCHEME_LSRK_124)', '-0.0923311242368072326627481331251896518_R_P',
     '-0.0923311_R_P'),
    ('dopri-b-hat', L + 'selah_schemes.F90', 'case(SCHEME_DOPRI_54)', 'bt%b_hat(3) = 7571._R_P/16695._R_P',
     'bt%b_hat(3) = 7572._R_P/16695._R_P'),
    ('cash-karp-A', L + 'selah_schemes.F90', 'case(SCHEME_CASH_KARP_54)', 'bt%a(5,2) = 5._R_P/2._R_P',
     'bt%a(5,2) = 5.001_R_P/2._R_P'),
    ('step-error-weight', L + 'selah_kernel_step_error.INC', 'e = e + coef_e(k)', 'coef_e(k)', 'coef(k)'),
    ('step-size-exponent', L + 'selah_tableaux.F90', 'if (err > tol) dt_new', 'real(embedded_order + 1, R_P)',
     'real(embedded_order, R_P)'),
    ('lssp-factorial', L + 'selah_schemes.F90', 'alpha(i) = 1._R_P / product', 'real(j, R_P), j=1, i)',
     'real(j, R_P), j=1, i-1)'),
    ('lssp-2r-combination', L + 'selah_stepper.F90', 'if (k < self%nstages - 1_I4P) call selah_axpy',
     'self%lssp_a(k+1)', 'self%lssp_a(k)'),
    ('yoshida-w1', L + 'selah_splittings.F90', 'w1 = 1._R_P / (2._R_P - cbrt2)', '(2._R_P - cbrt2)',
     '(2.0001_R_P - cbrt2)'),
    ('blanes-moan-s6-a1', L + 'selah_splittings.F90', 'a(1) =  0.0792036964311957_R_P', '0.0792036964311957_R_P',
     '0.0792_R_P'),
    ('ssp-coefficient-max', L + 'selah_tableaux.F90', 'ssp = min(ssp, so%alpha(i,k) / so%beta(i,k))', 'ssp = min(',
     'ssp = max('),
    # L1: kernels and the box
    ('axpy-sign', L + 'selah_kernel_axpy.INC', 'y(i1,i2,i3,i4,i5) = y(i1,i2,i3,i4,i5) + alpha', '+ alpha', '- alpha'),
    ('lincomb-beta', L + 'selah_kernel_lincomb.INC', '+ beta * y(i1,i2,i3,i4,i5)', '+ beta * y', '+ alpha * y'),
    ('lincomb-to-alpha', L + 'selah_kernels_box.F90', '#define SELAH_LT_EXPR alpha * x(i1,i2,i3,i4,i5) + beta',
     'alpha * x', 'beta * x'),
    ('term-list-negative', L + 'selah_stepper.F90', 'if (self%bt%a(k,j) /= 0._R_P) then', '/= 0._R_P', '> 0._R_P'),
    ('fsal-parity-no-flip', L + 'selah_stepper.F90', 'self%fs_odd = .not. self%fs_odd', '.not. self%fs_odd',
     'self%fs_odd'),
    ('axpy-chain-first-slot', L + 'selah_kernel_axpy_chain.INC', 'd = d + coef(m) * regs(i1,i2,i3,i4,i5,slot(m))',
     'slot(m)', 'slot(1)'),
    ('fused-start-no-save', L + 'selah_kernel_shu_osher_2r_stage.INC', 'q0(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5)',
     '= q(i1,i2,i3,i4,i5)', '= q0(i1,i2,i3,i4,i5)'),
    ('newton-exact-pivot', L + 'selah_kernel_newton_lu_col.INC', 'if (v == piv) then', 'v == piv', 'v == NL_L'),
    ('nordsieck-pascal-scalar', L + 'selah_nordsieck.F90', 'if (nq >= 2) a1 = a1 + a2', '+ a2', '- a2'),
    ('stage-state-dt', L + 'selah_kernel_stage_state.INC', 'd = d + dt * coef(k)', 'd = d + dt * coef(k)',
     'd = d + coef(k)'),
    ('step-update-dq-zero', L + 'selah_kernel_step_update.INC', 'dq(i1,i2,i3,i4,i5) = d', '= d', '= 0.5_R_P * d'),
    ('shu-osher-2r-swap', L + 'selah_kernel_shu_osher_2r_stage.INC', 'a * q0(i1,i2,i3,i4,i5) + b * q(',
     'a * q0(i1,i2,i3,i4,i5) + b * q(', 'b * q0(i1,i2,i3,i4,i5) + a * q('),
    ('williamson-a0-reads', L + 'selah_kernel_williamson_2n_stage.INC', '#ifdef SELAH_A_ZERO',
     'dqr(i1,i2,i3,i4,i5) = dt * r(i1,i2,i3,i4,i5)', 'dqr(i1,i2,i3,i4,i5) = dqr(i1,i2,i3,i4,i5) + dt * r(i1,i2,i3,i4,i5)'),
    ('mask-sign', L + 'selah_kernels_box.F90', 'subroutine axpy_box', 'mask(mc,i2,i3,i4,i5) < 0._R_P',
     'mask(mc,i2,i3,i4,i5) > 0._R_P'),
    ('box-ghost-bound', L + 'selah_box.F90', 'bx%lb = [1_I4P, 1_I4P-ngc', '1_I4P-ngc, 1_I4P-ngc, 1_I4P-ngc',
     '2_I4P-ngc, 1_I4P-ngc, 1_I4P-ngc'),
    ('stage-state-copy-n1', L + 'selah_kernels_box.F90', 'subroutine stage_state_box', 'if (n == 0_I4P) then',
     'if (n <= 1_I4P) then'),
    # L0/L2: storage and the stepper
    ('registers-butcher', L + 'selah_storage.F90', 'n = bt%stages + 1_I4P', 'bt%stages + 1_I4P', 'bt%stages'),
    ('rhs-slot', L + 'selah_stepper.F90', 'slot = kslot_e(self, row_of(self, self%k_active))',
     'row_of(self, self%k_active))', 'row_of(self, self%k_active) - 1_I4P)'),
    ('stage-weight-c', L + 'selah_stepper.F90', 'w = self%bt%b(k)', 'self%bt%b(k)', 'self%bt%c(k)'),
    ('ketcheson-euler-step', L + 'selah_stepper.F90', 'if (k < 10_I4P) call selah_axpy(bx, dt/6._R_P',
     'dt/6._R_P', 'dt/5._R_P'),
    ('ketcheson-combination', L + 'selah_stepper.F90', 'call selah_lincomb(bx, 9._R_P/25._R_P', '9._R_P/25._R_P',
     '9._R_P/24._R_P'),
    ('stages-on-q-all', L + 'selah_stepper.F90', 'self%on_q(k) = all(self%bt%a(row_of(self, k),:) == 0._R_P)',
     'all(self%bt%a(row_of(self, k),:) == 0._R_P)', '.true.'),
    ('two-register-no-qn', L + 'selah_stepper.F90', 'case(FORM_SHU_OSHER_2R, FORM_KETCHESON_2R) !',
     'call selah_copy(bx, q, self%regs(:,:,:,:,:,1), mask, mask_comp)', 'continue'),
    ('splitting-subflow', L + 'selah_stepper.F90', 'self%sc%coefficient(k) * dt, r1, q', 'self%sc%coefficient(k) * dt',
     '1.0001_R_P * self%sc%coefficient(k) * dt'),
    # v0.3.0: the leapfrog (SELAH #3)
    ('leapfrog-raw-alpha', L + 'selah_leapfrog.F90', 'f = leapfrog_filter(nu=0.2_R_P, alpha=0.53_R_P)', '0.53_R_P',
     '0.5301_R_P'),
    ('leapfrog-filter-half-nu', L + 'selah_kernel_leapfrog_proc.INC', 'half_nu = 0.5_R_P * nu', '0.5_R_P * nu', 'nu'),
    ('leapfrog-unfiltered-history', L + 'selah_kernel_leapfrog.INC',
     'w = h(i1,i2,i3,i4,i5) + two_dt * r(i1,i2,i3,i4,i5)', 'h(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5)',
     'h(i1,i2,i3,i4,i5) = w'),
    ('leapfrog-startup-no-un', L + 'selah_stepper.F90', "case(FORM_LEAPFROG) ! the start-up's u^n",
     'call selah_copy(bx, q, self%regs(:,:,:,:,:,1), mask, mask_comp)', 'continue'),
    ('leapfrog-dt-check-shrink', L + 'selah_stepper.F90', 'if (dt /= self%hs_dt) &', 'dt /= self%hs_dt',
     'dt > self%hs_dt'),
    # v0.3.0: the pushers (SELAH #5): the rotation reversed (tau -> -tau), the half step qh = q dt/(2m) a full one
    ('boris-rotation-sign', L + 'selah_kernel_push.INC', 'case(PUSHER_BORIS) !',
     't1 = qh*BB(1) ; t2 = qh*BB(2) ; t3 = qh*BB(3)', 't1 = -qh*BB(1) ; t2 = -qh*BB(2) ; t3 = -qh*BB(3)'),
    ('boris-half-step', L + 'selah_kernel_push.INC', 'case(PUSHER_BORIS) !', 'qh = 0.5_R_P * dt', 'qh = dt'),
    ('boris-rel-rotation-sign', L + 'selah_kernel_push.INC', 'case(PUSHER_BORIS_RELATIVISTIC)',
     't1 = qh*BB(1)/g ; t2 = qh*BB(2)/g ; t3 = qh*BB(3)/g', 't1 = -qh*BB(1)/g ; t2 = -qh*BB(2)/g ; t3 = -qh*BB(3)/g'),
    ('boris-rel-half-step', L + 'selah_kernel_push.INC', 'case(PUSHER_BORIS_RELATIVISTIC)', 'qh = 0.5_R_P * dt',
     'qh = dt'),
    ('vay-rotation-sign', L + 'selah_kernel_push.INC', 'case(PUSHER_VAY)',
     't1 = qh*BB(1) ; t2 = qh*BB(2) ; t3 = qh*BB(3)', 't1 = -qh*BB(1) ; t2 = -qh*BB(2) ; t3 = -qh*BB(3)'),
    ('vay-half-step', L + 'selah_kernel_push.INC', 'case(PUSHER_VAY)', 'qh = 0.5_R_P * dt', 'qh = dt'),
    ('higuera-cary-rotation-sign', L + 'selah_kernel_push.INC', 'case(PUSHER_HIGUERA_CARY)',
     't1 = qh*BB(1) ; t2 = qh*BB(2) ; t3 = qh*BB(3)', 't1 = -qh*BB(1) ; t2 = -qh*BB(2) ; t3 = -qh*BB(3)'),
    ('higuera-cary-half-step', L + 'selah_kernel_push.INC', 'case(PUSHER_HIGUERA_CARY)', 'qh = 0.5_R_P * dt',
     'qh = dt'),
    # v0.3.0: decay=, the stage currents, the companions (SELAH #5)
    ('decay-phi1', L + 'selah_kernels_exp.F90', 'subroutine step_update_exp_box', 'ph = exp(x) * sinh(x) / x',
     'ph = sinh(x) / x'),
    ('decay-stage-exponent', L + 'selah_kernels_exp.F90', 'subroutine stage_state_exp_box',
     'z = -c * lam(i1,i2,i3,i4,i5) * dt', 'z = -lam(i1,i2,i3,i4,i5) * dt'),
    # #10, phase 4: the implicit multistep schemes and their fixed-point stages
    ('am1-weight', L + 'selah_lmm.F90', 'b(0:1) = [0.5000000000000000000000000000000000000000_R_P',
     '0.5000000000000000000000000000000000000000_R_P,', '0.5001_R_P,'),
    ('bdf2-beta', L + 'selah_lmm.F90', 'a(1:2) = [1.333333333333333333333333333333333333333_R_P',
     'beta = 0.6666666666666666666666666666666666666667_R_P', 'beta = 0.6667_R_P'),
    ('abm-predictor-steps', L + 'selah_lmm.F90', 'k = abm_steps(name)', 'cp = lmm(ab_name(k))',
     'cp = lmm(ab_name(max(k - 1_I4P, 1_I4P)))'),
    ('bdf-default-iterations', L + 'selah_lmm.F90', 'if (bdf_steps(scheme) > 0_I4P) m = bdf_steps(scheme)',
     'm = bdf_steps(scheme)', 'm = 1_I4P'),
    ('fixed-point-poly-power', L + 'selah_lmm.F90', 'pure function fixed_point_poly(c, cp, m) result(fp)',
     'real(c%b(0), RB)**m * pj(0)', 'real(c%b(0), RB)**(m + 1) * pj(0)'),
    ('aberth-no-restart', L + 'selah_lmm.F90', 'pure subroutine poly_roots(cp, z, roots, guess)',
     'if (converged .or. attempt == 2) exit', 'exit'),
    ('fp-lincomb-gamma', L + 'selah_stepper.F90', 'elseif (self%fp .and. k > 2_I4P) then', 'dt * self%fp_b0',
     '1.001_R_P * dt * self%fp_b0'),
    ('fp-state-slot', L + 'selah_stepper.F90', 'pure function fp_state_slot(self, k) result(slot)',
     'mod(k, 2_I4P) + 1_I4P', 'mod(k + 1_I4P, 2_I4P) + 1_I4P'),
    ('fp-update-residual', L + 'selah_stepper.F90',
     'call add_term(self, o, m, REF_FIXED, fp_rhs_slot(self, self%nstages), c%b(0))', 'fp_rhs_slot(self, self%nstages)',
     'fp_state_slot(self, self%nstages)'),
    ('fp-one-stage-e', L + 'selah_stepper.F90', 'if (self%fp .and. self%nstages == 1_I4P) &',
     'self%nstages == 1_I4P', 'self%nstages == 0_I4P'),
    ('fp-stage-gamma', L + 'selah_stepper.F90', 'pure function stage_gamma(self, k) result(g)', 'g = self%fp_b0',
     'g = 0.5_R_P * self%fp_b0'),
    ('fp-predictor-un', L + 'selah_stepper.F90', 'self%ms_c0(o) = cp%a(1)', 'self%ms_c0(o) = cp%a(1)',
     'self%ms_c0(o) = 0._R_P'),
    ('stage-current-divisor', L + 'selah_kernel_stage_current.INC', 'y(i1,i2,i3,i4,i5) = d / coef(n)', 'd / coef(n)',
     'd'),
    ('admissible-implicit', L + 'selah_stepper.F90', 'self%nstages == 0_I4P .or. self%dk) return',
     ' .or. self%dk) return', ') return'),
    # #16: the downwind SSP schemes
    ('downwind-flag-inverted', L + 'selah_stepper.F90', 'if (k < 1_I4P .or. k > self%bt%stages) return',
     'yes = self%bt%b(k) < 0._R_P', 'yes = self%bt%b(k) > 0._R_P'),
    ('downwind-sign-test-dropped', L + 'selah_tableaux.F90', 'sg = sign(1._R_P, bt%b(k))',
     'elseif (any(sg * bt%a(k+1:bt%stages,k) < 0._R_P)) then', 'elseif (.false.) then'),
    ('downwind-coefficient', L + 'selah_schemes_fixed.F90', "case('ssp-downwind-85')", 'bt%b(5) = -0.068303238298102_R_P',
     'bt%b(5) = -0.0683032383_R_P'),
    ('downwind-radius-abs', L + 'selah_tableaux.F90', 'k(1:bt%stages,1:bt%stages) = abs(bt%a)',
     'k(n,1:bt%stages) = abs(bt%b)', 'k(n,1:bt%stages) = bt%b'),
    ('downwind-analysis-abs', N + 'analysis.py', 'def downwind_ssp_radius(a, b, tol=NEGATIVE):',
     '[abs(x) for x in b]', 'list(b)'),
    # #18: the extrapolation and deferred-correction tableaux
    ('extrap-euler-coefficient', L + 'selah_schemes_pairs.F90', "case('euler-ex-4')", 'bt%a(6,5) = 1._R_P/4._R_P',
     'bt%a(6,5) = 1._R_P/4.001_R_P'),
    ('extrap-midpoint-coefficient', L + 'selah_schemes_pairs.F90', "case('midpoint-ex-6')",
     'bt%b(6) = 27._R_P/40._R_P', 'bt%b(6) = 27._R_P/40.001_R_P'),
    ('idc-coefficient', L + 'selah_schemes_fixed.F90', "case('idc-3')", 'bt%a(4,3) = -1._R_P/24._R_P',
     'bt%a(4,3) = -1._R_P/24.001_R_P'),
    ('extrap-embedded-swapped', L + 'selah_schemes_pairs.F90', "case('euler-ex-4')",
     'bt%b(2) = 2._R_P\n      bt%b(3) = -9._R_P/2._R_P\n      bt%b(4) = -9._R_P/2._R_P\n      bt%b(5) = 8._R_P/3._R_P\n'
     '      bt%b(6) = 8._R_P/3._R_P\n      bt%b(7) = 8._R_P/3._R_P\n      bt%b_hat(2) = -2._R_P\n'
     '      bt%b_hat(3) = 3._R_P/2._R_P\n      bt%b_hat(4) = 3._R_P/2._R_P',
     'bt%b(2) = -2._R_P\n      bt%b(3) = 3._R_P/2._R_P\n      bt%b(4) = 3._R_P/2._R_P\n      bt%b_hat(2) = 2._R_P\n'
     '      bt%b_hat(3) = -9._R_P/2._R_P\n      bt%b_hat(4) = -9._R_P/2._R_P\n      bt%b_hat(5) = 8._R_P/3._R_P\n'
     '      bt%b_hat(6) = 8._R_P/3._R_P\n      bt%b_hat(7) = 8._R_P/3._R_P'),
    ('lookahead-row', L + 'selah_stepper.F90', 'call selah_stage_state(bx, k, dt, self%at_d(:,k+1)', 'self%at_d(:,k+1)',
     'self%at_d(:,k)'),
    ('companion-filter', L + 'selah_stepper.F90', 'if (field%form == FORM_LEAPFROG) then ! the field',
     'nu=field%lf%nu, alpha=field%lf%alpha, queue=field%queue, &', 'queue=field%queue, &'),  # #15 4.3: queue=
    ('companion-stages-on-q', L + 'selah_stepper.F90', 'stages_on_q=any(field%on_q)',
     'stages_on_q=any(field%on_q) .and. field%form == FORM_BUTCHER', 'stages_on_q=.false.'),
    # v0.3.0: the additive splitting (SELAH #4), the mask policy, the forward-Euler fractions (SELAH #5)
    ('strang-half', L + 'selah_splittings.F90', 'case(SCHEME_STRANG)', '[0.5_R_P, 1._R_P]', '[0.5001_R_P, 1._R_P]'),
    ('additive-substep-time', L + 'selah_additive_splitting.F90', 'c = sum(self%sc%coefficient(1:m-1)',
     'self%sc%partition(1:m-1) == self%sc%partition(m)', 'self%sc%partition(1:m-1) /= self%sc%partition(m)'),
    ('masked-q-fill', L + 'selah_kernel_stage_state.INC', '#ifdef SELAH_FILL', 'u(i1,i2,i3,i4,i5) = q(i1,i2,i3,i4,i5)',
     'u(i1,i2,i3,i4,i5) = u(i1,i2,i3,i4,i5)'),
    ('euler-fraction-min', L + 'selah_tableaux.F90', 'if (so%beta(i,k) > 0._R_P) f(k) = max(f(k)', 'f(k) = max(',
     'f(k) = min('),
    # #11 phase 1: step control, tolerances per component, residuals reused, the starting step
    ('pi-beta2', L + 'selah_step_control.F90', 'case (CONTROL_PI)', 'self%beta = [0.7_R_P, -0.4_R_P, 0._R_P]',
     'self%beta = [0.7_R_P, -0.3_R_P, 0._R_P]'),
    ('h211b-alpha', L + 'selah_step_control.F90', 'case (CONTROL_H211B)', 'self%alpha = [0.25_R_P, 0._R_P]',
     'self%alpha = [0._R_P, 0._R_P]'),
    ('control-growth-after-reject', L + 'selah_step_control.F90', 'if (self%after_reject) then',
     'fac = min(max(fac, self%fac_min), 1._R_P)', 'fac = min(max(fac, self%fac_min), self%fac_max)'),
    ('control-ratio-proposal', L + 'selah_step_control.F90', 'self%dt_old(2) = self%dt_old(1)',
     'self%dt_old(1) = dt', 'self%dt_old(1) = dt_next'),
    ('control-reject-exponent', L + 'selah_step_control.F90', 'fac = min(max(self%safety * en**(-1._R_P / self%k)',
     '-1._R_P / self%k', '-0.5_R_P / self%k'),
    ('control-error-floor', L + 'selah_step_control.F90', 'self%e(1) = max(err, ERR_FLOOR)', 'max(err, ERR_FLOOR)',
     'err'),
    ('initial-probe-factor', L + 'selah_step_control.F90', 'h0 = 0.01_R_P * d0 / d1', '0.01_R_P', '0.02_R_P'),
    ('initial-step-cap', L + 'selah_step_control.F90', 'dt = min(max(min(100._R_P * h0, h1)', '100._R_P * h0',
     '10._R_P * h0'),
    ('tol-array-layout', L + 'selah_kernel_step_error_proc.INC', 'vl = merge(1_I4P, 0_I4P',
     'vl = merge(1_I4P, 0_I4P, component_dim(bx) == 5_I4P)', 'vl = 0_I4P'),
    ('fsal-copy-slot', L + 'selah_stepper.F90', 'pure function fs_slot(',  # #15 2.3: re-indexed, no copy
     'if (j == 1_I4P) slot = self%nstages', 'if (j == 1_I4P) slot = self%nstages - 1_I4P'),
    ('reuse-on-rejection', L + 'selah_stepper.F90',
     'if (self%step_open .and. self%k_last >= 1_I4P .and. first_row_explicit(self)) then',
     'self%reuse1 = .true.', 'self%reuse1 = .false.'),
    ('initial-difference-sign', L + 'selah_stepper.F90', 'c = [-1._R_P / h0, 1._R_P / h0]', '-1._R_P / h0',
     '1._R_P / h0'),
    ('initial-norms-register', L + 'selah_stepper.F90',  # #15 3.4: the weights resident
     '! the weights 0 (is_w_d(1)) and 1 (is_w_d(3)), resident since initialize (#15 3.4)',
     'self%regs(:,:,:,:,:,2:2), q, atol, &', 'self%regs(:,:,:,:,:,1:1), q, atol, &'),
    # #11 phase 2: the generated tableaux, the SSP schemes typed by hand, the low-storage estimate, the second estimate
    ('bs32-bhat', L + 'selah_schemes_pairs.F90', "case('bs-32')", 'bt%b_hat(1) = 7._R_P/24._R_P',
     'bt%b_hat(1) = 7._R_P/25._R_P'),
    ('cooper-verner-a31', L + 'selah_schemes_fixed.F90', "case('cooper-verner-8')", 'bt%a(3,1) = 1._R_P/4._R_P',
     'bt%a(3,1) = 1._R_P/4.001_R_P'),
    ('zhang10-a42', L + 'selah_schemes_fixed.F90', "case('zhang-10')", '0.08232173030768021571147603044143500716498_R_P',
     '0.08232273030768021571147603044143500716498_R_P'),
    ('ssp53-beta', L + 'selah_schemes.F90', 'case(SCHEME_SSP_53)\n      ! Ruuth', 'so%beta(4,3) = 0.242995220537396_R_P',
     'so%beta(4,3) = 0.243_R_P'),
    ('ssp43-two-register-a', L + 'selah_schemes.F90', 'r = shu_osher_2r_form(stages=4_I4P', 'a=[1._R_P, 0._R_P, 2._R_P/3._R_P',
     'a=[1._R_P, 0._R_P, 0.6667_R_P'),
    ('two-register-error-sign', L + 'selah_kernel_shu_osher_2r_stage_err.INC', '#else',
     'e(i1,i2,i3,i4,i5) + dt * w * r', 'e(i1,i2,i3,i4,i5) - dt * w * r'),
    ('two-register-error-first', L + 'selah_kernels_box.F90', 'subroutine shu_osher_2r_stage_err_box(',
     'if (first) then', 'if (.not. first) then'),
    ('error-acc-scale', L + 'selah_kernel_step_error_acc.INC', '#else',
     'max(abs(q0(i1,i2,i3,i4,i5)), abs(q(i1,i2,i3,i4,i5)))', 'abs(q(i1,i2,i3,i4,i5))'),
    ('reject-step-copy', L + 'selah_stepper.F90', 'subroutine reject_step_r5(',
     'call selah_copy(bx, self%regs(:,:,:,:,:,1), q, mask, mask_comp)', 'continue'),
    ('second-estimate-weights', L + 'selah_stepper.F90',  # #15 2.2: dopri-853's estimates go through the lists
     'elseif (self%ix_e(merge(2_I4P, 1_I4P, is_second(second)))) then',
     'e = merge(2_I4P, 1_I4P, is_second(second))                     ! (#15 2.2)',
     'e = merge(1_I4P, 1_I4P, is_second(second))                     ! (#15 2.2)'),
    ('dop853-weight', L + 'selah_step_control.F90', 'elemental function dop853_error(', 'esum + 0.01_R_P * esum2',
     'esum + 0.1_R_P * esum2'),
    # #11 phases 3 and 4: dense output, events, the implicit-stage solvers, the constraints
    ('dense-weight', L + 'selah_schemes.F90', 'allocate(bt%b_dense(7,4))', '-2.853580065386283467282505315415869494686_R_P',
     '-2.8535800_R_P'),
    ('dense-horner', L + 'selah_tableaux.F90', 'pure function dense_weights(', 'do j=size(bt%b_dense, 2), 1, -1',
     'do j=size(bt%b_dense, 2) - 1, 1, -1'),
    ('hermite-h10', L + 'selah_stepper.F90', 'subroutine hermite_output_r5(', 'h10 = ((th - 2._R_P) * th + 1._R_P) * th',
     'h10 = ((th - 2._R_P) * th + 1.01_R_P) * th'),
    ('ab-interpolant', L + 'selah_stepper.F90', 'pure function ab_output_weights(', 'theta**i / real(i, R_P)',
     'theta**i / real(i + 1, R_P)'),
    ('event-direction', L + 'selah_events.F90', 'pure function crossing(', 'self%direction >= 0_I4P',
     'self%direction > 0_I4P'),
    ('event-resume', L + 'selah_events.F90', 'subroutine resume(', 'self%g_right = self%g_last',
     'self%g_right = self%g_left'),
    ('newton-elimination', L + 'selah_kernel_newton_lu_col.INC', 'NL_P = NL_M(v,NL_L) / NL_M(NL_L,NL_L)',
     'NL_D(v) = NL_D(v) - NL_P * NL_D(NL_L)', 'NL_D(v) = NL_D(v) + NL_P * NL_D(NL_L)'),
    # the exact-width kernels' own code (2026-12-20): the generated section of selah_kernel_newton_lu.INC and the width
    # dispatch, which only the exact instances carry (the class kernels share selah_kernel_newton_lu_col.INC above)
    ('newton-exact-skip-column', L + 'selah_kernel_newton_lu.INC', '#define NL_L 8', '#if NW_W > 9', '#if NW_W > 10'),
    ('newton-exact-row-guard', L + 'selah_kernel_newton_lu.INC', '#define NL_R 8', '#if NW_W == 7', '#if NW_W == 70'),
    ('newton-exact-last-diagonal', L + 'selah_kernel_newton_lu.INC', '#if NW_W == 14', 'NL_M(14,14)', 'NL_M(14,13)'),
    ('newton-dispatch-block-w13', L + 'selah_newton.F90', 'case(12) ; dmax = update_block_first_w12',
     'update_block_first_w13(', 'update_block_first_w12('),
    ('firk-dispatch-s3-w11', L + 'selah_newton.F90', 'case(10) ; dmax = firk_last_s3_w10', 'firk_last_s3_w11(',
     'firk_last_s3_w10('),
    ('newton-diagonal', L + 'selah_newton.F90', 'function update_diagonal(', '/ (1._R_P - gam * dj)',
     '/ (1._R_P + gam * dj)'),
    ('anderson-dG', L + 'selah_anderson.F90', 'subroutine iterate_kernel(', '= g - regs(i1,i2,i3,i4,i5,2)',
     '= g + regs(i1,i2,i3,i4,i5,2)'),
    ('anderson-backsolve', L + 'selah_anderson.F90', 'do i=n, 1, -1', 'self%coef(k) = (y(i) - sum(',
     'self%coef(k) = (y(i) + sum('),
    ('gmres-jv', L + 'selah_newton_krylov.F90', 'subroutine k_jv(', '= z(i1,i2,i3,i4,i5) - c * (',
     '= z(i1,i2,i3,i4,i5) + c * ('),
    ('gmres-orthogonalise', L + 'selah_newton_krylov.F90', 'subroutine k_lincomb(',
     's0 * regs(i1,i2,i3,i4,i5,slot) - d', 's0 * regs(i1,i2,i3,i4,i5,slot) + d'),
    ('constraint-ratio', L + 'selah_kernels_constraint.F90', 'if (c > 0_I4P) then', 'r = qq / (qq - u)',
     'r = qq / (qq + u)'),
    # #11 phase 5: the Nordsieck form
    ('nordsieck-pascal', L + 'selah_nordsieck.F90', 'subroutine k_predict(', 'if (nq >= 3) a2 = a2 + a3',
     'if (nq >= 3) a2 = a2 - a3'),  # #15 3.2: the Pascal columns in scalars
    ('nordsieck-correct', L + 'selah_nordsieck.F90', 'subroutine k_correct(', 'regs(i1,i2,i3,i4,i5,j) + l(j) * d',
     'regs(i1,i2,i3,i4,i5,j) - l(j) * d'),
    ('nordsieck-rescale', L + 'selah_nordsieck.F90', 'subroutine k_rescale(', 'f = f * eta', 'f = eta'),
    ('nordsieck-retract', L + 'selah_nordsieck.F90', 'subroutine k_retract(', 'if (nq >= 2) a1 = a1 - a2',
     'if (nq >= 2) a1 = a1 + a2'),  # #15 3.2: the Pascal columns in scalars
    ('nordsieck-adams-l', L + 'selah_nordsieck.F90', 'pure function l_vector(', 'l(j+1) = p(j) / real(j + 1, R_P)',
     'l(j+1) = p(j) / real(j + 2, R_P)'),
    ('nordsieck-bdf-l', L + 'selah_nordsieck.F90', 'pure function l_vector(', 'p(j) = p(j) + p(j-1) / real(i, R_P)',
     'p(j) = p(j) + p(j-1) / real(i + 1, R_P)'),
    ('nordsieck-order-up', L + 'selah_nordsieck.F90', 'subroutine set_order(',
     'self%l(self%q,self%q) / real(self%q + 1, R_P)', 'self%l(self%q,self%q) / real(self%q + 2, R_P)'),
    ('nordsieck-estimate', L + 'selah_nordsieck.F90', 'subroutine error_sums(', 'c(2) = abs(self%cerr(self%q)) * fq',
     'c(2) = 0.01_R_P * abs(self%cerr(self%q)) * fq'),
    ('nordsieck-cap', L + 'selah_nordsieck.F90', 'pure function cap(', 'hmax = 0.9_R_P * self%beta(p) / self%rho',
     'hmax = 1.9_R_P * self%beta(p) / self%rho'),
    ('nordsieck-detection', L + 'selah_nordsieck.F90', 'function stability_limited(',
     'yes = yes .and. self%zq_norm(k) > self%zq_norm(k-1)', 'yes = yes .and. self%zq_norm(k) < self%zq_norm(k-1)'),
    # #11 phase 6: the Nystrom form, Stormer and Cowell
    ('nystrom-stage', L + 'selah_nystrom.F90', 'subroutine k_stage(',
     'q(i1,i2,i3,i4,i5) + ch * p(i1,i2,i3,i4,i5) + h2 * d', 'q(i1,i2,i3,i4,i5) + ch * p(i1,i2,i3,i4,i5) - h2 * d'),
    ('nystrom-update-q', L + 'selah_nystrom.F90', 'subroutine k_update(',
     'h * p(i1,i2,i3,i4,i5) + h * h * dq', 'h * p(i1,i2,i3,i4,i5) + h * dq'),
    ('nystrom-update-p', L + 'selah_nystrom.F90', 'subroutine k_update(',
     'p(i1,i2,i3,i4,i5) = p(i1,i2,i3,i4,i5) + h * dp', 'p(i1,i2,i3,i4,i5) = p(i1,i2,i3,i4,i5) + h * h * dp'),
    ('nystrom-error', L + 'selah_nystrom.F90', 'subroutine k_error(',
     'xq = h * h * eq / (atol', 'xq = h * eq / (atol'),
    ('nystrom-coefficient', L + 'selah_nystrom.F90', "   case('rkn-4')\n      nt%c(2)",
     'nt%abar(2,1) = 0.125_R_P', 'nt%abar(2,1) = 0.25_R_P'),
    ('stormer-two-step', L + 'selah_nystrom.F90', 'subroutine k_two_step(',
     "q(i1,i2,i3,i4,i5) = 2._R_P * y - regs(i1,i2,i3,i4,i5,1) + h2 * d",
     "q(i1,i2,i3,i4,i5) = 2._R_P * y - regs(i1,i2,i3,i4,i5,1) - h2 * d"),
    ('stormer-history', L + 'selah_nystrom.F90', 'subroutine k_two_step(',
     'regs(i1,i2,i3,i4,i5,1) = y\n', 'regs(i1,i2,i3,i4,i5,1) = q(i1,i2,i3,i4,i5)\n'),
    ('stormer-ring', L + 'selah_nystrom.F90', 'subroutine s_finish_step(',
     'self%head = mod(self%head - 2_I4P + self%k, self%k) + 1_I4P', 'self%head = mod(self%head, self%k) + 1_I4P'),
    ('stormer-weight', L + 'selah_nystrom.F90', "   case('stormer-4')",
     'w(2) = 3.3333333333333333333333333333333333333333e-1_R_P', 'w(2) = 3.3333333333333333333333333333333333333333e-2_R_P'),
    ('cowell-gamma', L + 'selah_nystrom.F90', 'subroutine s_finish_step(',
     'call k_axpby(bx, h * h * self%w(0), self%regs(:,:,:,:,:,self%k+3)', 'call k_axpby(bx, h * self%w(0), self%regs(:,:,:,:,:,self%k+3)'),
    # #6: the commutator-free Magnus integrators
    ('magnus-coefficient', L + 'selah_magnus.F90', "   case('cf4-2')\n      ms%c(1)",
     'ms%a(1,2) = -0.03867513459481288225457439025097872782380_R_P', 'ms%a(1,2) = -0.0386751_R_P'),
    ('magnus-node', L + 'selah_magnus.F90', "   case('cf4-2')\n      ms%c(1)",
     'ms%c(1) = 0.2113248654051871177454256097490212721762_R_P', 'ms%c(1) = 0.2113_R_P'),
    ('magnus-cf8-coefficient', L + 'selah_magnus.F90', "   case('cf8-11')\n      ms%c(1)",
     'ms%a(6,1) = -0.02914308423239989860195489796487993004471_R_P', 'ms%a(6,1) = -0.029143_R_P'),
    ('pade-coefficient', L + 'selah_magnus.F90', 'real(R_P), parameter :: MX_P9(2:9)',  # #12 2.1: degree 9's b_3
     '7._R_P / 408._R_P', '7._R_P / 409._R_P'),
    ('pade-numerator', L + 'selah_magnus_expm.INC', '! U = X W into X2',
     'mx_f(mx_i,mx_j) = mx_v(mx_i,mx_j) + mx_x2(mx_i,mx_j)', 'mx_f(mx_i,mx_j) = mx_v(mx_i,mx_j) - mx_x2(mx_i,mx_j)'),
    ('pade-scaling', L + 'selah_magnus_expm.INC', 'do while (mx_nrm > MX_THETA9)',
     'mx_t = 0.5_R_P * mx_t', 'mx_t = 0.25_R_P * mx_t'),
    ('pade-squaring', L + 'selah_magnus_expm.INC', '! the squarings', 'do mx_l=1, mx_s', 'do mx_l=2, mx_s'),
    # #12 2.1: the degree from the norm
    ('pade-degree-threshold', L + 'selah_magnus_expm.INC', 'if (mx_nrm <= MX_THETA3) then',
     'elseif (mx_nrm <= MX_THETA5) then', 'elseif (mx_nrm <= MX_THETA7) then'),
    ('pade-degree-coefficient', L + 'selah_magnus.F90', 'real(R_P), parameter :: MX_P5(2:5)', '1._R_P / 72._R_P',
     '1._R_P / 73._R_P'),
    ('magnus-exponential-order', L + 'selah_kernel_magnus_dense.INC', 'y(v) = q(MG_CELL(vlo + v - 1))',
     'do j=1, nj', 'do j=nj, 1, -1'),
    ('krylov-subtract', L + 'selah_magnus.F90', 'subroutine k_subtract(',
     'regs(i1,i2,i3,i4,i5,n+1) = regs(i1,i2,i3,i4,i5,n+1) - d', 'regs(i1,i2,i3,i4,i5,n+1) = regs(i1,i2,i3,i4,i5,n+1) + d'),
    ('krylov-estimate', L + 'selah_magnus.F90', 'subroutine arnoldi_end(',
     'if (.not. breakdown) err = self%h * hnext * abs(e(i,1))', 'if (.not. breakdown) err = 0._R_P'),
    ('krylov-skew', L + 'selah_magnus.F90', 'subroutine arnoldi_end(',
     'if (i > 1_I4P) self%hm(i - 1,i) = -self%hm(i,i - 1)', 'if (i > 1_I4P) self%hm(i - 1,i) = self%hm(i,i - 1)'),
    ('krylov-substep', L + 'selah_magnus.F90', 'subroutine substep_end(',
     'self%tdone = self%tdone + tau', 'self%tdone = self%tdone + 2._R_P * tau'),
    # #13: the diagonally implicit Runge–Kutta schemes
    ('dirk-coefficient', L + 'selah_schemes_dirk.F90', "   case('hw-sdirk-43')",
     'bt%a(4,2) = -137._R_P/2720._R_P', 'bt%a(4,2) = -137._R_P/2721._R_P'),
    ('dirk-diagonal', L + 'selah_schemes_dirk.F90', "   case('alexander-3')",
     'bt%a(3,3) = 0.4358665215084589994160194511935568425293_R_P', 'bt%a(3,3) = 0.4358665215_R_P'),
    ('dirk-recover', L + 'selah_stepper.F90', 'subroutine dirk_recover(',
     'g = 1._R_P / (dt * self%dk_a(i,i))', 'g = 1._R_P / dt'),
    ('dirk-iteration', L + 'selah_stepper.F90', 'subroutine dirk_stage_state(',
     'call selah_axpy_to(bx, dt * self%dk_a(i,i), self%regs(:,:,:,:,:,kslot_i(self, i))',  # #15 2.1: out of place
     'call selah_axpy_to(bx, dt * self%dk_a(i,i), self%regs(:,:,:,:,:,kslot_i(self, i)-1)'),
    # the IMEX pairs of #13's phase 3
    ('imex-coefficient', L + 'selah_schemes_imex.F90', "   case('kc-ark-3')",
     'bt%a(3,2) = 0.07241098802369958843819203208518599088698_R_P', 'bt%a(3,2) = 0.9_R_P * (0.07241098802369958843819203208518599088698_R_P)'),
    ('imex-interleave', L + 'selah_stepper.F90', 'if (self%im) then ! a pair: the two tableaux interleaved',
     'be = interleave(self%bt%b, self%bt%b_im)', 'be = interleave(self%bt%b_im, self%bt%b)'),
    ('imex-time', L + 'selah_stepper.F90', 'pure function stage_time_implicit(',
     'c = self%bt%c_im(self%dk_row(k))', 'c = self%bt%c(self%dk_row(k))'),
    # #14 phase 1: the analyses (notes/analysis.py; killed when notes/analysis-check.py fails or no longer reproduces
    # notes/analysis-check.txt) and the programs that measure them
    ('analysis-ssp-ratio', N + 'analysis.py', 'def absolutely_monotonic(', 'v[i] <= 1 + tol', 'v[i] <= 2 + tol'),
    ('analysis-ssp-negative', N + 'analysis.py', 'def absolutely_monotonic(', 'p[i, j] < -tol * scale',
     'p[i, j] < -1e-3 * scale'),
    ('analysis-internal-first-stage', N + 'analysis.py', 'def writes_butcher(', 'np.append(theta[1:], 1.0)',
     'np.append(theta, 1.0)'),
    ('analysis-internal-summation', N + 'analysis.py', 'def writes_butcher(', 'terms = 1 + np.abs(a) @ np.abs(z * y)',
     'terms = np.abs(y)'),
    ('analysis-internal-islands', N + 'analysis.py', 'def internal_amplification(', 'r[_inside(r, curve)]', 'r'),
    ('analysis-tree-symmetry', N + 'analysis.py', 'def symmetry(', 's *= factorial(m) * symmetry(u) ** m',
     's *= symmetry(u) ** m'),
    ('analysis-algebraic-m', N + 'analysis.py', 'def algebraic_stability(', '- b[i] * b[j]', '- 0 * b[j]'),
    ('analysis-a-alpha-sector', N + 'analysis.py', 'def a_alpha(', 'abs(mp.arg(-z))', 'abs(mp.arg(z))'),
    ('analysis-linear-target', N + 'analysis.py', 'def linear_order(', 'mp.mpf(1) / mp.factorial(j)',
     'mp.mpf(1) / mp.factorial(j + 1)'),
    ('analysis-controller-gain', N + 'analysis.py', 'def controller_matrix(', 'm[1, 0], m[1, 1] = -b1 / k',
     'm[1, 0], m[1, 1] = -b1 / (k + 1)'),
    ('vv-internal-unit', 'src/tests/selah_vv_internal.F90', 'real(QP), parameter :: UNIT_R',
     'real(epsilon(1._R_P), QP) / 2._QP', 'real(epsilon(1._R_P), QP) / 20._QP'),
    ('vv-internal-reference', 'src/tests/selah_vv_internal.F90', "case('williamson-2n')",
     'y = y + real(wn%b(i), QP) * dq', 'y = y + real(wn%a(i), QP) * dq'),
    ('vv-controller-settled', 'src/tests/selah_vv_controller.F90', 'settled = osc <', '0.05_R8P', '5._R8P'),
    # #14 phase 2 (G2): the new coefficients, forms, kernels and checks
    ('nystrom3-weight', L + 'selah_lmm.F90', 'function nystrom_beta', '2.333333333333333333333333333333333333333_R_P',
     '2.3333_R_P'),
    ('milne-simpson2-weight', L + 'selah_lmm.F90', 'pure function milne_simpson_beta',
     '1.333333333333333333333333333333333333333_R_P', '1.3334_R_P'),
    ('simpson-order', L + 'selah_lmm.F90', 'p = merge(4_I4P, p + 1_I4P, p == 2_I4P)', 'merge(4_I4P', 'merge(5_I4P'),
    ('heun3-weight', L + 'selah_schemes_fixed.F90', "case('heun-3')", 'bt%b(3) = 3._R_P/4._R_P', 'bt%b(3) = 0.7501_R_P'),
    ('higham-hall-54s-bhat', L + 'selah_schemes_pairs.F90', "case('higham-hall-54s')", 'bt%b_hat(7) = -1._R_P/10._R_P',
     'bt%b_hat(7) = -0.1001_R_P'),
    ('ssp63-alpha', L + 'selah_schemes.F90', 'so%alpha(5,1) = 0.476769811285196_R_P', '0.476769811285196_R_P',
     '0.4768_R_P'),
    ('ssprk2-last-c', L + 'selah_schemes.F90', 'vb(s) = real(s - 1_I4P, R_P) / real(s, R_P)',
     'vc(s) = 1._R_P / real(s, R_P)', 'vc(s) = 1.0001_R_P / real(s, R_P)'),
    ('ssprk-n2-save-stage', L + 'selah_stepper.F90', 'if (k == self%k2_m) call selah_copy', 'k == self%k2_m)',
     'k == self%k2_m + 1_I4P)'),
    ('ssprk-n2-combination', L + 'selah_stepper.F90', 'if (k == self%k2_kc) then',
     'real(self%k2_n, R_P) / real(2_I4P * self%k2_n - 1_I4P, R_P)', '1.0001_R_P * real(self%k2_n, R_P) / real(2_I4P * self%k2_n - 1_I4P, R_P)'),
    ('sspirk32-diagonal', L + 'selah_schemes_dirk.F90', "case('sspirk-32')", 'bt%a(1,1) = 1._R_P/6._R_P',
     'bt%a(1,1) = 0.1667_R_P'),
    ('kcl-3r-carried', L + 'selah_kernel_kcl_stage.INC', 'dt * a * r(i1,i2,i3,i4,i5) + t(i1,i2,i3,i4,i5)',
     '+ t(i1,i2,i3,i4,i5)', '+ 0.5_R_P * t(i1,i2,i3,i4,i5)'),
    ('kcl-error-weight', L + 'selah_kernel_kcl_stage.INC', 'e(i1,i2,i3,i4,i5) = e(i1,i2,i3,i4,i5) + dt * w',
     'dt * w', 'dt * 0.5_R_P * w'),
    ('kcl-setup-c', L + 'selah_stepper.F90', 'self%kcl_c(i) = self%bt%a(i+2,i) - self%bt%b(i)', '- self%bt%b(i)',
     '- 0._R_P * self%bt%b(i)'),
    ('ketcheson-3s-delta', L + 'selah_kernel_ketcheson_3s_stage.INC', 't2 = s2(i1,i2,i3,i4,i5) + delta',
     'delta * q', '0.5_R_P * delta * q'),
    ('pkd53-beta', L + 'selah_schemes.F90', "case('pkd-53-3s')", 'f%beta(2) = 3.0214498165167158e-01_R_P',
     'f%beta(2) = 3.0214e-01_R_P'),
    ('ketcheson-3s-reject', L + 'selah_stepper.F90', 'if (self%form == FORM_KETCHESON_3S) call selah_copy(bx',
     'regs(:,:,:,:,:,3)', 'regs(:,:,:,:,:,1)'),
    # G3 of #14: the Runge-Kutta-Chebyshev form, its stage count and its estimate
    ('rkc-mu-nu-swap', L + 'selah_kernel_rkc_stage.INC', 'y(i1,i2,i3,i4,i5) = c0 * y0(i1,i2,i3,i4,i5) + mu * ym1',
     'mu * ym1(i1,i2,i3,i4,i5) + nu * y(', 'nu * ym1(i1,i2,i3,i4,i5) + mu * y('),
    ('rkc-role-swap-skipped', L + 'selah_stepper.F90', 'if (j > 0_I4P) slot = merge(4_I4P, 5_I4P',
     'merge(4_I4P, 5_I4P', 'merge(4_I4P, 4_I4P'),
    ('rkc-beta-shift', L + 'selah_schemes.F90', 'if (f%beta >= need) then', 's = n', 's = n + 1_I4P'),
    ('rkc-estimate-weight', L + 'selah_stepper.F90', 'call selah_rkc_stage(bx, dt, 0.8_R_P, -0.8_R_P, 0._R_P',
     '0.4_R_P, 0.4_R_P', '0.4_R_P, 0.5_R_P'),
    ('rkc-r0-toggle', L + 'selah_stepper.F90', 'elseif (self%fsal_ready) then ! the accepted step\'s F(Y_s)',
     'self%rc_r0 = 5_I4P - self%rc_r0', 'self%rc_r0 = self%rc_r0'),
    ('rkc2-16-coefficient', L + 'selah_schemes_chebyshev.F90', 'case(216_I4P) ! rkc2-16', 'mu(2) = ',
     'mu(2) = 1.0001_R_P * '),
    # #14 2.6: the IMEX multistep schemes, their implicit ring and their start-up
    ('sbdf3-weight', L + 'selah_lmm.F90', 'case(SCHEME_SBDF_3)', 'a(1:3) = [18._R_P, -9._R_P, 2._R_P]',
     'a(1:3) = [18.001_R_P, -9._R_P, 2._R_P]'),
    ('cnab-implicit-history', L + 'selah_lmm.F90', 'case(SCHEME_CNAB)', 'g(0:1) = [0.5_R_P, 0.5_R_P]',
     'g(0:1) = [0.5_R_P, 0.4_R_P]'),
    ('imex-implicit-level', L + 'selah_stepper.F90', 'do j=0, min(self%hs_mr, c%k - 1_I4P)',
     'REF_IMPLICIT, j, c%g(j+1)', 'REF_IMPLICIT, j + 1_I4P, c%g(j+1)'),
    ('imex-startup-explicit-head', L + 'selah_stepper.F90', 'R^E(U^n) and R^I(U^n) into the rings\' heads',
     'REF_STAGE * REF_BASE + 1_I4P, self%hs_phase)', 'REF_STAGE * REF_BASE + 1_I4P, self%hs_phase + 1_I4P)'),
    # #17 phase 1: the fully implicit schemes' window and update (G1)
    ('firk-recovery-weight', L + 'selah_stepper.F90', 'subroutine firk_setup(self, iterations)',
     'd(j) = (d(j) - sum(m(j,j+1:) * d(j+1:))) / m(j,j)',
     'd(j) = 1.0001_R_P * (d(j) - sum(m(j,j+1:) * d(j+1:))) / m(j,j)'),
    ('firk-ainv-row', L + 'selah_stepper.F90', 'subroutine firk_setup(self, iterations)', 'm = transpose(self%bt%a)',
     'm = self%bt%a'),
    ('firk-stiffly-shortcut-gauss', L + 'selah_stepper.F90', 'subroutine firk_setup(self, iterations)',
     'if (all(self%bt%a(s,:) == self%bt%b)) then', 'if (.true.) then'),
    ('firk-window-state', L + 'selah_stepper.F90', 'subroutine begin_iteration_r5(self, it, bx, q, mask, mask_comp)',
     'call selah_axpy_to(bx, 1._R_P, self%regs', 'call selah_axpy_to(bx, 0.5_R_P, self%regs'),
    # #19 phase 1: the four-stage tableaux built from their nodes (G1); firk-stiffly-shortcut-gauss covers gauss-4
    ('firk4-radau-node', L + 'selah_schemes_firk.F90', "case('radau-iia-4')", 'bt%c(2) = ', 'bt%c(2) = 1.0001_R_P * '),
    ('firk4-lobatto-first-column', L + 'selah_schemes_firk.F90', "case('lobatto-iiic-4')", 'bt%a(2,1) = ',
     'bt%a(2,1) = 0._R_P * '),
    # #17 phase 2: SELAH's transformed solve (G2)
    ('firk-transform-swap', L + 'selah_stepper.F90', 'subroutine solve_iteration(', 'self%fi_t, self%fi_ti,',
     'self%fi_ti, self%fi_t,'),
    ('firk-beta-sign', L + 'selah_kernel_newton_firk.INC', 'mr(v,v) = mr(v,v) + gdt', 'cmplx(adt, -bdt, R_P)',
     'cmplx(adt, bdt, R_P)'),
    # #19 phase 2: the four-stage solve, two complex blocks (G2)
    ('firk4-pair-shift', L + 'selah_kernel_newton_firk.INC', 'mc(v,w) = cmplx(mj(v,w), 0._R_P, R_P)',
     'cmplx(adt2, -bdt2, R_P)', 'cmplx(adt, -bdt, R_P)'),
    ('firk4-beta2-sign', L + 'selah_kernel_newton_firk.INC', 'mc(v,w) = cmplx(mj(v,w), 0._R_P, R_P)',
     'cmplx(adt2, -bdt2, R_P)', 'cmplx(adt2, bdt2, R_P)'),
    ('firk4-t-columns', L + 'selah_kernel_newton_firk.INC', 'd1 = real(bc(v), R_P) ; d2 = aimag(bc(v)) ; d3',
     'd3 = real(bc2(v), R_P) ; d4 = aimag(bc2(v))', 'd4 = real(bc2(v), R_P) ; d3 = aimag(bc2(v))'),
    # the step's dt not reset at begin_step: a later step's new dt meets the stale one (the plan's "LU reused across
    # steps when dt changes": the LU is made per window, so the stale state is the step's dt the solve holds)
    ('firk-stale-dt', L + 'selah_stepper.F90', 'case(FORM_FULLY_IMPLICIT) ! Z_i = 0, the first guess (#17)',
     '      self%fi_dt = 0._R_P\n', ''),
]


def run(cmd: list[str], cwd: Path, timeout: int = 3600) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)


def failing_tests(work: Path, mode: str) -> tuple[bool, list[str]]:
    """Build the tests; return (built, names of the failing test programs)."""
    # --force-compile: FoBiS does not rebuild the dependents of a changed cpp #include (the kernels' .INC bodies)
    b = run(['fobis', 'build', '--mode', mode, '--force-compile'], work)
    if b.returncode != 0 or not (work / 'exe').exists():
        return False, []
    try:  # a mutant that makes a test loop is seen too: the suite timed out (#14 G1: one looped for 20 min)
        t = run(['bash', 'scripts/run_tests.sh'], work, timeout=1800)
    except subprocess.TimeoutExpired:  # the looping test outlives the shell: kill it yourself if no watchdog does
        return True, ['(the suite timed out)']
    # the runner's lines '  FAIL  <program>' / '  XPASS <program>' (the programs' own '  FAIL  <check>' lines are not)
    failed = [line.split()[1].split('/')[-1] for line in t.stdout.splitlines()
              if line.split()[:1] in (['FAIL'], ['XPASS']) and line.split()[1].split('/')[-1].startswith('selah_')]
    if t.returncode != 0 and not failed:
        failed = ['(run_tests.sh failed)']
    return True, failed


def failing_analysis(work: Path) -> list[str]:
    """Run notes/analysis-check.py: ['analysis-check.py'] when it fails or no longer reproduces its committed output."""
    t = run([sys.executable, '-I', 'notes/analysis-check.py'], work, timeout=7200)
    same = t.stdout == (work / 'notes/analysis-check.txt').read_text()
    return [] if t.returncode == 0 and same else ['analysis-check.py']


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--mode', default='tests-gnu')
    ap.add_argument('--workdir', type=Path)
    ap.add_argument('--only', nargs='*')
    args = ap.parse_args()
    repo = Path.cwd()
    work = args.workdir or Path(tempfile.mkdtemp(prefix='selah-mutants-'))
    if work.exists():
        shutil.rmtree(work)
    files = run(['git', 'ls-files'], repo).stdout.split() + run(['git', 'ls-files', '--others', '--exclude-standard'],
                                                                repo).stdout.split()
    for f in files:
        if not (repo / f).is_file():
            continue
        dst = work / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(repo / f, dst)
    for dep in ('PENF', 'FUNDAL', 'GIDEON'):  # GIDEON: the tests' space operators (issue #2)
        shutil.copytree(repo / 'src/third_party' / dep, work / 'src/third_party' / dep, dirs_exist_ok=True)
    built, failed = failing_tests(work, args.mode)
    if not built or failed:
        print(f'baseline is not green ({failed}): fix the suite first')
        return 1
    selected = [m for m in MUTANTS if not args.only or m[0] in args.only]
    if any(m[1].startswith(N) for m in selected) and failing_analysis(work):
        print('baseline: notes/analysis-check.py does not reproduce notes/analysis-check.txt: fix it first')
        return 1
    print(f'baseline green in {work}')
    survivors = []
    for name, rel, anchor, old, new in selected:
        path = work / rel
        original = path.read_text()
        i = original.find(anchor)
        j = original.find(old, i) if i >= 0 else -1
        if i < 0 or j < 0:
            print(f'{name:28s} NOT APPLIED (anchor or text not found)')
            survivors.append(name)
            continue
        path.write_text(original[:j] + new + original[j + len(old):])
        if rel.startswith(N):
            built, failed = True, failing_analysis(work)
        else:
            built, failed = failing_tests(work, args.mode)
        path.write_text(original)
        if not built:
            print(f'{name:28s} does not build (invalid mutant)')
            survivors.append(name)
        elif failed:
            print(f'{name:28s} killed by {", ".join(sorted(set(failed)))}')
        else:
            print(f'{name:28s} SURVIVED')
            survivors.append(name)
        sys.stdout.flush()
    print(f'{len(selected) - len(survivors)} of {len(selected)} mutants killed')
    if survivors:
        print('survivors: ' + ', '.join(survivors))
    return 0 if not survivors else 1


if __name__ == '__main__':
    sys.exit(main())
