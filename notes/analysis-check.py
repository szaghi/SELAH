#!/usr/bin/env python3
"""The analysis tables of SELAH's catalogue (issue #14, phase 1), computed by notes/analysis.py from Butcher arrays.

Why this script exists: SELAH stored an SSP coefficient only for the schemes kept in a Shu-Osher form, and printed "-"
for the others, meaning both "zero" and "not computed" (heun-2 is SSP(2,2), C = 1). Every property phase 1 adds is
computed here for every tableau, independent of its storage form, and the docs read the output.

Sources of the tableaux:

- notes/methods/*.json: the explicit tableaux of #11, exact or with their published digits (methods-check.py's format);
- notes/methods/dirk/*.json: the DIRKs (dirk-imex-check.py's format; the misprinted variants, "expect": "fail", left
  out);
- notes/methods/library-tableaux.dat: every explicit tableau of the library as SELAH types it (R8P digits), the dump
  of `SELAH_VV_DIR=... exe/selah_vv_stability` (tableaux.dat), copied here; it covers the schemes typed only in Fortran
  (ssp-*, lsrk-*, rk4, cash-karp-54, dopri-54, calvo-65, feagin-108, euler, heun-euler-21) and repeats the others.

Checks (exit 1 if any fails):

- the self-test of analysis.py (exact radii: ssp-33 1, SSP(3,2) 2, rk4 0, SSPRK(s,2) s-1 for s = 2..16, backward
  Euler unbounded, trapezoid and gauss-1 2) within 1e-30;
- the stated values: heun-2 1, alexander-2 1 + sqrt(2), trapezoid 2, gauss-1 2 within 1e-30, backward-euler unbounded;
- a tableau in both a JSON file and the dump: the two radii within 1e-12 relative (the library types what the JSON
  holds); every radius is computed with a negativity threshold scaled to its coefficients' precision (analysis.py);
- a scheme with a stored Shu-Osher form: C (Butcher) >= the stored form's ratio - 100 TOL_R8P C, and equal within
  that bound (100 x 64 eps, 1.4e-12 relative) for the catalogue's optimal forms (euler, ssp-22, ssp-33, ssp-43, ssp-53, ssp-54, ssp-104).

Usage:
    python3 -I notes/analysis-check.py > notes/analysis-check.txt    the tables and the checks
    python3 -I notes/analysis-check.py --selftest                    the self-test only
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
DATA = HERE / 'methods'
DUMP = DATA / 'library-tableaux.dat'
LSSP = DATA / 'library-lssp.dat'
FORMS = DATA / 'library-forms.dat'
UNIT_R4P = 2.0 ** -24  # R4P unit roundoff
EPS_R8P = mp.mpf(2) ** -52
OPTIMAL_FORMS = ('euler', 'ssp-22', 'ssp-33', 'ssp-43', 'ssp-53', 'ssp-54', 'ssp-104', 'ssp-63', 'ssprk-93', 'ssprk-163',
                 *(f'ssprk-{s}2' for s in range(3, 17)))


def _module(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


analysis = _module('analysis', 'analysis.py')
methods = _module('methods_check', 'methods-check.py')
dirk = _module('dirk_imex_check', 'dirk-imex-check.py')
mp.mp.dps = 60  # the modules above set their own; 60 digits keep every test of analysis.py 20 digits clear
STATED = {'heun-2': mp.mpf(1), 'alexander-2': 1 + mp.sqrt(2), 'trapezoid': mp.mpf(2), 'gauss-1': mp.mpf(2),
          'backward-euler': mp.inf}  # after the precision is set: 1 + sqrt(2) in 60 digits
STATED.update({f'ssprk-{s}2': mp.mpf(s - 1) for s in range(3, 17)})  # Ketcheson (2008): C = s - 1, n^2 - n (#14 2.2)
STATED.update({'ssprk-93': mp.mpf(6), 'ssprk-163': mp.mpf(12)})
STATED.update({f'sspirk-{m}2': mp.mpf(2 * m) for m in range(2, 17)})  # Ketcheson, Macdonald & Gottlieb (2009)
STATED.update({f'sspirk-{m}3': m - 1 + mp.sqrt(m * m - 1) for m in range(2, 17)})  # eqs. (17), (18): 2m, m-1+sqrt(m^2-1)
PUBLISHED_C = {'ssp-63': mp.mpf('3.51839230899685')}  # Ruuth (2006), Table 1: 15 digits, checked within 1e-9
DOWNWIND_TOL = mp.mpf(10) ** -13  # #16 1.3: the downwind C of the three schemes against the printed ones
# the negativity threshold of the downwind radius for 15 printed digits: their rounding (5e-16 an entry) accumulated in
# the entries that vanish at the optimum. 1e-15 reads it as a violation (C 1e-7 low); the order conditions' 1e-14
# overshoots (1.2e-13 on SSP(9,5)); 5e-15 gives the printed C within 6e-14
DOWNWIND_NEGATIVE = mp.mpf('5e-15')
TOL_R8P = 64 * EPS_R8P  # the dump's coefficients: R8P digits


def coefficient_tol(data: dict, exact: bool):
    """The precision of a JSON tableau's coefficients: 10 * 10^-d when the file gives d digits (decimals, or rationals
    that only approximate the designed coefficients: tsit-pap-75's 20-digit rationals, Kennedy and Carpenter's
    13-digit ratios), 1e-40 otherwise (exact)."""
    if data.get('digits'):  # never below the working precision (60 digits): stepanov-10's 90 digits are read at 60
        return max(10 * mp.mpf(10) ** -int(data['digits']), mp.mpf(10) ** -50)
    return analysis.NEGATIVE


def explicit_json() -> dict:
    """name -> (A as rows, b, tol): the explicit tableaux of notes/methods/*.json."""
    out = {}
    for f in sorted(DATA.glob('*.json')):
        t = methods.Tableau(json.loads(f.read_text()))
        a = [[t.am[i][j] if j < i else mp.mpf(0) for j in range(t.s)] for i in range(t.s)]
        out[t.data['name']] = (a, [methods.to_mp(x) for x in t.weights['b']], coefficient_tol(t.data, t.exact))
    return out


def dirk_json() -> dict:
    """name -> (A, b, tol): the DIRKs of notes/methods/dirk/*.json (the misprinted variants left out)."""
    out = {}
    for f in sorted(DATA.glob('dirk/*.json')):
        data = json.loads(f.read_text())
        if data.get('expect') == 'fail':
            continue
        sc = dirk.Scheme(data)
        t = sc.tab[dirk.IMPLICIT]
        out[data.get('scheme', data['name'])] = (t['am'], t['wm']['b'], coefficient_tol(data, sc.exact))
    return out


def library_dump() -> dict:
    """name -> (A, b, stored C): the dump of selah_vv_stability (the order and the embedded weights: library_pairs)."""
    return {name: (a, b, c) for name, (a, b, c, _o, _p, _bh) in _dump().items()}


def _dump() -> dict:
    """name -> (A, b, stored C, order, embedded order, b_hat or None), from notes/methods/library-tableaux.dat."""
    out, lines = {}, [x for x in DUMP.read_text().splitlines() if x.strip() and not x.startswith('#')]
    i = 0
    while i < len(lines):
        name, s, order, c, pe = lines[i].split()
        s, pe = int(s), int(pe)
        a = [[mp.mpf(x) for x in lines[i + 1 + r].split()] for r in range(s)]
        b = [mp.mpf(x) for x in lines[i + 1 + s].split()]
        bh = [mp.mpf(x) for x in lines[i + 2 + s].split()] if pe > 0 else None
        out[name] = (a, b, mp.mpf(c), int(order), pe, bh)
        i += s + 2 + (pe > 0)
    return out


def library_forms() -> dict:
    """(name, form) -> coefficients: the stored forms of notes/methods/library-forms.dat (Shu-Osher alpha and beta,
    Williamson 2N A and B), the dump of selah_vv_stability."""
    out, lines = {}, [x for x in FORMS.read_text().splitlines() if x.strip() and not x.startswith('#')]
    i = 0
    while i < len(lines):
        name, form, s = lines[i].split()
        s = int(s)
        if form == 'shu-osher':
            rows = [[float(x) for x in lines[i + 1 + r].split()] for r in range(2 * (s + 1))]
            out[name, form] = (rows[:s + 1], rows[s + 1:])
            i += 1 + 2 * (s + 1)
        else:
            out[name, form] = ([float(x) for x in lines[i + 1].split()], [float(x) for x in lines[i + 2].split()])
            i += 3
    return out


def two_register(alpha, beta) -> bool:
    """Whether a Shu-Osher form is the stepper's two-register one (FORM_SHU_OSHER_2R): row i reads only u^n and the
    previous stage. The others (ssp-53, ssp-54, jiang-shu-4; ssp-104 runs in Ketcheson's 2R) run in the Butcher form."""
    return all(alpha[i][k] == 0 for i in range(len(alpha)) for k in range(len(alpha[0])) if k not in (0, i - 1)) and \
        all(beta[i][k] == 0 for i in range(len(beta)) for k in range(len(beta[0])) if k != i - 1)


def internal_table(lib: dict) -> list:
    """(name, form, amplification, z*, bound at z*) for every explicit scheme of the library, in the Butcher form and
    in each stored low-storage form the stepper runs (two-register Shu-Osher, Williamson 2N). Not modelled: the
    Ketcheson 2R form of ssp-104 (its two registers mix stages differently; its Butcher row stands for it)."""
    forms = library_forms()
    rows = []
    for name, (a, b, _c) in lib.items():
        af, bf = [[float(x) for x in r] for r in a], [float(x) for x in b]
        g = analysis.stability_coefficients(af, bf)
        cands = [('butcher', lambda z, a=af, b=bf: analysis.writes_butcher(a, b, z))]
        if (name, 'shu-osher') in forms and two_register(*forms[name, 'shu-osher']):
            al, be = forms[name, 'shu-osher']
            cands.append(('shu-osher', lambda z, al=al, be=be: analysis.writes_shu_osher(al, be, z)))
        if (name, 'williamson-2n') in forms:
            a2, b2 = forms[name, 'williamson-2n']
            cands.append(('williamson-2n', lambda z, a2=a2, b2=b2: analysis.writes_williamson_2n(a2, b2, z)))
        for form, writes in cands:
            amp, z, _k = analysis.internal_amplification(g, writes)
            rows.append((name, form, amp, z, analysis.rounding_bound(writes, z)))
    return rows


def internal_fortran(rows: list) -> str:
    """The include of selah_vv_internal: one point per scheme and form, z* and the bound there."""
    out = ['! Generated by python3 -I notes/analysis-check.py --internal-fortran (#14 1.2): do not edit.',
           '! scheme, form, z* = argmax over |R(z)| = 1 of the internal amplification, the first-order bound there.',
           f'integer, parameter :: N_POINTS = {len(rows)}',
           'character(24), parameter :: P_SCHEME(N_POINTS) = [character(24) :: &']
    out += [f"   '{r[0]}'" + (', &' if i < len(rows) - 1 else ']') for i, r in enumerate(rows)]
    out.append('character(16), parameter :: P_FORM(N_POINTS) = [character(16) :: &')
    out += [f"   '{r[1]}'" + (', &' if i < len(rows) - 1 else ']') for i, r in enumerate(rows)]
    for tag, f in (('P_ZR', lambda r: r[3].real), ('P_ZI', lambda r: r[3].imag), ('P_BOUND', lambda r: r[4]),
                   ('P_AMP', lambda r: r[2])):
        out.append(f'real(QP), parameter :: {tag}(N_POINTS) = [ &')
        out += [f'   {f(r):.10e}_QP' + (', &' if i < len(rows) - 1 else ']') for i, r in enumerate(rows)]
    return '\n'.join(out) + '\n'


def error_tableaux() -> list:
    """(name, kind, A rows, b, order, b_hat or None, embedded order, tol) for every explicit tableau (the JSON's exact or
    published digits where there is one, the library dump otherwise) and every DIRK."""
    out = []
    jsons = {f.stem: json.loads(f.read_text()) for f in sorted(DATA.glob('*.json'))}
    for name, (a, b, _c, order, pe, bh) in _dump().items():
        if name in jsons:
            d = jsons[name]
            t = methods.Tableau(d)
            a = [[t.am[i][j] if j < i else mp.mpf(0) for j in range(t.s)] for i in range(t.s)]
            b = [methods.to_mp(x) for x in t.weights['b']]
            bh = [methods.to_mp(x) for x in t.weights['b_hat']] if 'b_hat' in t.weights else None
            order, pe = int(d['order']), int(d.get('embedded_order', 0))
        tol = coefficient_tol(jsons[name], methods.Tableau(jsons[name]).exact) if name in jsons else TOL_R8P
        out.append((name, 'explicit', a, b, order, bh, pe, tol))
    for f in sorted(DATA.glob('dirk/*.json')):
        d = json.loads(f.read_text())
        if d.get('expect') == 'fail':
            continue
        sc = dirk.Scheme(d)
        t = sc.tab[dirk.IMPLICIT]
        a = [[t['am'][i, j] for j in range(sc.s)] for i in range(sc.s)]
        bh = t['wm'].get('b_hat')
        out.append((d.get('scheme', d['name']), 'dirk', a, t['wm']['b'], int(d['order']), bh,
                    int(d.get('embedded_order', 0)) if bh else 0, coefficient_tol(d, sc.exact)))
    return out


def error_section() -> list[str]:
    """The tables of error constants and pair measures, and the checks of the tree machinery."""
    lines, bad = [], []
    lines.append('\n# Error constants: A^(q) = ||tau^(q)||_2 over the trees of order q, tau(t) = (b^T phi(t) - 1/gamma(t))'
                 '/sigma(t); index = s (A^(p+1))^(1/p)')
    lines.append(f"{'scheme':18s} {'kind':8s} {'s':>3s} {'p':>3s}  {'A^(p+1)':>11s} {'max|tau|':>11s} {'A^(p+2)':>11s}"
                 f"  {'index':>9s}")
    pairs = []
    for name, kind, a, b, p, bh, pe, _tol in error_tableaux():
        ew = analysis.ElementaryWeights(a)
        a1, m1, t1 = analysis.error_norms(ew, b, methods.trees, methods.gamma, p + 1)
        a2, _m2, _t2 = analysis.error_norms(ew, b, methods.trees, methods.gamma, p + 2)
        s = len(b)
        lines.append(f'{name:18s} {kind:8s} {s:3d} {p:3d}  {mp.nstr(a1, 5, min_fixed=0, max_fixed=0):>11s} '
                     f'{mp.nstr(m1, 5, min_fixed=0, max_fixed=0):>11s} {mp.nstr(a2, 5, min_fixed=0, max_fixed=0):>11s}'
                     f'  {mp.nstr(s * a1 ** (mp.mpf(1) / p), 5):>9s}')
        # the tree machinery against two closed forms: the tall tree's tau is g_q - 1/q!, the bushy tree's
        # (b^T c^(q-1) - 1/q)/(q-1)!
        tall, bushy = (), tuple(() for _ in range(p))
        for _k in range(p):
            tall = (tall,)
        tol = mp.mpf(10) ** -40 + 64 * EPS_R8P * max(1, sum(abs(x) for x in b))
        c = [mp.fsum(row) for row in a]
        g = mp.fsum(b[i] * x for i, x in enumerate(_power_ones(a, p)))
        want_tall = g - mp.mpf(1) / mp.factorial(p + 1)
        want_bushy = (mp.fsum(b[i] * c[i] ** p for i in range(s)) - mp.mpf(1) / (p + 1)) / mp.factorial(p)
        if abs(t1[tall] - want_tall) > tol or abs(t1[bushy] - want_bushy) > tol:
            bad.append(f'{name}: tall or bushy tau of order {p + 1} against its closed form')
        if bh is not None and pe > 0:
            pairs.append((name, p, pe) + analysis.pair_ratios(ew, b, bh, pe, methods.trees, methods.gamma))
    lines.append('\n# Pairs (Dormand & Prince 1980): A-hat = ||tau-hat^(p-hat+1)||, B, C, E at order p-hat + 2')
    lines.append(f"{'scheme':18s} {'p':>3s} {'p-hat':>5s}  {'A-hat':>11s} {'B':>9s} {'C':>9s} {'E':>9s}")
    for name, p, pe, ah, bb, cc, ee in pairs:
        lines.append(f'{name:18s} {p:3d} {pe:5d}  {mp.nstr(ah, 5, min_fixed=0, max_fixed=0):>11s} '
                     f'{mp.nstr(bb, 5):>9s} {mp.nstr(cc, 5):>9s} {mp.nstr(ee, 5):>9s}')
    return lines, bad


def implicit_tableaux() -> list:
    """(name, kind, A, b, tol) for every DIRK, the implicit tableau of every IMEX pair (the misprinted variants left
    out) and every fully implicit tableau (#17)."""
    out = [(n, 'dirk', a, b, tol) for n, (a, b, tol) in sorted(dirk_json().items())]
    for f in sorted(DATA.glob('imex/*.json')):
        d = json.loads(f.read_text())
        if d.get('expect') == 'fail':
            continue
        sc = dirk.Scheme(d)
        t = sc.tab[dirk.IMPLICIT]
        out.append((d.get('scheme', d['name']), 'imex', t['am'], t['wm']['b'], coefficient_tol(d, sc.exact)))
    for f in sorted(DATA.glob('firk/*.json')):  # the fully implicit tableaux of #17
        d = json.loads(f.read_text())
        sc = dirk.Scheme(d)
        t = sc.tab[dirk.IMPLICIT]
        out.append((d['name'], 'firk', t['am'], t['wm']['b'], coefficient_tol(d, sc.exact)))
    return out


def algebraic_section():
    """The table of algebraic stability and its checks (the stated results, a planted negative weight)."""
    lines, bad, verdict = [], [], {}
    lines.append('\n# Algebraic stability (Burrage & Butcher 1979): b >= 0 and M = BA + A^T B - b b^T >= 0')
    lines.append(f"{'scheme':18s} {'kind':6s} {'b >= 0':>7s} {'lambda_min(M)':>15s}  algebraically stable")
    for name, kind, a, b, tol in implicit_tableaux():
        bpos, lmin = analysis.algebraic_stability(a, b)
        verdict[name] = stable = bpos and lmin >= -max(tol, analysis.NEGATIVE) * max(1, sum(abs(x) for x in b))
        lines.append(f'{name:18s} {kind:6s} {str(bpos):>7s} {mp.nstr(lmin, 6, min_fixed=-4, max_fixed=4):>15s}  '
                     f'{"yes" if stable else "no"}')
    for name, want in (('backward-euler', True), ('gauss-1', True), ('crouzeix-3', True), ('trapezoid', False),
                       ('gauss-3', True), ('radau-iia-3', True), ('lobatto-iiic-3', True)):
        if verdict.get(name) != want:
            bad.append(f'{name}: algebraically stable {verdict.get(name)}, stated {want}')
    planted = analysis.algebraic_stability([[mp.mpf(1), 0], [mp.mpf(-1), mp.mpf(1)]], [mp.mpf(3) / 2, mp.mpf(-1) / 2])
    if planted[0]:
        bad.append('a planted weight b_2 < 0 is not rejected')
    lines.append(f'backward-euler, gauss-1, and Gauss, Radau IIA and Lobatto IIIC algebraically stable, trapezoid not '
                 f'(Hairer & Wanner II, IV.12); crouzeix-3 '
                 f'computed stable (M singular, lambda_min 0 to 60 digits), kept as a check; a planted b_2 < 0 '
                 f'rejected: {"ok" if not bad else "; ".join(bad)}')
    return lines, bad


def a_alpha_section():
    """A(alpha) of bdf-1..6 from the literals SELAH types (src/lib/selah_lmm.F90, read by notes/foodie-port-multistep.py),
    against the textbook angles and the exact rationals' locus."""
    ms = _module('foodie_port_multistep', 'foodie-port-multistep.py')
    lit = ms.selah_bdf_literals(HERE.parent)
    printed = {1: '90', 2: '90', 3: '86.03', 4: '73.35', 5: '51.84', 6: '17.84'}  # Hairer & Wanner II, V.2
    lines, bad = ['\n# A(alpha) of the BDF schemes (boundary locus of the coefficients SELAH types; degrees)'], []
    lines.append(f"{'scheme':8s} {'A(alpha)':>12s} {'printed':>8s}  exact rationals' locus")
    for k in range(1, 7):
        v = lit[k]
        ang = analysis.a_alpha(analysis.lmm_locus(v[:k], [v[k]] + [mp.mpf(0)] * k))
        ex = [mp.mpf(f.numerator) / f.denominator for f in ms.bdf_rationals(k)]
        ang_x = analysis.a_alpha(analysis.lmm_locus(ex[:k], [ex[k]] + [mp.mpf(0)] * k))
        ok = abs(ang - mp.mpf(printed[k])) <= mp.mpf('0.005') and abs(ang - ang_x) <= mp.mpf(10) ** -10
        bad += [] if ok else [f'bdf-{k}: {ang} against {printed[k]} / {ang_x}']
        lines.append(f'bdf-{k:<4d} {mp.nstr(ang, 8):>12s} {printed[k]:>8s}  {mp.nstr(ang_x, 8)}  {"ok" if ok else "FAIL"}')
    lines.append('The Nordsieck BDF of order q is bdf-<q> at a constant step (notes/nordsieck-check.py): the same angles.')
    return lines, bad


def lssp_dump() -> dict:
    """name -> (A, b, stored C, order): the linear-SSP family (notes/methods/library-lssp.dat)."""
    out, lines = {}, [x for x in LSSP.read_text().splitlines() if x.strip() and not x.startswith('#')]
    i = 0
    while i < len(lines):
        name, s, order, c, _pe = lines[i].split()
        s = int(s)
        a = [[mp.mpf(x) for x in lines[i + 1 + r].split()] for r in range(s)]
        out[name] = (a, [mp.mpf(x) for x in lines[i + 1 + s].split()], mp.mpf(c), int(order))
        i += s + 2
    return out


def linear_section():
    """Linear order of every tableau (and of the linear-SSP family, with its SSP coefficient), with its checks."""
    lines, bad = ['\n# Linear order: the largest p with b^T A^(j-1) 1 = 1/j!, j <= p (u\' = lambda u)'], []
    lines.append(f"{'scheme':18s} {'kind':8s} {'order':>5s} {'linear order':>12s}")
    for name, kind, a, b, p, _bh, _pe, tol in error_tableaux():
        lo, limit = analysis.linear_order(a, b, tol)
        if lo < p:
            bad.append(f'{name}: linear order {lo} below its order {p}')
        shown = f'>= {lo}' if limit else str(lo)
        lines.append(f'{name:18s} {kind:8s} {p:5d} {shown:>12s}' + ('  (above the order)' if lo > p else ''))
    for name, (a, b, c, p) in lssp_dump().items():
        lo, limit = analysis.linear_order(a, b, TOL_R8P)
        cr = analysis.ssp_radius(a, b, tol=TOL_R8P)
        good = (lo == p or (limit and lo <= p)) and abs(cr - c) <= 100 * TOL_R8P * max(1, c)
        bad += [] if good else [f'{name}: linear order {lo} (declared {p}), C {cr} (stored {c})']
        shown = f'>= {lo}' if limit else str(lo)
        lines.append(f'{name:18s} {"lssp":8s} {p:5d} {shown:>12s}  C = {mp.nstr(cr, 6)}')
    rk4a = [[0, 0, 0, 0], [mp.mpf(1) / 2, 0, 0, 0], [0, mp.mpf(1) / 2, 0, 0], [0, 0, 1 + mp.mpf(10) ** -20, 0]]
    rk4b = [mp.mpf(1) / 6, mp.mpf(1) / 3, mp.mpf(1) / 3, mp.mpf(1) / 6]
    planted = analysis.linear_order(rk4a, rk4b, analysis.NEGATIVE)[0]
    bad += [] if planted < 4 else ['rk4 with a_43 + 1e-20 keeps linear order 4']
    lines.append(f'every linear order >= the order (">= p": the next condition is below the coefficients\' '
                 f'precision, 1/(p+1)! < tol); lssp-<s> s, lssp-<s>-1 s - 1, C stored = Kraaijevanger\'s; rk4 with '
                 f'a_43 + 1e-20: linear order {planted}: {"ok" if not bad else "; ".join(bad)}')
    return lines, bad


NOT_MODELLED = {'dopri-853': 'its estimate combines two (DOP853)', 'bs-54': 'two estimates, both must pass'}


def controller_table() -> list:
    """(pair, z*, a, b, k, {controller: spectral radius}) for every pair of the library at its real-axis boundary."""
    rows = []
    for name, (a, b, _c, _o, pe, bh) in _dump().items():
        if pe == 0 or name in NOT_MODELLED:
            continue
        af = [[float(x) for x in r] for r in a]
        g = analysis.stability_coefficients(af, [float(x) for x in b])
        gh = analysis.stability_coefficients(af, [float(x) for x in bh])
        ge = [x - y for x, y in zip(g, gh, strict=True)]
        z = analysis.real_boundary(g)
        da, db, k = analysis.dlog_modulus(g, z), analysis.dlog_modulus(ge, z), pe + 1
        rho = {c: analysis.spectral_radius(analysis.controller_matrix(da, db, k, *v))
               for c, v in analysis.CONTROLLERS.items()}
        rows.append((name, z, da, db, k, rho))
    return rows


# The elementary controller's spectral radius at the real-axis boundary as Higham & Hall (1990, J. Comput. Appl. Math.
# 29, 25, Tables 1 and 3: mu_pi) print it, 3 digits: an independent check of the linearisation (#14 2.1)
PUBLISHED_ELEMENTARY = {'higham-hall-54': mp.mpf('0.925'), 'higham-hall-54s': mp.mpf('0.731')}


def controller_section() -> tuple[list[str], list[str]]:
    lines = ['\n# Controller stability at the real-axis boundary (Hall 1985): spectral radius of the linearised map, < 1 '
             'stable']
    lines.append(f"{'pair':18s} {'z*':>9s} {'a':>8s} {'b':>8s} {'k':>3s}  " +
                 ' '.join(f'{c:>10s}' for c in analysis.CONTROLLERS))
    for name, z, da, db, k, rho in controller_table():
        lines.append(f'{name:18s} {z:9.4f} {da:8.3f} {db:8.3f} {k:3d}  ' +
                     ' '.join(f'{rho[c]:10.4f}' for c in analysis.CONTROLLERS))
    lines.append('not modelled: ' + '; '.join(f'{n} ({why})' for n, why in NOT_MODELLED.items()))
    rows = {r[0]: r[5]['elementary'] for r in controller_table()}
    bad = [f'{n}: elementary {rows.get(n)} vs published {v}' for n, v in PUBLISHED_ELEMENTARY.items()
           if n not in rows or abs(rows[n] - float(v)) > 5e-4]
    lines.append('elementary controller against Higham & Hall (1990) mu_pi: ' +
                 ', '.join(f'{n} {rows.get(n, float("nan")):.4f} ({v})' for n, v in PUBLISHED_ELEMENTARY.items()) +
                 f' within 5e-4  {"ok" if not bad else "FAIL"}')
    return lines, bad


def controller_fortran() -> str:
    """The include of selah_vv_controller: per pair its real-axis boundary and the predicted radius per controller."""
    rows = controller_table()
    n = len(rows)
    out = ['! Generated by python3 -I notes/analysis-check.py --controller-fortran (#14 1.7): do not edit.',
           f'integer, parameter :: N_PAIRS = {n}',
           'character(24), parameter :: C_PAIR(N_PAIRS) = [character(24) :: &']
    out += [f"   '{r[0]}'" + (', &' if i < n - 1 else ']') for i, r in enumerate(rows)]
    out.append('real(R8P), parameter :: C_ZSTAR(N_PAIRS) = [ &')
    out += [f'   {r[1]:.10e}_R8P' + (', &' if i < n - 1 else ']') for i, r in enumerate(rows)]
    out.append('real(R8P), parameter :: C_RHO(4, N_PAIRS) = reshape([ &')
    flat = [f'{r[5][c]:.6f}_R8P' for r in rows for c in analysis.CONTROLLERS]
    for i in range(0, len(flat), 4):
        out.append('   ' + ', '.join(flat[i:i + 4]) + (', &' if i + 4 < len(flat) else '], [4, N_PAIRS])'))
    return '\n'.join(out) + '\n'


def _power_ones(a, p):
    """A^p 1 (the tall tree's stage vector of order p + 1)."""
    v = [mp.mpf(1)] * len(a)
    for _ in range(p):
        v = [mp.fsum(a[i][j] * v[j] for j in range(len(a))) for i in range(len(a))]
    return v


def fmt(c) -> str:
    return 'unbounded (>= 1e30)' if mp.isinf(c) else mp.nstr(c, 15, min_fixed=-1, max_fixed=3)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--internal-fortran', action='store_true', help='print the include of selah_vv_internal')
    ap.add_argument('--controller-fortran', action='store_true', help='print the include of selah_vv_controller')
    args = ap.parse_args()
    if args.controller_fortran:
        print(controller_fortran(), end='')
        return 0
    if args.internal_fortran:
        print(internal_fortran(internal_table(library_dump())), end='')
        return 0
    failures = analysis.selftest()
    print(f"self-test of analysis.py: {'ok' if not failures else 'FAIL: ' + '; '.join(failures)}")
    if args.selftest:
        return 1 if failures else 0
    exp, dirks, lib = explicit_json(), dirk_json(), library_dump()
    radius = {}
    print('\n# SSP coefficient C (Kraaijevanger), from the Butcher arrays')
    print(f"{'scheme':18s} {'kind':8s} {'source':8s} {'s':>3s}  {'C':22s} stored form")
    for name in sorted(set(exp) | set(lib), key=lambda n: (n not in lib, list(lib).index(n) if n in lib else 0, n)):
        src = 'json' if name in exp else 'library'
        a, b, tol = exp[name] if name in exp else (*lib[name][:2], TOL_R8P)
        radius[name] = c = analysis.ssp_radius(a, b, tol=tol)
        stored = fmt(lib[name][2]) if name in lib and lib[name][2] > 0 else '-'
        print(f'{name:18s} {"explicit":8s} {src:8s} {len(b):3d}  {fmt(c):22s} {stored}')
    for name in sorted(dirks):
        a, b, tol = dirks[name]
        radius[name] = c = analysis.ssp_radius(a, b, tol=tol)
        print(f'{name:18s} {"dirk":8s} {"json":8s} {len(b):3d}  {fmt(c):22s} -')

    print('\n# checks')
    for name, want in STATED.items():
        got = radius[name]
        ok = got == want if mp.isinf(want) else abs(got - want) <= mp.mpf(10) ** -30
        failures += [] if ok else [f'{name}: C = {fmt(got)}, stated {fmt(want)}']
        print(f'stated {name}: {fmt(want)}  {"ok" if ok else "FAIL"}')
    for name, want in PUBLISHED_C.items():
        ok = abs(radius[name] - want) <= mp.mpf(10) ** -9 * want
        failures += [] if ok else [f'{name}: C = {fmt(radius[name])}, published {fmt(want)}']
        print(f'published {name}: {fmt(want)}, computed {fmt(radius[name])} within 1e-9  {"ok" if ok else "FAIL"}')
    both = sorted(set(exp) & set(lib))
    worst = max(abs(analysis.ssp_radius(*lib[n][:2], tol=TOL_R8P) - radius[n]) / max(1, radius[n]) for n in both)
    ok = worst <= mp.mpf(10) ** -12
    failures += [] if ok else [f'json vs library: {mp.nstr(worst, 3)}']
    print(f'json and library dump agree on {len(both)} tableaux: worst relative difference {mp.nstr(worst, 3)}  '
          f'{"ok" if ok else "FAIL"}')
    for name, (_a, _b, stored) in lib.items():
        if stored <= 0:
            continue
        c, tol = radius[name], 100 * TOL_R8P * max(1, stored)  # the R8P radii overshoot by a few TOL_R8P
        ok = c >= stored - tol and (name not in OPTIMAL_FORMS or abs(c - stored) <= tol)
        failures += [] if ok else [f'{name}: C {fmt(c)} vs stored {fmt(stored)}']
        rel = 'equal' if abs(c - stored) <= tol else 'larger'
        print(f'stored form of {name}: {fmt(stored)}, Butcher C {rel}  {"ok" if ok else "FAIL"}')
    print('\n# SSP coefficient with a downwind residual (#16): Kraaijevanger\'s radius of |K|, F~ on the stages of '
          'negative weight')
    print(f"{'scheme':18s} {'s':>3s}  {'C (downwind)':22s} {'printed':18s} difference")
    for f in sorted(DATA.glob('*.json')):
        data = json.loads(f.read_text())
        if 'downwind' not in data:
            continue
        name = data['name']
        a, b, tol = exp[name]
        c = analysis.downwind_ssp_radius(a, b, tol=DOWNWIND_NEGATIVE if data.get('digits') == 15 else tol)
        want = mp.mpf(data['downwind']['ssp_coefficient'])
        ok = abs(c - want) <= DOWNWIND_TOL
        failures += [] if ok else [f'{name}: downwind C = {fmt(c)}, printed {fmt(want)}']
        print(f'{name:18s} {len(b):3d}  {fmt(c):22s} {data["downwind"]["ssp_coefficient"]:18s} '
              f'{mp.nstr(abs(c - want), 3)} (<= 1e-13 {"ok" if ok else "FAIL"})')
    print('\n# Internal amplification (Ketcheson, Loczi & Parsani 2014): max over S of |theta_w(z)|, per stored form')
    print(f"{'scheme':18s} {'form':14s} {'amplification':>13s}  {'z*':>18s}  {'R4P floor/step':>14s}  bound(z*)")
    for name, form, amp, z, bound in internal_table(lib):
        print(f'{name:18s} {form:14s} {amp:13.4f}  {z.real:8.4f}{z.imag:+9.4f}i  {amp * UNIT_R4P:14.2e}  {bound:.4f}')
    elines, ebad = error_section()
    print('\n'.join(elines))
    ew = analysis.ElementaryWeights([[0, 0, 0, 0], [mp.mpf(1) / 2, 0, 0, 0], [0, mp.mpf(1) / 2, 0, 0], [0, 0, 1, 0]])
    rk4 = analysis.error_norms(ew, [mp.mpf(1) / 6, mp.mpf(1) / 3, mp.mpf(1) / 3, mp.mpf(1) / 6], methods.trees,
                               methods.gamma, 5)[0]
    ok = abs(rk4 - mp.sqrt(1745) / 2880) <= mp.mpf(10) ** -40
    failures += ([] if ok else [f'rk4 A^(5) = {rk4}']) + ebad
    print(f'\nrk4 A^(5) = sqrt(1745)/2880 within 1e-40  {"ok" if ok else "FAIL"}; tall and bushy trees against their '
          f'closed forms: {"ok" if not ebad else "; ".join(ebad)}')
    clines, cbad = controller_section()
    print('\n'.join(clines))
    failures += cbad
    nlines, nbad = linear_section()
    print('\n'.join(nlines))
    failures += nbad
    llines, lbad = a_alpha_section()
    print('\n'.join(llines))
    failures += lbad
    alines, abad = algebraic_section()
    print('\n'.join(alines))
    failures += abad
    ssp = sorted(n for n, c in radius.items() if c > 0)
    print(f'\n{len(radius)} tableaux, {len(ssp)} with C > 0: {", ".join(ssp)}')
    print(f'{len(failures)} failures' if failures else 'all checks ok')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
