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
EPS_R8P = mp.mpf(2) ** -52
OPTIMAL_FORMS = ('euler', 'ssp-22', 'ssp-33', 'ssp-43', 'ssp-53', 'ssp-54', 'ssp-104')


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
TOL_R8P = 64 * EPS_R8P  # the dump's coefficients: R8P digits


def coefficient_tol(data: dict, exact: bool):
    """The precision of a JSON tableau's coefficients: 1e-40 when exact, 10 * 10^-d for d published digits."""
    if exact or not data.get('digits'):
        return analysis.NEGATIVE
    return 10 * mp.mpf(10) ** -int(data['digits'])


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
    """name -> (A, b, stored C): the dump of selah_vv_stability."""
    out, lines = {}, [x for x in DUMP.read_text().splitlines() if x.strip() and not x.startswith('#')]
    i = 0
    while i < len(lines):
        name, s, _order, c = lines[i].split()
        s = int(s)
        a = [[mp.mpf(x) for x in lines[i + 1 + r].split()] for r in range(s)]
        b = [mp.mpf(x) for x in lines[i + 1 + s].split()]
        out[name] = (a, b, mp.mpf(c))
        i += s + 2
    return out


def fmt(c) -> str:
    return 'unbounded (>= 1e30)' if mp.isinf(c) else mp.nstr(c, 15, min_fixed=-1, max_fixed=3)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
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
    ssp = sorted(n for n, c in radius.items() if c > 0)
    print(f'\n{len(radius)} tableaux, {len(ssp)} with C > 0: {", ".join(ssp)}')
    print(f'{len(failures)} failures' if failures else 'all checks ok')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
