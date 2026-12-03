#!/usr/bin/env python3
"""Check that every integrator of FOODIE has a SELAH scheme (SELAH issue #10).

Why this script exists: SELAH ports FOODIE's whole catalogue (86 scheme names in 13 families). The port is tracked
by one table, docs/cookbook/foodie.md, which maps each FOODIE name to its SELAH scheme or to "—" while the scheme is
not ported yet, and by one function, `selah_scheme_name` in src/lib/selah_foodie_names.F90, which gives the same map
to a program. This check keeps the three in step:

- the FOODIE names are read from FOODIE's sources (`supported_schemes_` of each src/lib/foodie_integrator_*.F90,
  built from the module's `class_name_`), never typed in here;
- every FOODIE name is a row of the table, once, and the table has no other FOODIE name;
- every SELAH name of the table is a scheme of SELAH's catalogue: a `SCHEME_*` constant of src/lib/, or a member of a
  parametrised family listed in FAMILIES (its name with `<s>` for the parameter);
- the table and `selah_scheme_name` agree on every FOODIE name (the same SELAH name, or both unmapped).

It prints the counts and the unmapped names. `--self-test` plants a wrong SELAH name, a missing row and a mismatch
with the module, and checks that each one is caught.

Usage: python3 scripts/check_foodie_parity.py [--foodie DIR] [--root DIR] [--self-test]   (exit status 1 on a finding)
"""

from __future__ import annotations

import argparse
import re
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLE = 'docs/cookbook/foodie.md'
MODULE = 'src/lib/selah_foodie_names.F90'
# parametrised SELAH families: name pattern -> the source file and the text that defines the family
FAMILIES: dict[str, tuple[str, str]] = {
    'lssp-<s>': ('src/lib/selah_schemes.F90', 'pure function lssp_name(s, order_s)'),
    'lssp-<s>-1': ('src/lib/selah_schemes.F90', 'pure function lssp_name(s, order_s)'),
}
UNMAPPED = '—'


def foodie_names(foodie: Path) -> list[str]:
    """The scheme names FOODIE supports, in the order of its sources."""
    names: list[str] = []
    for src in sorted((foodie / 'src/lib').glob('foodie_integrator_*.F90')):
        text = src.read_text()
        m = re.search(r"class_name_\s*=\s*'([^']+)'", text)
        if not m:
            continue
        cls = m.group(1)
        m = re.search(r'supported_schemes_\([^)]*\)\s*=\s*\[(.*?)\]', text, re.S)
        if not m:
            continue
        body = re.sub(r'!<[^\n]*', '', m.group(1)).replace('&', ' ')
        for item in body.split(','):
            item = item.strip()
            s = re.fullmatch(r"trim\(class_name_\)(?:\s*//\s*'([^']*)')?", item)
            if s is None:
                raise SystemExit(f'{src.name}: cannot read the scheme list item {item!r}')
            names.append(cls + (s.group(1) or '').strip())
    return names


def selah_catalogue(root: Path) -> set[str]:
    """SELAH's scheme names: the values of the SCHEME_* constants of src/lib/, and the members of ab-<k>, am-<k>, abm-<k>, bdf-<k>."""
    names: set[str] = set()
    for src in (root / 'src/lib').glob('*.F90'):
        for m in re.finditer(r"character\(\*\),\s*parameter\s*::\s*SCHEME_\w+\s*=\s*'([^']+)'", src.read_text()):
            names.add(m.group(1))
    # the Adams-Bashforth family, ab-<k> for k = 1 .. AB_MAX_STEPS (selah_lmm.F90: ab_name, no constant per member)
    lmm = root / 'src/lib/selah_lmm.F90'
    m = re.search(r'AB_MAX_STEPS\s*=\s*(\d+)_I4P', lmm.read_text()) if lmm.is_file() else None
    if m:
        names.update(f'ab-{k}' for k in range(1, int(m.group(1)) + 1))
    # the Adams-Moulton family, am-<k> for k = 0 .. AM_MAX_STEPS (selah_lmm.F90: am_name)
    m = re.search(r'AM_MAX_STEPS\s*=\s*(\d+)_I4P', lmm.read_text()) if lmm.is_file() else None
    if m:
        names.update(f'am-{k}' for k in range(0, int(m.group(1)) + 1))
    # the Adams-Bashforth-Moulton family, abm-<k> for k = 1 .. ABM_MAX_STEPS (selah_lmm.F90: abm_name)
    m = re.search(r'ABM_MAX_STEPS\s*=\s*(\d+)_I4P', lmm.read_text()) if lmm.is_file() else None
    if m:
        names.update(f'abm-{k}' for k in range(1, int(m.group(1)) + 1))
    # the BDF family, bdf-<k> for k = 1 .. BDF_MAX_STEPS (selah_lmm.F90: bdf_name)
    m = re.search(r'BDF_MAX_STEPS\s*=\s*(\d+)_I4P', lmm.read_text()) if lmm.is_file() else None
    if m:
        names.update(f'bdf-{k}' for k in range(1, int(m.group(1)) + 1))
    return names


def table_rows(root: Path) -> list[tuple[str, str]]:
    """(FOODIE name, SELAH name or UNMAPPED) for each row of the mapping table."""
    rows = []
    for line in (root / TABLE).read_text().splitlines():
        m = re.match(r'\|\s*`([a-z0-9_]+)`\s*\|\s*(`([^`]+)`|' + UNMAPPED + r')\s*\|', line)
        if m:
            rows.append((m.group(1), m.group(3) or UNMAPPED))
    return rows


def module_map(root: Path) -> dict[str, str]:
    """FOODIE name -> SELAH name, as `selah_scheme_name` gives it (the constants resolved through the catalogue)."""
    text = (root / MODULE).read_text()
    consts: dict[str, str] = {}
    for src in (root / 'src/lib').glob('*.F90'):
        for m in re.finditer(r"character\(\*\),\s*parameter\s*::\s*(SCHEME_\w+)\s*=\s*'([^']+)'", src.read_text()):
            consts[m.group(1)] = m.group(2)
    out: dict[str, str] = {}
    body = text[text.index('select case'):text.index('endselect')]
    for m in re.finditer(r"case\s*\(((?:\s*'[^']+'\s*,?\s*&?\s*)+)\)\s*\n\s*name\s*=\s*(\w+|'[^']*')"
                         r"(?:\s*;\s*if\s*\(present\(stages\)\)\s*name\s*=\s*lssp_name\(stages,\s*order_s=\.(true|false)\.\))?",
                         body):
        target = m.group(2)
        value = target.strip("'") if target.startswith("'") else consts.get(target, f'?{target}')
        if m.group(3):  # the linear-SSP family: the name is built from the stage count
            value = 'lssp-<s>' if m.group(3) == 'true' else 'lssp-<s>-1'
        for f in re.findall(r"'([^']+)'", m.group(1)):
            out[f] = value
    return out


def family_member(name: str, root: Path) -> bool:
    """True if `name` is a parametrised family of FAMILIES whose definition is in the sources."""
    if name not in FAMILIES:
        return False
    path, marker = FAMILIES[name]
    return marker in (root / path).read_text()


def check(root: Path, foodie: Path, quiet: bool = False) -> int:
    findings = []
    fnames = foodie_names(foodie)
    catalogue = selah_catalogue(root)
    rows = table_rows(root)
    seen: dict[str, int] = {}
    for f, _ in rows:
        seen[f] = seen.get(f, 0) + 1
    findings += [f'{TABLE}: FOODIE name {f} listed {n} times' for f, n in seen.items() if n > 1]
    findings += [f'{TABLE}: FOODIE name {f} has no row' for f in fnames if f not in seen]
    findings += [f'{TABLE}: {f} is not a FOODIE name' for f in seen if f not in fnames]
    table = dict(rows)
    for f, s in rows:
        if s != UNMAPPED and s not in catalogue and not family_member(s, root):
            findings.append(f'{TABLE}: {f} -> {s}, which is not a SELAH scheme')
    mod = module_map(root)
    for f in fnames:
        t = table.get(f, UNMAPPED)
        m = mod.get(f, UNMAPPED)
        if t != m:
            findings.append(f'{f}: the table gives {t}, selah_scheme_name gives {m}')
    mapped = [f for f in fnames if table.get(f, UNMAPPED) != UNMAPPED]
    unmapped = [f for f in fnames if table.get(f, UNMAPPED) == UNMAPPED]
    if not quiet:
        print(f'FOODIE: {len(fnames)} scheme names; mapped to SELAH: {len(mapped)}; unmapped: {len(unmapped)}')
        if unmapped:
            print('unmapped: ' + ', '.join(unmapped))
        for line in findings:
            print('  FINDING ' + line)
        print(f'check_foodie_parity: {len(findings)} finding(s)')
    return 1 if findings else 0


def self_test(root: Path, foodie: Path) -> int:
    """Plant each kind of drift in a scratch copy and check that it is caught."""
    failures = 0
    plants = {
        'a wrong SELAH name': (TABLE, '| `runge_kutta_ssp_stages_3_order_3` | `ssp-33`',
                               '| `runge_kutta_ssp_stages_3_order_3` | `ssp-333`'),
        'a missing row': (TABLE, '| `leapfrog_raw` |', '| `not_foodie` |'),
        'a mismatch with the module': (MODULE, 'name = SCHEME_SSP_33', 'name = SCHEME_SSP_22'),
    }
    if check(root, foodie, quiet=True) != 0:
        print('self-test: the unplanted tree has findings')
        return 1
    for what, (path, old, new) in plants.items():
        with tempfile.TemporaryDirectory() as tmp:
            scratch = Path(tmp)
            for part in ('src/lib', 'docs/cookbook'):
                shutil.copytree(root / part, scratch / part)
            text = (scratch / path).read_text()
            if old not in text:
                print(f'self-test: cannot plant {what}: {old!r} not in {path}')
                failures += 1
                continue
            (scratch / path).write_text(text.replace(old, new, 1))
            caught = check(scratch, foodie, quiet=True) != 0
            print(f'self-test: {what}: {"caught" if caught else "MISSED"}')
            failures += 0 if caught else 1
    print(f'check_foodie_parity self-test: {failures} failure(s)')
    return 1 if failures else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--foodie', type=Path, default=Path.home() / 'fortran/FOODIE', help='FOODIE source tree')
    ap.add_argument('--root', type=Path, default=ROOT, help='SELAH source tree')
    ap.add_argument('--self-test', action='store_true', help='plant each kind of drift and check it is caught')
    args = ap.parse_args()
    if not (args.foodie / 'src/lib').is_dir():
        print(f'{args.foodie}: not a FOODIE source tree')
        return 1
    return self_test(args.root, args.foodie) if args.self_test else check(args.root, args.foodie)


if __name__ == '__main__':
    sys.exit(main())
