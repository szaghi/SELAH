#!/usr/bin/env python3
"""Check the facts the documentation states against the source they describe (SELAH issue #7).

Why: a page that says "21 verification programs" when 37 exist, "five storage forms" when the library has six, or
"GPU" for a program no device run has recorded, is wrong without any link breaking or any build warning. Every fact
this script checks is computed from the source, never typed in here, so the check cannot go stale with the code.

The checks (the registry CHECKS below; each returns its findings, one line each):

- prose: the counts the pages of PROSE_PAGES write ("37 test programs", "Thirty-three programs", "eight Runge-Kutta
  schemes", "five storage forms", "28 of 28 mutants"), digits or spelled-out numbers, found by the patterns of the
  table PROSE_PATTERNS and compared to the computed fact. The facts: the test programs (the files of src/tests/
  holding a `program` unit: a file that also holds a support module still counts; a name containing `_xfail_` is an
  expected failure), the schemes of each family (the elements of RK_SCHEMES, SPLITTING_SCHEMES, LEAPFROG_SCHEMES,
  ADDITIVE_SCHEMES), the storage forms (the FORM_* parameters of selah_storage.F90), the mutants (the entries of
  MUTANTS in scripts/mutation_test.py);
- exports: every name of the `public ::` lists of src/lib/selah.F90 appears in some page of the reference
  directories (EXPORT_DIRS: docs/guide, and docs/reference and docs/start once they exist), as an identifier, in any
  case; a name not meant for users is exempted in EXPORT_EXEMPT with its reason. A name that is also an English word
  (box, stepper, splitting) is satisfied by the word: the check finds the names no page mentions at all;
- fpm: every test program has a [[test]] entry in fpm.toml, or matches a pattern of FPM_EXCLUDED with its reason;
  every entry's `main` is a test program;
- backends: the header table of each page of docs/verification/{accuracy,properties,contracts}/ has a Backends
  column; a page whose Backends cell claims a GPU (GPU, device, A30) must name, in its Program cell, at least one
  program that docs/verification/contracts/device.md mentions (its record of the device runs). The rule is "at least
  one", not "every": a case may run its host programs on the CPU and its device twin on the GPU (C1: the ADAM parity
  on the host, `selah_test_device_adam` on the A30). A page claiming a GPU with no program named (C7: "every program
  of the R4P builds") is a finding: nothing ties its claim to a run. Not checked: that the job postdates the
  program's last change (the ideal; the job table records dates per run, not per program, and a test edited for a
  host reason would then fail the device claim of its page too): device.md's record is the single place to update.

`--self-test` plants each kind of stale fact in a scratch copy of the files the checks read (a wrong count in a page,
a new storage form, a new test program, an unnamed export, a missing fpm entry, a GPU claim with no recorded run, a
dropped mutant) and requires a new finding for each, and no new finding for the correct statements it also plants.

Extension point: a later check (--facts, --about, --pages, --redirects of issue #7) is a function `(root) -> list of
findings` registered in OPTIONAL_CHECKS under its option name; main() adds the option and runs it when given.

Usage: python3 scripts/check_docs.py [--root DIR] [--self-test]     (exit status 1 on a finding)
"""

from __future__ import annotations

import argparse
import ast
import fnmatch
import re
import shutil
import sys
import tempfile
from collections.abc import Callable
from pathlib import Path

LIB = 'src/lib'
TESTS = 'src/tests'
DEVICE_PAGE = 'docs/verification/contracts/device.md'
CASE_DIRS = ('docs/verification/accuracy', 'docs/verification/properties', 'docs/verification/contracts')
EXPORT_DIRS = ('docs/guide', 'docs/reference', 'docs/start')
PROSE_PAGES = ('README.md', 'docs/index.md', 'docs/guide/index.md', 'docs/verification/unit-tests.md',
               'docs/verification/regression.md')

# exported name -> why no reference page needs to name it
EXPORT_EXEMPT: dict[str, str] = {}

# test-program name pattern -> why it has no [[test]] entry in fpm.toml
FPM_EXCLUDED: dict[str, str] = {
    '*_xfail_*': 'an expected failure: it must exit non-zero, and fpm test counts a non-zero exit as a failure',
}

WORDS = {'one': 1, 'two': 2, 'three': 3, 'four': 4, 'five': 5, 'six': 6, 'seven': 7, 'eight': 8, 'nine': 9,
         'ten': 10, 'eleven': 11, 'twelve': 12, 'thirteen': 13, 'fourteen': 14, 'fifteen': 15, 'sixteen': 16,
         'seventeen': 17, 'eighteen': 18, 'nineteen': 19}
TENS = {'twenty': 20, 'thirty': 30, 'forty': 40, 'fifty': 50, 'sixty': 60, 'seventy': 70, 'eighty': 80, 'ninety': 90}
_UNIT = '|'.join(sorted(WORDS, key=len, reverse=True))
_TEN = '|'.join(TENS)
# a count: digits, or a number in words up to 99 (thirty-three, Thirty three, eight)
NUMBER = rf'(?:\d+|(?:{_TEN})(?:[- ](?:{_UNIT}))?|{_UNIT})'

# (pattern with a {N} group for the count, fact key): the counts the pages write. \s+ spans a line break.
PROSE_PATTERNS: list[tuple[str, str]] = [
    (r'\b(?P<n>{N})\s+(?:test\s+|verification\s+)?programs\b', 'programs'),
    (r'\b(?P<n>{N})\s+Runge[\u2013-]Kutta\s+schemes\b', 'rk'),  # an en dash or a hyphen
    (r'\b(?P<n>{N})\s+splittings\b', 'splittings'),
    (r'\b(?P<n>{N})\s+leapfrog\s+schemes\b', 'leapfrog'),
    (r'\b(?P<n>{N})\s+additive\s+(?:splitting\s+)?schemes\b', 'additive'),
    (r'\b(?P<n>{N})\s+storage\s+forms\b', 'forms'),
    (r'\b(?:{N}\s+of\s+)?(?P<n>{N})\s+mutants\b', 'mutants'),
]


def number(text: str) -> int:
    t = text.lower().replace('-', ' ').split()
    if t[0].isdigit():
        return int(t[0])
    return sum(TENS.get(w, WORDS.get(w, 0)) for w in t)


def fortran_statements(path: Path) -> list[str]:
    """The statements of a Fortran source, continuation lines joined, comments and preprocessor lines cut."""
    out, buf = [], ''
    for raw in path.read_text(errors='replace').splitlines():
        if raw.lstrip().startswith('#'):
            continue
        code = raw.split('!')[0].rstrip()
        if code.endswith('&'):
            buf += code[:-1] + ' '
            continue
        stmt = (buf + code.lstrip('& ')).strip() if buf else code.strip()
        buf = ''
        if stmt:
            out.append(stmt)
    return out


def array_size(path: Path, name: str) -> int | None:
    """The number of elements of the array constructor of the parameter `name`, None if not defined."""
    for s in fortran_statements(path):
        m = re.search(rf'::\s*{name}\s*\([^)]*\)\s*=\s*\[(?:[^\]]*::)?([^\]]*)\]', s, re.IGNORECASE)
        if m:
            return len([e for e in m.group(1).split(',') if e.strip()])
    return None


def test_programs(root: Path) -> list[str]:
    """The test programs: the files of src/tests holding a program unit, by their file stem."""
    return sorted(p.stem for p in (root / TESTS).glob('*.[fF]90')
                  if any(re.match(r'(?i)program\s+\w+', s) for s in fortran_statements(p)))


def exported_names(root: Path) -> list[str]:
    names = []
    for s in fortran_statements(root / LIB / 'selah.F90'):
        m = re.match(r'(?i)public\s*::\s*(.*)', s)
        if m:
            names += [n.strip() for n in m.group(1).split(',') if n.strip()]
    return names


def facts(root: Path) -> dict[str, int]:
    """Every count the pages may state, computed from the source."""
    progs = test_programs(root)
    xfail = [p for p in progs if '_xfail_' in p]
    lib = root / LIB
    rk = array_size(lib / 'selah_schemes.F90', 'RK_SCHEMES') or 0
    split = array_size(lib / 'selah_splittings.F90', 'SPLITTING_SCHEMES') or 0
    leap = array_size(lib / 'selah_leapfrog.F90', 'LEAPFROG_SCHEMES') or 0
    additive = array_size(lib / 'selah_additive_splitting.F90', 'ADDITIVE_SCHEMES')
    if additive is None:  # no catalogue array: the splittings plus Lie, if Lie is defined
        stmts = fortran_statements(lib / 'selah_additive_splitting.F90')
        lie = any(re.search(r'(?i)::\s*SCHEME_LIE\s*=', s) for s in stmts)
        additive = split + 1 if lie else split
    forms = {m.group(1).upper() for s in fortran_statements(lib / 'selah_storage.F90')
             for m in [re.search(r'(?i)parameter\s*::\s*(FORM_\w+)\s*=', s)] if m}
    tree = ast.parse((root / 'scripts/mutation_test.py').read_text())
    mutants = next((len(n.value.elts) for n in tree.body if isinstance(n, ast.Assign) and
                    any(getattr(t, 'id', '') == 'MUTANTS' for t in n.targets) and isinstance(n.value, ast.List)), 0)
    return {'programs': len(progs), 'regular': len(progs) - len(xfail), 'xfail': len(xfail), 'rk': rk,
            'splittings': split, 'leapfrog': leap, 'additive': additive, 'forms': len(forms), 'mutants': mutants}


FACT_SOURCE = {
    'programs': 'test programs in src/tests ({regular} regular, {xfail} xfail)',
    'rk': 'elements of RK_SCHEMES (selah_schemes.F90)',
    'splittings': 'elements of SPLITTING_SCHEMES (selah_splittings.F90)',
    'leapfrog': 'elements of LEAPFROG_SCHEMES (selah_leapfrog.F90)',
    'additive': 'elements of ADDITIVE_SCHEMES (selah_additive_splitting.F90)',
    'forms': 'FORM_* parameters (selah_storage.F90)',
    'mutants': 'entries of MUTANTS (scripts/mutation_test.py)',
}


def check_prose(root: Path) -> list[str]:
    f = facts(root)
    out = []
    for page in PROSE_PAGES:
        path = root / page
        if not path.is_file():
            continue
        text = path.read_text()
        for pattern, key in PROSE_PATTERNS:
            for m in re.finditer(pattern.replace('{N}', NUMBER), text, re.IGNORECASE):
                stated = number(m.group('n'))
                if stated != f[key]:
                    line = text.count('\n', 0, m.start()) + 1
                    quote = ' '.join(m.group(0).split())
                    out.append(f'prose: {page}:{line}: "{quote}" states {stated}; the source has {f[key]} '
                               f'{FACT_SOURCE[key].format(**f)}')
    return out


def check_exports(root: Path) -> list[str]:
    pages = [p for d in EXPORT_DIRS if (root / d).is_dir() for p in sorted((root / d).rglob('*.md'))]
    text = '\n'.join(p.read_text() for p in pages)
    dirs = ', '.join(d for d in EXPORT_DIRS if (root / d).is_dir())
    return [f'exports: `{n}` (exported by src/lib/selah.F90) is named in no page of {dirs}'
            for n in exported_names(root)
            if n not in EXPORT_EXEMPT and not re.search(rf'(?<!\w){re.escape(n)}(?!\w)', text, re.IGNORECASE)]


def check_fpm(root: Path) -> list[str]:
    text = (root / 'fpm.toml').read_text()
    entries = {}
    for block in re.split(r'(?m)^\[\[test\]\]\s*$', text)[1:]:
        block = re.split(r'(?m)^\[', block)[0]
        name = re.search(r'(?m)^\s*name\s*=\s*"([^"]+)"', block)
        main = re.search(r'(?m)^\s*main\s*=\s*"([^"]+)"', block)
        entries[name.group(1) if name else '?'] = Path(main.group(1)).stem if main else '?'
    progs = test_programs(root)
    mains = set(entries.values())
    out = [f'fpm: test program `{p}` has no [[test]] entry in fpm.toml and is not in FPM_EXCLUDED' for p in progs
           if p not in mains and not any(fnmatch.fnmatch(p, pat) for pat in FPM_EXCLUDED)]
    out += [f'fpm: [[test]] `{n}` has main `{m}`, which is not a test program of src/tests' for n, m in entries.items()
            if m not in progs]
    return out


def header_row(path: Path) -> dict[str, str] | None:
    """The first data row of the page's first table, by column name."""
    lines = path.read_text().splitlines()
    for i, line in enumerate(lines[:-2]):
        if line.lstrip().startswith('|') and re.match(r'\s*\|[\s:|-]+\|\s*$', lines[i + 1]):
            cols = [c.strip() for c in line.strip().strip('|').split('|')]
            vals = [c.strip() for c in lines[i + 2].strip().strip('|').split('|')]
            return dict(zip(cols, vals, strict=False))
    return None


def check_backends(root: Path) -> list[str]:
    device = root / DEVICE_PAGE
    recorded = set(re.findall(r'\b(selah_\w+)', device.read_text())) if device.is_file() else set()
    progs = test_programs(root)
    out = []
    for d in CASE_DIRS:
        for page in sorted((root / d).glob('*.md')):
            if page.name == 'index.md':
                continue
            rel = page.relative_to(root)
            row = header_row(page)
            if row is None or 'Backends' not in row:
                out.append(f'backends: {rel}: the header table has no Backends column')
                continue
            if not re.search(r'\bGPU\b|\bdevice\b|\bA30\b', row['Backends'], re.IGNORECASE):
                continue
            named = re.findall(r'`([\w*]+)`', row.get('Program', ''))
            names = sorted({p for n in named for p in progs if fnmatch.fnmatch(p, n)})
            if not names:
                out.append(f'backends: {rel}: claims "{row["Backends"]}" but names no test program to tie it to a '
                           f'run of {DEVICE_PAGE}')
            elif not recorded.intersection(names):
                out.append(f'backends: {rel}: claims a GPU, but none of its programs ({", ".join(names)}) is in the '
                           f'device runs recorded by {DEVICE_PAGE}')
    return out


# the default checks, run without options: name -> check
CHECKS: dict[str, Callable[[Path], list[str]]] = {
    'prose': check_prose,
    'exports': check_exports,
    'fpm': check_fpm,
    'backends': check_backends,
}
# the checks run only on their option (--facts, --about, --pages, --redirects: later steps of issue #7)
OPTIONAL_CHECKS: dict[str, Callable[[Path], list[str]]] = {}


def run(root: Path, checks: dict[str, Callable[[Path], list[str]]]) -> list[str]:
    return [f for check in checks.values() for f in check(root)]


# the files the checks read, copied by the self-test
SELF_TEST_FILES = ('src/lib', 'src/tests', 'scripts/mutation_test.py', 'fpm.toml', *PROSE_PAGES, *EXPORT_DIRS,
                   *CASE_DIRS)


def _edit(path: Path, old: str, new: str, count: int = 1) -> None:
    text = path.read_text()
    if old not in text:
        raise SystemExit(f'self-test: anchor {old!r} not in {path}')
    path.write_text(text.replace(old, new, count))


def _append(path: Path, text: str) -> None:
    path.write_text(path.read_text() + text)


def self_test(src: Path) -> int:
    """Plant each kind of stale fact in a scratch copy: each must add a finding; each correct statement none."""
    f = facts(src)
    prog = test_programs(src)[0]
    planted: dict[str, tuple[Callable[[Path], None], bool]] = {
        'prose-programs-digits': (lambda r: _append(r / 'docs/index.md', f'\n{f["programs"] + 4} test programs.\n'),
                                  True),
        'prose-programs-words': (lambda r: _append(r / 'README.md', '\nForty-one programs run.\n'), True),
        'prose-rk': (lambda r: _append(r / 'docs/guide/index.md', f'\n{f["rk"] + 1} Runge\u2013Kutta\nschemes.\n'),
                     True),
        'prose-splittings': (lambda r: _append(r / 'README.md', '\nthree splittings\n'), True),
        'prose-forms': (lambda r: _append(r / 'docs/guide/index.md', '\nin seven storage\n  forms\n'), True),
        'prose-mutants': (lambda r: _append(r / 'docs/verification/regression.md', '\n27 of 27 mutants killed\n'),
                          True),
        'new-storage-form': (lambda r: (_append(r / 'docs/index.md', f'\n{f["forms"]} storage forms\n'),
                                        _edit(r / LIB / 'selah_storage.F90',
                                              "character(*), parameter :: FORM_BUTCHER",
                                              "character(*), parameter :: FORM_PLANTED = 'planted'\n"
                                              "character(*), parameter :: FORM_BUTCHER")), True),
        'new-test-program': (lambda r: (_append(r / 'docs/index.md', f'\n{f["programs"]} test programs\n'),
                                        (r / TESTS / 'selah_test_planted.F90').write_text(
                                            'program selah_test_planted\nendprogram selah_test_planted\n')), True),
        'dropped-mutant': (lambda r: (_append(r / 'README.md', f'\n{f["mutants"]} mutants\n'),
                                      _edit(r / 'scripts/mutation_test.py', "    ('ssp22-weight'",
                                            "    # ('ssp22-weight'")), True),
        'unnamed-export': (lambda r: _edit(r / LIB / 'selah.F90', 'public :: stepper\n',
                                           'public :: stepper\npublic :: planted_export_name\n'), True),
        'missing-fpm-entry': (lambda r: _edit(r / 'fpm.toml', f'name = "{prog}"', 'name = "x"\nmain = "gone.F90"\n#'),
                              True),
        'gpu-claim-unrecorded': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Backends | Program |\n|---|---|---|\n| X1 | CPU; GPU (A30) | `selah_test_kinds` |\n'), True),
        'gpu-claim-no-program': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Backends | Program |\n|---|---|---|\n| X1 | GPU | every program |\n'), True),
        'no-backends-column': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Program |\n|---|---|\n| X1 | `selah_test_kinds` |\n'), True),
        # correct statements: no new finding
        'correct-counts': (lambda r: _append(r / 'README.md',
                                             f'\n{f["programs"]} test programs, {f["rk"]} Runge\u2013Kutta schemes, '
                                             f'{f["splittings"]} splittings, {f["forms"]} storage forms, '
                                             f'{f["mutants"]} of {f["mutants"]} mutants.\n'), False),
        'gpu-claim-recorded': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Backends | Program |\n|---|---|---|\n| X1 | GPU (A30) | `selah_test_kinds`, '
            '`selah_test_device_kernels` |\n'), False),
        # (the program count moves, so only the fpm findings are compared)
        'xfail-not-in-fpm': (lambda r: (r / TESTS / 'selah_test_xfail_planted.F90').write_text(
            'program selah_test_xfail_planted\nendprogram selah_test_xfail_planted\n'), False),
    }
    only = {'xfail-not-in-fpm': 'fpm:'}
    bad = 0
    with tempfile.TemporaryDirectory() as d:
        base = Path(d) / 'base'
        for rel in SELF_TEST_FILES:
            s, t = src / rel, base / rel
            if s.is_dir():
                shutil.copytree(s, t, ignore=shutil.ignore_patterns('*.mod', '*.o'), dirs_exist_ok=True)
            elif s.is_file():
                t.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(s, t)
        before = set(run(base, CHECKS))
        for name, (plant, expect) in planted.items():
            tree = Path(d) / name
            shutil.copytree(base, tree)
            plant(tree)
            new = sorted(x for x in set(run(tree, CHECKS)) - before if x.startswith(only.get(name, '')))
            ok = bool(new) == expect
            bad += not ok
            print(f'self-test {name:24s} new findings {len(new)} (expected {"> 0" if expect else "0"}): '
                  f'{"ok" if ok else "FAIL"}')
            for line in new if not ok else []:
                print(f'    {line}')
            shutil.rmtree(tree)
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--root', default=str(Path(__file__).resolve().parent.parent))
    ap.add_argument('--self-test', action='store_true')
    for option in OPTIONAL_CHECKS:
        ap.add_argument(f'--{option}', action='store_true')
    args = ap.parse_args()
    root = Path(args.root)
    if args.self_test:
        return self_test(root)
    chosen = {k: c for k, c in OPTIONAL_CHECKS.items() if getattr(args, k.replace('-', '_'))}
    f = facts(root)
    print(f'facts: {f["programs"]} test programs ({f["regular"]} regular, {f["xfail"]} xfail); schemes: {f["rk"]} '
          f'Runge-Kutta, {f["splittings"]} splittings, {f["leapfrog"]} leapfrog, {f["additive"]} additive; '
          f'{f["forms"]} storage forms; {f["mutants"]} mutants')
    findings = run(root, chosen or CHECKS)
    for line in findings:
        print(line)
    print(f'check_docs: {len(findings)} finding(s)')
    return 1 if findings else 0


if __name__ == '__main__':
    sys.exit(main())
