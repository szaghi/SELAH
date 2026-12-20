#!/usr/bin/env python3
"""Check the facts the documentation states against the source they describe (SELAH issue #7).

Why: a page that says "21 verification programs" when 37 exist, "five storage forms" when the library has six, or
"GPU" for a program no device run has recorded, is wrong without any link breaking or any build warning. Every fact
this script checks is computed from the source, never typed in here, so the check cannot go stale with the code.

The checks (the registry CHECKS below; each returns its findings, one line each):

- prose: the counts the pages of PROSE_PAGES write ("37 test programs", "Thirty-three programs", "eight Runge-Kutta
  schemes", "five storage forms", "28 of 28 mutants", "206 deliberate defects", "23008 values pinned"), digits or spelled-out numbers, found by the patterns of the
  table PROSE_PATTERNS and compared to the computed fact. The facts: the test programs (the files of src/tests/
  holding a `program` unit: a file that also holds a support module still counts; a name containing `_xfail_` is an
  expected failure), the schemes of each family (the elements of RK_SCHEMES, SPLITTING_SCHEMES, LEAPFROG_SCHEMES,
  ADDITIVE_SCHEMES), the storage forms (the FORM_* parameters of selah_storage.F90), the mutants (the entries of
  MUTANTS in scripts/mutation_test.py), the golden file's values (the numbers of the file selah_test_golden reads,
  GOLDEN_R8). The verification landings' cards are prose pages too: their counts went stale for three releases
  before they were (C4 at v13's 15168 values while v18 pinned 23008);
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
- figures: the case figures of the verification pages (CASE_DIRS). A page whose header table says Figure = yes
  ("yes", or "yes, and a cast") embeds at least one image; a page that says otherwise embeds none. Every image a case
  page embeds (`![alt](path)` or `<img src="path">`, a path under PUBLIC when it starts with /, else relative to the
  page; a plain link to a figure is not an embed) exists, and so does its dark twin `<name>-dark.png` next to it (the
  docs theme shows it in the dark theme: docs/scripts/figure_theme.py). A default check: it reads the pages and
  looks up files, no build; the figures themselves are written by scripts/run_vv.sh, never by hand.
- license: every LICENSE.*.md of the repository root is listed on the License page (LICENSE_PAGE) in a table row that
  names the file and gives its SPDX id in the table's SPDX column (plain or in backticks), and the ids of those rows
  are exactly the alternatives of
  fpm.toml's `license` (its ` OR `-separated SPDX expression). A default check, not an option: it reads sources only,
  needs no build, and a license added or dropped must not reach a release with the page saying otherwise.
- install: the Installation page (INSTALL_PAGE) has a table whose first column is "Mode" listing exactly the modes of
  `fobis build --lmodes` (one per row, the name in backticks), each with the help text FoBiS prints (backticks
  ignored, white space collapsed), and a table whose first column is "Varset" listing exactly the `[varset:*]`
  sections of the fobos. A default check: `fobis build --lmodes` reads the fobos only (no fetch, no build) and
  answers in about 0.2 s. Without FoBiS on the PATH (or when it fails) the modes are read from the fobos itself: the
  names of the [modes] `modes` list and each section's `help`, what FoBiS lists. CI's matrix.sh runs this script in
  the fortran-toolchains images, where `fobis` is installed (the same script runs `fobis fetch` next).

The optional checks (OPTIONAL_CHECKS, each run alone by its option):

- --redirects: the moved pages of docs/.vitepress/theme/redirects.ts (`pageRedirects`, old site path -> new one).
  Every key is no longer a page (no docs/<key>.md nor docs/<key>/index.md: a page there would never be redirected,
  it would shadow the move), every value is a page (or the generated `/api/`), and no page links to a key: the
  internal links of docs/**/*.md (Markdown links, href="...", frontmatter `link:`), of docs/.vitepress/config.mts
  and of README.md (its links to the published site), relative ones resolved against the page, are compared to the
  keys as site paths (no .md/.html, no #anchor, no base). A link to an old path works only through the 404 page's
  client-side redirect.
- --walk: the reading order of the BUILT site (docs/.vitepress/dist: run `npm run docs:build` first). The walk starts
  at WALK_START (/guide/, the first page of the `'/'` sidebar) and follows each page's "Next page" link (VitePress's
  `a.pager-link.next`) until a page has none. The sidebar is parsed from the built HTML of the start page (its
  `<aside class="VPSidebar">`, the sidebar VitePress renders for `'/'`), not from config.mts: it is what a reader
  sees. Findings: a sidebar page the walk misses, a page the walk visits twice (a cycle stops the walk), a page the
  walk reaches that is not in the sidebar, a sidebar entry listed twice, a start page that is not the sidebar's
  first, and, when the walk visits exactly the sidebar's pages, an order other than the sidebar's.
- --about: the About page (ABOUT) and CITATION.cff. Every item of the page's "What it has" list (the `- ` lines under
  that heading, with their indented continuations) links to at least one page of docs/reference/, and each of its
  links there names an existing page (docs/reference/<name>.md, or the directory's index.md) and, with a #anchor, an
  id of that page as BUILT (docs/.vitepress/dist: run `npm run docs:build` first): the rule of
  scripts/check_docs_links.py, the id="..." attributes VitePress writes. CITATION.cff's `version` equals the latest
  tag of the repository (`git tag --sort=-creatordate`, a leading v dropped).
- --facts: the numbers and names the infographics print, docs/.vitepress/theme/infographics/facts.json (FACTS_JSON).
  Its derivable keys (DERIVED_KEYS) are derived from the source and must equal it: the releases (the two latest `v*`
  tags), the test programs, the programs each `tests-*` mode of the fobos builds (src/tests less its resolved
  `exclude`), the step calls' required arguments (the rank-5 specifics of selah_stepper.F90), the storage forms
  (FORM_* of selah_storage.F90; the stage state is q in every form but the one state_aliases_q() excludes), every
  scheme (the catalogue arrays; stages, order, SSP coefficient and registers from the library's own print,
  docs/examples/output/catalogue.txt, cross-checked with tableaux.txt, A5's table and registers_needed's cases; the
  splittings' flows and orders from tableaux.txt and catalogue.txt; Lie's from selah_additive_splitting.F90; the axis
  bounds from A5, the leapfrog's cross-checked with the Schemes page; the leapfrog's filter from leapfrog(), its
  orders from its module's table), the verification cases (the sidebar of config.mts, each page's ID, Group and
  heading; new when the page is not in the previous release's tree), the mutants (MUTANTS, the run C6 records, and
  how many apply to the previous release's code: `git show`) and the golden file (selah_test_golden's, its cases,
  values and kinds). A source that disagrees with another is a finding too. The other keys are records: the forms'
  labels and the family labels exist; the step-call count is the "all four step calls" of the Stepper page; each
  goldenMissing item is named on C4 and is no case of the golden file; the follow-up issue is named on C4 and C6;
  every code name of the ownership map is a public name of SELAH (a FUNDAL one: a `dev_*` name SELAH's sources use);
  and each run record (`runs`) has a mode of the fobos with the toolchain's compiler and the column's flags (a column
  with no record: no such mode), `of` equal to the programs that mode builds, and quotes found verbatim on their pages
  that hold its passed/of, its date, its job or CI run and every other number of its words. `--facts --write`
  regenerates the derivable keys and keeps the records.
  With --facts, the landing page and the README (LANDING_PAGES, check_landing): every number they state is checked,
  and a number no rule covers is a finding. Code, links, HTML attributes, comments and the authors' data are masked
  first; the rules: the prose counts (above), "N of M mutants ... before vX" or "... of vX" (the run of C6, the
  release; "before" only when every mutant is on the previous release's code, "of" only when some are not), "N tests
  and M expected failures", the golden file's values, every vX.Y.Z (the two releases), every GPU (a run record on it
  passed), "N compilers" (the toolchains), SSP(s,p) and LSRK(s,p) (a scheme with those stages and order), the
  scheme names, Blanes–Moan S6/S10, the forms' names (Williamson 2N), "N registers instead of s + 1 (M with an error estimate; P or Q for ...)" (every RK
  scheme), "SSP(s,p) in N registers", "half the residual evaluations of SSP(s,p) per unit time" (at the SSP
  limit, to 5 %), "rank 1 to 5" (the begin_stage specifics), "N layouts" (LAYOUT_*), the license names and files
  (fpm.toml, the root), and the Psalms' count (the About page's: the Hebrew text's count, not the repository's).
  README's scheme tables are checked cell by cell (name, stages, flows, steps, order, SSP coefficient, registers
  per form) against facts.json, and each citation against a work of the Sources page (SOURCES_PAGE). The sweep
  for uncovered numbers sees digits only; a spelled-out count is checked where a rule's pattern finds it.

- --pages: the page types every site of the family has (PAGE_TYPES: About, Installation, Quick start, Gallery,
  License, Reference, Changelog, Contributing; issue #7, gate G2), each at its site path: the page exists
  (docs/<path>.md or docs/<path>/index.md) and the `'/'` sidebar of config.mts links it (its `link:` entries, read
  from the source: the built site is not needed). Optional, as --redirects: it reads two files.
- --examples: the example programs (EXAMPLES_SRC, docs/examples/src). Every name of the `public ::` lists of
  src/lib/selah.F90, and every public type-bound procedure (procedure or generic binding, not `private`) of the types
  of EXAMPLE_TYPES (`stepper`, `additive_splitting`), is used by at least one program, or is exempted in
  EXAMPLES_EXEMPT with its reason. The programs are read with comments and character literals cut and continuation
  lines joined. An exported name counts where it appears as a whole word, in any case, not as a component
  (`bt%ssp_coefficient` is not a use of the free function `ssp_coefficient`), a literal's kind included (`1._R_P`
  uses R_P); a binding counts where it is called on
  a variable the file declares of that type (`type(stepper) :: st` ... `st%stage_time(k)`, an array element
  `sb(1)%...` included), the file's scoping units not told apart. An exemption that names nothing exported, or a name
  an example now uses, is a finding too. Optional, as --redirects: it reads sources only and runs in well under a
  second, so CI can run it on every push (scripts/ci/matrix.sh, the owner's line).

`--self-test` plants each kind of stale fact in a scratch copy of the files the checks read (a wrong count in a page,
a new storage form, a new test program, an unnamed export, a missing fpm entry, a GPU claim with no recorded run, a
dropped mutant; for figures a page saying yes with no image, one saying no with one, an embedded image with no dark
twin and one that does not exist (as correct, a page turned to yes with an existing figure, and a figure linked, not
embedded); a license file the License page does not list, a row with no SPDX id, an id fpm.toml does not name;
for install a mode missing from the page (with FoBiS and with the fobos parsed), a mode the fobos lacks, a stale help
text, a varset the fobos lacks and one the page lacks, and as correct statements a mode and a varset added to both;
for --redirects a redirected path that is still a page, a redirect to no page, a link to an old path,
absolute or relative; for --walk, on a small synthetic built site, a broken chain, a skipped page, a cycle and an
order other than the sidebar's; for --about, on built reference pages synthesised with VitePress's slug rule, an
item with no reference link, a link to no page, a link to no anchor and a CITATION.cff version that is not the
latest tag; for --facts a wrong count, a wrong bound, a wrong job and a wrong program count in facts.json, and a
source changed under a fact; as correct, a bound changed in the source and in facts.json alike; for the landing check
a number no rule covers, a GPU with no run, a wrong register count and a wrong citation in README's tables, a wrong
golden count, mutant count, release, rank, fraction and Psalms count, and as correct one statement per rule; for
--examples an exported name no example uses, one an example names in a comment and a string only, a stepper binding
no example calls, one called on an additive_splitting variable only, an exemption of a name no longer exported, and
as correct the name and the binding both used, the binding on an array element across a continuation line, and a kind
used only as a literal's suffix; for --pages a page type whose page is missing and one the sidebar does not link, and
as correct a page type's entry moved to another sidebar group) and
requires a new finding for each, and no new finding for the correct statements it also plants.

Extension point: a later check is a function `(root) -> list of findings` registered in OPTIONAL_CHECKS under its
option name; main() adds the option and runs it when given.

Usage: python3 scripts/check_docs.py [--root DIR] [--self-test] [--redirects] [--walk] [--about] [--facts [--write]]
       [--examples] [--pages]
       (exit status 1 on a finding)
"""

from __future__ import annotations

import argparse
import ast
import configparser
import fnmatch
import functools
import json
import posixpath
import re
import shutil
import subprocess
import sys
import tempfile
import unicodedata
from collections.abc import Callable
from pathlib import Path

LIB = 'src/lib'
TESTS = 'src/tests'
DEVICE_PAGE = 'docs/verification/contracts/device.md'
CASE_DIRS = ('docs/verification/accuracy', 'docs/verification/properties', 'docs/verification/contracts',
             'docs/verification/amos')
PUBLIC = 'docs/public'  # VitePress's public directory: an absolute image path /x.png is the file docs/public/x.png
EXPORT_DIRS = ('docs/guide', 'docs/reference', 'docs/start')
REDIRECTS = 'docs/.vitepress/theme/redirects.ts'
CONFIG = 'docs/.vitepress/config.mts'
DIST = 'docs/.vitepress/dist'
SITE_URL = 'https://szaghi.github.io/SELAH'  # README.md links to the published pages by full URL
WALK_START = '/guide/'
LICENSE_PAGE = 'docs/guide/license.md'
ABOUT = 'docs/guide/index.md'  # the About page: its "What it has" list links to the reference (--about)
ABOUT_LIST = 'What it has'
REFERENCE = '/reference/'
CITATION = 'CITATION.cff'
INSTALL_PAGE = 'docs/guide/installation.md'  # its FoBiS mode and varset tables (check install)
INSTALL_MODE_COLUMN = 'Mode'                 # the first header cell of the mode table
INSTALL_VARSET_COLUMN = 'Varset'             # the first header cell of the varset table
# the repository whose tags --about compares CITATION.cff's version with (None: the root; the self-test's scratch copy
# has no .git, so it points this at the source)
TAG_REPO: Path | None = None
# docs/ directories that hold no pages (or generated ones, whose sources are scanned instead)
NOT_PAGES = ('node_modules', 'dist', 'public', 'examples')
NOT_PAGES_RE = re.compile(r'(^|/)(' + '|'.join(NOT_PAGES) + r')(/|$)')
PROSE_PAGES = ('README.md', 'docs/index.md', 'docs/guide/index.md', 'docs/verification/unit-tests.md',
               'docs/verification/regression.md', 'docs/verification/index.md', 'docs/verification/contracts/index.md')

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
    (r'\b(?P<n>{N})\s+(?:explicit\s+)?Runge[\u2013-]Kutta\s+schemes\b', 'rk'),  # an en dash or a hyphen
    (r'\b(?P<n>{N})\s+diagonally\s+implicit\s+Runge[\u2013-]Kutta\s+schemes\b', 'dirk'),
    (r'\b(?P<n>{N})\s+IMEX\s+pairs\b', 'imex'),
    (r'\b(?P<n>{N})\s+fully\s+implicit\s+Runge[\u2013-]Kutta\s+schemes\b', 'firk'),
    (r'\b(?P<n>{N})\s+splittings\b', 'splittings'),
    (r'\b(?P<n>{N})\s+leapfrog\s+schemes\b', 'leapfrog'),
    (r'\b(?P<n>{N})\s+additive\s+(?:splitting\s+)?schemes\b', 'additive'),
    (r'\b(?P<n>{N})\s+storage\s+forms\b', 'forms'),
    (r'\b(?:{N}\s+of\s+)?(?P<n>{N})\s+mutants\b', 'mutants'),
    (r'\b(?P<n>{N})\s+deliberate\s+defects\b', 'mutants'),
    (r'\b(?P<n>{N})\s+values\s+pinned\b', 'golden'),
    (r'\b(?P<n>{N})\s+values,\s+written\s+once\b', 'golden'),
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


def golden_file(root: Path) -> Path | None:
    """The golden file selah_test_golden reads (its GOLDEN_R8), or None when it is not found."""
    gm = re.search(r"GOLDEN_R8\s*=\s*'([^']+)'", (root / GOLDEN_TEST).read_text())
    gpath = root / gm.group(1) if gm else None
    return gpath if gpath is not None and gpath.is_file() else None


def golden_lines(gpath: Path) -> list[str]:
    """The case lines of a golden file: its header comments and blank lines left out."""
    return [ln for ln in gpath.read_text().splitlines() if ln.strip() and not ln.startswith('#')]


def golden_values(lines: list[str]) -> int:
    """The values a golden file pins: every number of its case lines."""
    return sum(len(re.findall(r'[-+]?\d\.\d+E[-+]\d+', ln)) for ln in lines)


def facts(root: Path) -> dict[str, int]:
    """Every count the pages may state, computed from the source."""
    progs = test_programs(root)
    xfail = [p for p in progs if '_xfail_' in p]
    lib = root / LIB
    rk = array_size(lib / 'selah_schemes.F90', 'RK_SCHEMES') or 0
    dirk = array_size(lib / 'selah_schemes.F90', 'DIRK_SCHEMES') or 0
    imex = array_size(lib / 'selah_schemes.F90', 'IMEX_SCHEMES') or 0
    firk = array_size(lib / 'selah_schemes.F90', 'FIRK_SCHEMES') or 0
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
    gpath = golden_file(root)
    golden = golden_values(golden_lines(gpath)) if gpath else 0
    return {'programs': len(progs), 'regular': len(progs) - len(xfail), 'xfail': len(xfail), 'rk': rk,
            'dirk': dirk, 'imex': imex, 'firk': firk, 'splittings': split, 'leapfrog': leap, 'additive': additive,
            'forms': len(forms),
            'mutants': mutants, 'golden': golden}


FACT_SOURCE = {
    'programs': 'test programs in src/tests ({regular} regular, {xfail} xfail)',
    'rk': 'elements of RK_SCHEMES (selah_schemes.F90)',
    'dirk': 'elements of DIRK_SCHEMES (selah_schemes.F90)',
    'imex': 'elements of IMEX_SCHEMES (selah_schemes.F90)',
    'firk': 'elements of FIRK_SCHEMES (selah_schemes.F90)',
    'splittings': 'elements of SPLITTING_SCHEMES (selah_splittings.F90)',
    'leapfrog': 'elements of LEAPFROG_SCHEMES (selah_leapfrog.F90)',
    'additive': 'elements of ADDITIVE_SCHEMES (selah_additive_splitting.F90)',
    'forms': 'FORM_* parameters (selah_storage.F90)',
    'mutants': 'entries of MUTANTS (scripts/mutation_test.py)',
    'golden': 'values in the golden file of selah_test_golden.F90 (GOLDEN_R8)',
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
            if not re.search(r'\bGPU\b|\bdevice\b|\bA30\b|\bRTX\s*4070\b', row['Backends'], re.IGNORECASE):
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


# an embedded image: a Markdown image (its target up to a blank or the closing parenthesis) or an <img src="...">
IMAGE_EMBED = re.compile(r'!\[[^\]]*\]\(\s*<?([^)\s>]+)|<img\b[^>]*?\bsrc="([^"]+)"')


def check_figures(root: Path) -> list[str]:
    out = []
    for d in CASE_DIRS:
        for page in sorted((root / d).glob('*.md')):
            if page.name == 'index.md':
                continue
            rel = page.relative_to(root)
            row = header_row(page)
            if row is None or 'Figure' not in row:
                out.append(f'figures: {rel}: the header table has no Figure column')
                continue
            says_yes = row['Figure'].strip().lower().startswith('yes')
            images = [a or b for a, b in IMAGE_EMBED.findall(page.read_text())]
            if says_yes and not images:
                out.append(f'figures: {rel}: the header says Figure = "{row["Figure"]}" but the page embeds no image')
            elif images and not says_yes:
                out.append(f'figures: {rel}: the header says Figure = "{row["Figure"]}" but the page embeds '
                           f'{", ".join(images)}')
            for img in images:
                path = (root / PUBLIC / img.lstrip('/')) if img.startswith('/') else (page.parent / img)
                dark = path.with_name(f'{path.stem}-dark{path.suffix}')
                if not path.is_file():
                    out.append(f'figures: {rel}: the embedded image {img} does not exist')
                elif not dark.is_file():
                    out.append(f'figures: {rel}: the embedded image {img} has no dark twin {dark.name}')
    return out


def site_path(target: str) -> str:
    """A link target as a site path: no query, anchor, .md/.html suffix or trailing /index; '/' only for the root."""
    p = re.split(r'[?#]', target, maxsplit=1)[0]
    p = re.sub(r'\.(md|html)$', '', p)
    p = re.sub(r'(^|/)index$', r'\1', p)
    return p.rstrip('/') or '/'


def is_page(root: Path, path: str) -> bool:
    rel = site_path(path).strip('/')
    if not rel:
        return (root / 'docs/index.md').is_file()
    return (root / 'docs' / f'{rel}.md').is_file() or (root / 'docs' / rel / 'index.md').is_file()


def page_redirects(root: Path) -> dict[str, str]:
    """pageRedirects of redirects.ts: the quoted key -> value pairs of its object literal."""
    text = (root / REDIRECTS).read_text()
    body = text[text.index('pageRedirects'):]
    return dict(re.findall(r"""['"](/[^'"]*)['"]\s*:\s*['"]([^'"]+)['"]""", body))


LINK_PATTERNS = (r'\]\(\s*<?([^)\s>]+)', r'href="([^"]+)"', r"""\blink:\s*['"]?([^'"\s,}]+)""")


def internal_links(root: Path) -> list[tuple[str, int, str]]:
    """(file, line, site path) of every internal link of the pages, config.mts and README.md."""
    files = [p for p in sorted((root / 'docs').rglob('*.md')) if not NOT_PAGES_RE.search(str(p.relative_to(root)))]
    files += [root / CONFIG, root / 'README.md']
    out = []
    for f in files:
        if not f.is_file():
            continue
        rel = f.relative_to(root)
        page_dir = '/' + '/'.join(rel.parts[1:-1]) if rel.parts[0] == 'docs' else None  # docs/guide/x.md: /guide
        text = f.read_text()
        for pattern in LINK_PATTERNS:
            for m in re.finditer(pattern, text):
                target = m.group(1)
                if target.startswith(SITE_URL):
                    target = target[len(SITE_URL):] or '/'
                elif re.match(r'[a-z]+:', target) or target.startswith('#'):
                    continue  # another site, mailto:, an anchor of the same page
                elif not target.startswith('/'):
                    if page_dir is None or f.suffix != '.md':
                        continue  # README.md: a relative link is a file of the repository
                    target = posixpath.normpath(posixpath.join(page_dir, target))
                target = re.sub(r'^/SELAH(?=/)', '', target)
                out.append((str(rel), text.count('\n', 0, m.start()) + 1, site_path(target)))
    return out



def check_redirects(root: Path) -> list[str]:
    redirects = page_redirects(root)
    out = []
    for old, new in redirects.items():
        if is_page(root, old):
            out.append(f'redirects: {REDIRECTS}: {old} is redirected but is still a page: the page shadows the move')
        if site_path(new) != '/api' and not is_page(root, new):
            out.append(f'redirects: {REDIRECTS}: {old} -> {new}, which is not a page')
    old_paths = {site_path(k): v for k, v in redirects.items()}
    out += [f'redirects: {f}:{line}: links to {path}, a moved page (now {old_paths[path]})'
            for f, line, path in internal_links(root) if path in old_paths]
    return out


def built_page(dist: Path, href: str, base: str) -> Path:
    """The file of the built site that serves href (/SELAH/guide/ -> guide/index.html)."""
    rel = href.split('#')[0][len(base):] if href.startswith(base) else href.split('#')[0].lstrip('/')
    return dist / (rel + 'index.html' if rel == '' or rel.endswith('/') else rel)


def check_walk(root: Path) -> list[str]:
    dist = root / DIST
    m = re.search(r"""\bbase:\s*['"]([^'"]+)['"]""", (root / CONFIG).read_text())
    base = m.group(1) if m else '/'
    start = built_page(dist, base + WALK_START.lstrip('/'), base)
    if not start.is_file():
        return [f'walk: no built page {start.relative_to(root)}: run `npm run docs:build` in docs/ first']
    aside = re.search(r'<aside class="VPSidebar.*?</aside>', start.read_text(), re.S)
    sidebar = [site_path(h[len(base) - 1:]) for h in re.findall(r'href="([^"]+)"', aside.group(0) if aside else '')
               if h.startswith(base)]
    out = [f'walk: {p} is listed {sidebar.count(p)} times in the sidebar' for p in sorted(set(sidebar))
           if sidebar.count(p) > 1]
    if not sidebar:
        return [f'walk: {start.relative_to(root)} has no sidebar']
    if sidebar[0] != site_path(WALK_START):
        out.append(f'walk: the sidebar starts at {sidebar[0]}, not at {WALK_START}')
    visited: list[str] = []
    href: str | None = base + WALK_START.lstrip('/')
    while href is not None:
        path = site_path(href[len(base) - 1:])
        if path in visited:
            out.append(f'walk: {path} is visited twice (the Next link of {visited[-1]} leads back to it)')
            break
        visited.append(path)
        page = built_page(dist, href, base)
        if not page.is_file():
            out.append(f'walk: the Next link of {visited[-2] if len(visited) > 1 else "?"} leads to {path}, '
                       f'which is not built')
            break
        nxt = re.search(r'<a\s[^>]*class="[^"]*\bpager-link next\b[^"]*"[^>]*\bhref="([^"]+)"', page.read_text())
        href = nxt.group(1) if nxt else None
    out += [f'walk: {p} is in the sidebar but the Next links never reach it' for p in sidebar if p not in visited]
    out += [f'walk: {p} is reached by the Next links but is not in the sidebar' for p in visited if p not in sidebar]
    # a built page outside the sidebar (the home page, the API's own sidebar and the 404 page aside) is never walked
    built = {site_path('/' + f.relative_to(dist).as_posix()) for f in dist.rglob('*.html')}
    out += [f'walk: {p} is a built page in no sidebar: the walk never reaches it' for p in sorted(built)
            if p not in sidebar and p not in ('/', '/404') and not p.startswith('/api')]
    if not out and visited != sidebar:
        i = next(i for i, (v, s) in enumerate(zip(visited, sidebar, strict=True)) if v != s)
        out.append(f'walk: the Next links leave the sidebar order at step {i + 1}: {visited[i]}, the sidebar has {sidebar[i]}')
    if not out:
        print(f'walk: {len(visited)} pages from {WALK_START} to {visited[-1]}, the {len(sidebar)} of the sidebar')
    return out


def about_items(text: str) -> list[tuple[int, str]]:
    """(line, text) of each item of the About page's "What it has" list, continuation lines joined."""
    m = re.search(rf'(?m)^##\s+{re.escape(ABOUT_LIST)}[ \t]*$', text)
    if not m:
        return []
    first = text.count('\n', 0, m.end()) + 2
    items: list[list] = []  # [line, text]
    for i, line in enumerate(text[m.end() + 1:].splitlines()):
        if re.match(r'#{1,6}\s', line):
            break
        if line.startswith('- '):
            items.append([first + i, line[2:].strip()])
        elif items and line.startswith(' ') and line.strip():
            items[-1][1] += ' ' + line.strip()
        elif line.strip() and items:
            break  # a paragraph after the list ends it
    return [(n, s) for n, s in items]


def built_ids(root: Path, path: str) -> set[str] | None:
    """The id="..." attributes of the built page of a site path, as scripts/check_docs_links.py reads them."""
    rel = site_path(path).strip('/')
    for f in (root / DIST / f'{rel}.html', root / DIST / rel / 'index.html'):
        if f.is_file():
            return set(re.findall(r'id="([^"]+)"', f.read_text(errors='ignore')))
    return None


def latest_tag(repo: Path) -> str | None:
    r = subprocess.run(['git', '-C', str(repo), 'tag', '--sort=-creatordate'], capture_output=True, text=True,
                       check=False)
    tags = r.stdout.split() if r.returncode == 0 else []
    return tags[0] if tags else None


def check_about(root: Path) -> list[str]:
    out = []
    page = root / ABOUT
    items = about_items(page.read_text()) if page.is_file() else []
    if not items:
        out.append(f'about: {ABOUT} has no "{ABOUT_LIST}" list')
    page_dir = '/' + '/'.join(Path(ABOUT).parts[1:-1])  # docs/guide/index.md: /guide
    for line, item in items:
        quote = item[:60] + ('...' if len(item) > 60 else '')
        refs = []
        for m in re.finditer(LINK_PATTERNS[0], item):
            target = m.group(1)
            if re.match(r'[a-z]+:', target) or target.startswith('#'):
                continue
            if not target.startswith('/'):  # relative to the page: resolve the path, keep the anchor
                path, sep, anchor = target.partition('#')
                target = posixpath.normpath(posixpath.join(page_dir, path)) + sep + anchor
            if (site_path(target) + '/').startswith(REFERENCE):
                refs.append(target)
        if not refs:
            out.append(f'about: {ABOUT}:{line}: "{quote}" links to no page of {REFERENCE}')
        for target in refs:
            path, _, anchor = target.partition('#')
            if not is_page(root, path):
                out.append(f'about: {ABOUT}:{line}: {target} is not a page (no docs{site_path(path)}.md)')
                continue
            if not anchor:
                continue
            ids = built_ids(root, path)
            if ids is None:
                out.append(f'about: {ABOUT}:{line}: {target}: no built page under {DIST}: run `npm run docs:build` '
                           f'in docs/ first')
            elif anchor not in ids:
                out.append(f'about: {ABOUT}:{line}: {target}: no anchor #{anchor} on the built {site_path(path)}')
    cff = root / CITATION
    m = re.search(r"""(?m)^version:\s*['"]?([^'"\s#]+)""", cff.read_text()) if cff.is_file() else None
    tag = latest_tag(TAG_REPO or root)
    if m is None:
        out.append(f'about: {CITATION} has no version')
    elif tag is None:
        out.append(f'about: no git tag in {TAG_REPO or root} to compare {CITATION} version {m.group(1)} with')
    elif m.group(1).removeprefix('v') != tag.removeprefix('v'):
        out.append(f'about: {CITATION} version {m.group(1)} is not the latest tag, {tag}')
    # the About page's BibTeX entry: its version and month are CITATION.cff's (the release hook writes all three)
    about = page.read_text() if page.is_file() else ''
    bv = re.search(r'(?m)^\s*version\s*=\s*\{([^}]*)\}', about)
    bm = re.search(r'(?m)^\s*month\s*=\s*\{([^}]*)\}', about)
    d = re.search(r"""(?m)^date-released:\s*['"]?(\d{4})-(\d{2})""", cff.read_text()) if cff.is_file() else None
    if m is not None and bv is not None and bv.group(1) != m.group(1).removeprefix('v'):
        out.append(f'about: {ABOUT}: the BibTeX version {bv.group(1)} is not {CITATION}\'s {m.group(1)}')
    if d is not None and bm is not None and int(bm.group(1)) != int(d.group(2)):
        out.append(f'about: {ABOUT}: the BibTeX month {bm.group(1)} is not {CITATION}\'s date-released month')
    return out


def check_license(root: Path) -> list[str]:
    files = sorted(p.name for p in root.glob('LICENSE.*.md'))
    page = root / LICENSE_PAGE
    if not page.is_file():
        return [f'license: no page {LICENSE_PAGE} for {", ".join(files)}']
    rows, header = [], None  # (cells, the index of the SPDX column of the row's table)
    for line in page.read_text().splitlines():
        if not line.lstrip().startswith('|'):
            header = None
            continue
        cells = [c.strip() for c in line.strip().strip('|').split('|')]
        if header is None:
            header = next((i for i, c in enumerate(cells) if c.upper() == 'SPDX'), -1)
        elif not re.fullmatch(r'[\s:|-]+', line):
            rows.append((cells, header))
    out, listed = [], {}
    for name in files:
        row = next(((c, h) for c, h in rows if re.search(rf'(?<![\w.]){re.escape(name)}(?![\w.])', ' | '.join(c))),
                   None)
        if row is None:
            out.append(f'license: {name} is not listed in a table row of {LICENSE_PAGE}')
            continue
        cells, col = row
        spdx = cells[col].strip('` ') if 0 <= col < len(cells) else ''
        if not re.fullmatch(r'[A-Za-z0-9.+-]+', spdx):
            out.append(f'license: the row of {name} in {LICENSE_PAGE} gives no SPDX id in an SPDX column')
        else:
            listed[name] = spdx
    m = re.search(r'(?m)^\s*license\s*=\s*"([^"]+)"', (root / 'fpm.toml').read_text())
    if m is None:
        return [*out, 'license: fpm.toml has no license']
    expected = {s.strip() for s in re.split(r'\s+OR\s+', m.group(1)) if s.strip()}
    out += [f'license: {LICENSE_PAGE} gives {name} the id {s}, not in fpm.toml\'s license "{m.group(1)}"'
            for name, s in listed.items() if s not in expected]
    out += [f'license: fpm.toml\'s license names {s}, which no LICENSE.*.md row of {LICENSE_PAGE} gives'
            for s in sorted(expected - set(listed.values()))]
    return out


def fobos_modes_parsed(text: str) -> dict[str, str]:
    """The modes of a fobos, without FoBiS: the names of its [modes] `modes` list, each with the `help` of its
    section ('' when it has none), in the list's order."""
    cfg = configparser.ConfigParser(interpolation=None, strict=False)
    cfg.read_string(text)
    names = cfg.get('modes', 'modes', fallback='').split()
    return {n: ' '.join(cfg.get(n, 'help', fallback='').split()) for n in names}


@functools.lru_cache(maxsize=8)
def fobos_modes_fobis(text: str) -> dict[str, str] | None:
    """The modes of a fobos as `fobis build --lmodes` lists them (name -> help), or None when FoBiS is unavailable
    or fails. Cached by the fobos's text: the self-test's copies share one run."""
    fobis = shutil.which('fobis')
    if fobis is None:
        return None
    with tempfile.TemporaryDirectory() as d:
        (Path(d) / 'fobos').write_text(text)
        try:
            r = subprocess.run([fobis, 'build', '--lmodes'], cwd=d, capture_output=True, text=True, check=False,
                               timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            return None
    if r.returncode != 0:
        return None
    plain = re.sub(r'\x1b\[[0-9;]*m', '', r.stdout)
    return {m.group(1): ' '.join(m.group(2).split()) for m in re.finditer(r'(?m)^\s*- "([^"]+)"[ \t]*(.*)$', plain)}


def page_table(text: str, first: str) -> list[list[str]] | None:
    """The data rows (cells) of the first table of a page whose header's first cell is `first`."""
    lines = text.splitlines()
    for i, line in enumerate(lines[:-1]):
        cells = [c.strip() for c in line.strip().strip('|').split('|')]
        if line.lstrip().startswith('|') and cells[0] == first and re.match(r'\s*\|[\s:|-]+\|\s*$', lines[i + 1]):
            rows = []
            for row in lines[i + 2:]:
                if not row.lstrip().startswith('|'):
                    break
                rows.append([c.strip() for c in row.strip().strip('|').split('|')])
            return rows
    return None


def check_install(root: Path, use_fobis: bool = True) -> list[str]:
    fobos = root / 'fobos'
    page = root / INSTALL_PAGE
    if not fobos.is_file() or not page.is_file():
        return [f'install: no {"fobos" if not fobos.is_file() else INSTALL_PAGE}']
    text = fobos.read_text()
    modes = fobos_modes_fobis(text) if use_fobis else None
    source = '`fobis build --lmodes`'
    if modes is None:
        modes, source = fobos_modes_parsed(text), "fobos's [modes] list (FoBiS unavailable)"
    varsets = re.findall(r'(?m)^\[varset:([^\]]+)\]', text)
    page_text = page.read_text()
    out = []
    mode_rows = page_table(page_text, INSTALL_MODE_COLUMN)
    if mode_rows is None:
        out.append(f'install: {INSTALL_PAGE} has no table with a "{INSTALL_MODE_COLUMN}" column')
        mode_rows = []
    listed = {}
    for cells in mode_rows:
        name = cells[0].strip('` ')
        listed[name] = ' '.join(cells[1].replace('`', '').split()) if len(cells) > 1 else ''
    out += [f'install: mode `{m}` of {source} is not in the mode table of {INSTALL_PAGE}' for m in modes
            if m not in listed]
    out += [f'install: the mode table of {INSTALL_PAGE} lists `{m}`, which {source} does not' for m in listed
            if m not in modes]
    out += [f'install: the help of `{m}` in {INSTALL_PAGE} is "{listed[m]}", {source} says "{h}"'
            for m, h in modes.items() if m in listed and listed[m] != h]
    varset_rows = page_table(page_text, INSTALL_VARSET_COLUMN)
    if varset_rows is None:
        out.append(f'install: {INSTALL_PAGE} has no table with a "{INSTALL_VARSET_COLUMN}" column')
        varset_rows = []
    shown = [cells[0].strip('` ') for cells in varset_rows]
    out += [f'install: varset `{v}` of fobos is not in the varset table of {INSTALL_PAGE}' for v in varsets
            if v not in shown]
    out += [f'install: the varset table of {INSTALL_PAGE} lists `{v}`, which fobos does not define' for v in shown
            if v not in varsets]
    return out


# ── --facts: the numbers and names the infographics print (docs/.vitepress/theme/infographics/facts.json) ──────────

FACTS_JSON = 'docs/.vitepress/theme/infographics/facts.json'
EXAMPLES_OUT = 'docs/examples/output'
CATALOGUE_SRC = 'docs/examples/src/catalogue.F90'
STABILITY_TABLE = 'docs/verification/_tables/stability.md'  # A5's table, generated from selah_vv_stability's data
STABILITY_PAGE = 'docs/verification/accuracy/stability.md'  # A5: the leapfrog's bounds
SCHEMES_PAGE = 'docs/reference/schemes.md'
STEPPER_PAGE = 'docs/reference/stepper.md'
MUTATION_PAGE = 'docs/verification/contracts/mutation.md'
GOLDEN_PAGE = 'docs/verification/contracts/golden.md'
GOLDEN_TEST = 'src/tests/selah_test_golden.F90'
# a case of the sidebar: { text: 'A1 Order conditions', link: '/verification/accuracy/order-conditions' }
SIDEBAR_CASE = re.compile(r"""\{\s*text:\s*'((?:AM|[ACP])\d+)\s+([^']+?)'\s*,\s*link:\s*'([^']+)'\s*\}""")
# the keys of facts.json that --write regenerates; the others are records (runs, the fixed names and labels), checked
DERIVED_KEYS = ('release', 'previousRelease', 'programs', 'modes', 'stepCalls', 'forms', 'schemes', 'cases',
                'mutants', 'golden')


def _collapse(text: str) -> str:
    return ' '.join(text.split())


def _git(repo: Path, *args: str) -> str | None:
    try:
        r = subprocess.run(['git', '-C', str(repo), *args], capture_output=True, text=True, check=False, timeout=60)
    except (OSError, subprocess.TimeoutExpired):
        return None
    return r.stdout if r.returncode == 0 else None


def _releases(repo: Path) -> list[str]:
    """The release tags, newest first (by version, not by date)."""
    out = _git(repo, 'tag', '--list', 'v*', '--sort=-v:refname')
    return out.split() if out else []


def md_tables(text: str, prefix: str = '') -> list[tuple[list[str], list[list[str]]]]:
    """Every Markdown table of a text as (header cells, data rows); `prefix` is stripped from each line first (a
    Fortran doc comment's '!<')."""
    lines = [ln.strip()[len(prefix):] if prefix and ln.strip().startswith(prefix) else ln for ln in text.splitlines()]
    out, i = [], 0
    while i < len(lines) - 1:
        if lines[i].lstrip().startswith('|') and re.match(r'\s*\|[\s:|-]+\|\s*$', lines[i + 1]):
            head = [c.strip() for c in lines[i].strip().strip('|').split('|')]
            rows, i = [], i + 2
            while i < len(lines) and lines[i].lstrip().startswith('|'):
                rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')])
                i += 1
            out.append((head, rows))
        else:
            i += 1
    return out


def _column(head: list[str], start: str) -> int | None:
    return next((i for i, h in enumerate(head) if h.strip('`$ ').lower().startswith(start.lower())), None)


def _num(cell: str) -> float | None:
    m = re.search(r'[-−]?\d+(?:\.\d+)?', cell)
    return float(m.group(0).replace('−', '-')) if m else None


def array_elements(path: Path, name: str) -> list[str]:
    """The elements of the array constructor of the parameter `name` (the constants' names, as written)."""
    for s in fortran_statements(path):
        m = re.search(rf'::\s*{name}\s*\([^)]*\)\s*=\s*\[(?:[^\]]*::)?([^\]]*)\]', s, re.IGNORECASE)
        if m:
            return [e.strip() for e in m.group(1).split(',') if e.strip()]
    return []


def string_constants(root: Path) -> dict[str, str]:
    """character(*) parameters of src/lib: NAME -> value."""
    out = {}
    for p in sorted((root / LIB).glob('*.F90')):
        for s in fortran_statements(p):
            m = re.match(r"(?i)character\(\*\),\s*parameter\s*::\s*(\w+)\s*=\s*'([^']*)'", s)
            if m:
                out[m.group(1).upper()] = m.group(2)
    return out


def _fobos(root: Path) -> configparser.ConfigParser:
    cfg = configparser.ConfigParser(interpolation=None, strict=False)
    cfg.read_string((root / 'fobos').read_text())
    return cfg


def fobos_option(cfg: configparser.ConfigParser, section: str, key: str, depth: int = 0) -> str | None:
    """A mode's option as FoBiS resolves it: the section's own, else its templates', left wins."""
    if depth > 16 or not cfg.has_section(section):
        return None
    if cfg.has_option(section, key):
        return cfg.get(section, key)
    for t in cfg.get(section, 'template', fallback='').split():
        v = fobos_option(cfg, t, key, depth + 1)
        if v is not None:
            return v
    return None


def mode_programs(root: Path, cfg: configparser.ConfigParser, mode: str) -> int:
    """The test programs a mode builds: those of src/tests less its `exclude` list."""
    if 'src/tests' not in (fobos_option(cfg, mode, 'src') or ''):
        return 0
    excluded = {Path(e).stem for e in (fobos_option(cfg, mode, 'exclude') or '').split()}
    return len([p for p in test_programs(root) if p not in excluded])


def mode_flags(cfg: configparser.ConfigParser, mode: str) -> str:
    return ' '.join(v for v in (fobos_option(cfg, mode, 'preproc'), fobos_option(cfg, mode, 'cflags')) if v)


def _required_args(stmts: list[str], name: str) -> list[str] | None:
    """The non-optional dummies (less self) of the rank-5 specific of a stepper generic."""
    for i, s in enumerate(stmts):
        m = re.match(rf'(?i)(?:(?:recursive|pure|impure|elemental|module)\s+)*subroutine\s+{name}_r5\s*\(([^)]*)\)', s)
        if not m:
            continue
        args = [a.strip() for a in m.group(1).split(',')][1:]
        optional = set()
        for d in stmts[i + 1:]:
            if re.match(r'(?i)end\s*subroutine', d):
                break
            dm = re.match(r'([^:]*)::(.*)', d)
            if dm and 'optional' in dm.group(1).lower():
                names = dm.group(2)
                while re.search(r'\([^()]*\)', names):
                    names = re.sub(r'\([^()]*\)', '', names)
                optional |= {n.split('=')[0].strip().lower() for n in names.split(',')}
        return [a for a in args if a.lower() not in optional]
    return None


def _example_lines(root: Path, name: str) -> list[str]:
    path = root / EXAMPLES_OUT / name
    return path.read_text().splitlines() if path.is_file() else []



def _analysis_facts(root: Path) -> dict:
    """From notes/analysis-check.txt (#14): per explicit scheme its principal error A^(p+1), and its internal
    amplification per storage form, keyed as the registers of facts.json (butcher, shu-osher-2r, williamson-2n)."""
    path = root / 'notes/analysis-check.txt'
    out: dict = {'error': {}, 'internal': {}, 'downwind': {}}
    if not path.is_file():
        return out
    text = path.read_text()
    if '# SSP coefficient with a downwind residual' in text:  # #16 1.3: C with F~ on the negative stages
        for ln in text.split('# SSP coefficient with a downwind residual')[1].split('\n\n')[0].splitlines()[2:]:
            t = ln.split()
            if len(t) >= 3:
                out['downwind'][t[0]] = round(float(t[2]), 4)
    if '# Error constants' in text:
        for ln in text.split('# Error constants')[1].split('\n\n')[0].splitlines()[2:]:
            t = ln.split()
            if len(t) >= 5 and t[1] == 'explicit':
                out['error'][t[0]] = float(t[4])
    if '# Internal amplification' in text:
        key = {'butcher': 'butcher', 'shu-osher': 'shu-osher-2r', 'williamson-2n': 'williamson-2n'}
        for ln in text.split('# Internal amplification')[1].split('\n\n')[0].splitlines()[2:]:
            t = ln.split()
            if len(t) >= 3 and t[1] in key:
                out['internal'].setdefault(t[0], {})[key[t[1]]] = round(float(t[2]), 4)
    return out


def derive_facts(root: Path, hand: dict) -> tuple[dict, list[str]]:
    """The derivable facts of facts.json, from the source; and the findings of the sources that disagree with each
    other. `hand` (the current facts.json) supplies the names derivation needs: the step calls' names, the forms'
    labels."""
    out: list[str] = []
    lib = root / LIB
    repo = TAG_REPO or root
    d: dict = {}
    tags = _releases(repo)
    d['release'] = tags[0] if tags else None
    d['previousRelease'] = tags[1] if len(tags) > 1 else None
    if d['release'] is None:
        out.append(f'facts: no release tag in {repo} (git tag v*)')
    f = facts(root)
    d['programs'] = {'total': f['programs'], 'regular': f['regular'], 'xfail': f['xfail']}
    cfg = _fobos(root)
    names = cfg.get('modes', 'modes', fallback='').split()
    d['modes'] = {m: mode_programs(root, cfg, m) for m in names if m.startswith('tests-')}

    # the step calls: their required arguments, from the rank-5 specifics of the stepper's generics
    stmts = fortran_statements(lib / 'selah_stepper.F90')
    generics = {g.lower() for s in stmts for g in re.findall(r'(?i)^generic\s*::\s*(\w+)\s*=>', s)}
    d['stepCalls'] = []
    for c in hand.get('stepCalls', []):
        args = _required_args(stmts, c['name'])
        if c['name'].lower() not in generics or args is None:
            out.append(f'facts: step call {c["name"]} is not a generic of type(stepper) with a rank-5 specific')
            args = c.get('args', [])
        d['stepCalls'].append({'name': c['name'], 'args': args})

    # the storage forms, in the order selah_storage.F90 defines them; the stage state is q in every form but the one
    # state_aliases_q() excludes
    consts = string_constants(root)
    storage = fortran_statements(lib / 'selah_storage.F90')
    forms = [m.group(1).upper() for s in storage for m in [re.match(r'(?i)character\(\*\),\s*parameter\s*::\s*'
                                                                      r'(FORM_\w+)', s)] if m]
    alias = next(({x.upper() for x in re.findall(r'(?i)self%form\s*/=\s*(FORM_\w+)', s)}
                  for s in fortran_statements(lib / 'selah_stepper.F90')
                  if re.match(r'(?i)yes\s*=\s*self%form\s*/=\s*FORM_\w+(\s*\.and\.\s*self%form\s*/=\s*FORM_\w+)*$', s)),
                 None)
    if alias is None:
        out.append('facts: state_aliases_q() is not `yes = self%form /= FORM_X [.and. self%form /= FORM_Y ...]` '
                   '(selah_stepper.F90): stateIsQ cannot be derived')
        alias = set()
    labels = {x['constant']: x for x in hand.get('forms', [])}
    d['forms'] = [{'constant': c, 'value': consts.get(c, ''), 'label': labels.get(c, {}).get('label', c),
                   'short': labels.get(c, {}).get('short', c), 'stateIsQ': c not in alias} for c in forms]

    # registers_needed: per form, the count and the schemes (case blocks of selah_storage.F90)
    def scheme_names(expr: str) -> list[str]:
        arr = re.search(r'\[(?:[^\]]*::)?([^\]]*)\]', expr)
        if arr:
            return [consts.get(e.strip().upper(), e.strip()) for e in arr.group(1).split(',')]
        m = re.search(r'name\s*==\s*(\w+)', expr)
        if not m:
            return []
        n = m.group(1).upper()
        if n in consts:
            return [consts[n]]
        for p in sorted(lib.glob('*.F90')):  # an array parameter of the catalogue
            els = array_elements(p, n)
            if els:
                return [consts.get(e.upper(), e) for e in els]
        return []
    reg_rules: dict[str, list[tuple[str, list[str]]]] = {}  # form value -> [(count expression, schemes)], in order
    current = None
    for s in storage:
        m = re.match(r'(?i)case\s*\((FORM_\w+)\)', s)
        if m:
            current = consts.get(m.group(1).upper())
            continue
        if current:
            m = re.match(r'(?i)if\s*\((.*)\)\s*n\s*=\s*([^!]+)', s)
            if m:  # the Butcher form's count is every RK scheme's (bt%stages + 1); a later rule overrides an earlier
                expr = m.group(2).strip()
                reg_rules.setdefault(current, []).append(
                    (expr, ['*'] if 'bt%stages' in expr.lower() else scheme_names(m.group(1))))

    def registers(name: str, stages: int | None) -> dict[str, int]:
        regs = {}
        for form, rules in reg_rules.items():
            for expr, schemes in rules:
                if '*' in schemes and stages:
                    if re.fullmatch(r'(?i)bt%stages\s*\+\s*1_I4P', expr):
                        regs[form] = stages + 1
                elif name in schemes:
                    m = re.fullmatch(r'(\d+)_I4P', expr)
                    if m:
                        regs[form] = int(m.group(1))
        return regs

    # the Runge-Kutta schemes: catalogue.txt (the library's own print), cross-checked with tableaux.txt and A5's table
    rk = [consts.get(e.upper(), e) for e in array_elements(lib / 'selah_schemes.F90', 'RK_SCHEMES')]
    rk_const = dict(zip(rk, array_elements(lib / 'selah_schemes.F90', 'RK_SCHEMES'), strict=False))
    cat_src = (root / CATALOGUE_SRC).read_text() if (root / CATALOGUE_SRC).is_file() else ''
    cat_rk = re.search(r'!region rk\n(.*?)!endregion rk', cat_src, re.S)  # the RK table's columns (not the DIRKs')
    cat_forms = re.findall(r'registers_needed\([^,]+,\s*(FORM_\w+)\)', cat_rk.group(1) if cat_rk else cat_src)
    catalogue: dict[str, dict] = {}
    split_cat: dict[str, tuple[int, int]] = {}
    for ln in _example_lines(root, 'catalogue.txt'):
        t = ln.split()
        if len(t) == 4 + len(cat_forms) and t[0] in rk:
            catalogue[t[0]] = {'stages': int(t[1]), 'order': int(t[2]), 'ssp': float(t[3]),
                               'registers': {consts.get(fm, fm): int(v) for fm, v in zip(cat_forms, t[4:],
                                                                                       strict=True) if int(v) > 0}}
        elif len(t) >= 3 and re.fullmatch(r'\d+', t[1]) and re.fullmatch(r'\d+', t[2]):
            split_cat[t[0]] = (int(t[1]), int(t[2]))
    tableaux = {m.group(1): (int(m.group(2)), m.group(3), int(m.group(4))) for ln in _example_lines(root, 'tableaux.txt')
                for m in [re.match(r'^(\S+): (\d+) (stages|flows), order (\d+)', ln)] if m}
    # an embedded pair's tableau ends its header with the order of its second weights (b_hat)
    embedded = {m.group(1): int(m.group(2)) for ln in _example_lines(root, 'tableaux.txt')
                for m in [re.match(r'^(\S+): \d+ stages, order \d+ .*b_hat of order (\d+)\)', ln)] if m}
    stab: dict[str, dict] = {}
    path = root / STABILITY_TABLE
    for head, rows in md_tables(path.read_text() if path.is_file() else ''):
        cs, ci, cr, cc = (_column(head, k) for k in ('Scheme', 'Imaginary', 'Real-axis', 'SSP'))
        if None in (cs, ci, cr, cc):
            continue
        for r in rows:
            stab[r[cs].strip('`')] = {'stages': _num(r[_column(head, 'Stages')]), 'order': _num(r[_column(head, 'Order')]),
                                     'imag': abs(_num(r[ci])), 'real': abs(_num(r[cr])),
                                     'ssp': _num(r[cc]) if _num(r[cc]) is not None else 0.0}
    schemes = []
    analysis = _analysis_facts(root)
    for name in rk:
        c, t, s = catalogue.get(name), tableaux.get(name), stab.get(name)
        if c is None:
            out.append(f'facts: {name} (RK_SCHEMES) is not in {EXAMPLES_OUT}/catalogue.txt')
            continue
        if t is None or (t[0], t[2]) != (c['stages'], c['order']):
            out.append(f'facts: {name}: tableaux.txt says {t}, catalogue.txt {c["stages"]} stages, order {c["order"]}')
        if s is None:
            out.append(f'facts: {name} has no row in {STABILITY_TABLE}')
            s = {'imag': None, 'real': None}
        # A5's C is the Butcher arrays' radius (notes/analysis-check.txt, #14 1.1), catalogue.txt's the stored form's
        # ratio, a lower bound: equal when the library stores an SSP form, never smaller (heun-2: 1 against 0)
        elif (s['stages'], s['order']) != (c['stages'], c['order']) or s['ssp'] < c['ssp'] - 5e-5 or \
                (c['ssp'] > 0 and abs(s['ssp'] - c['ssp']) > 5e-5):
            out.append(f'facts: {name}: {STABILITY_TABLE} has {s["stages"]:g} stages, order {s["order"]:g}, C '
                       f'{s["ssp"]}; catalogue.txt {c["stages"]}, {c["order"]}, {c["ssp"]}')
        regs = registers(name, c['stages'])
        if regs != c['registers']:
            out.append(f'facts: {name}: registers_needed of selah_storage.F90 gives {regs}, catalogue.txt prints '
                       f'{c["registers"]}')
        # C: A5's, the Butcher arrays' radius (#14 1.1), not the stored form's lower bound; the error constant and
        # the internal amplification per form from notes/analysis-check.txt (#14 1.2, 1.3)
        entry = {'name': name, 'constant': rk_const.get(name), 'family': 'rk', 'stages': c['stages'],
                 'evaluations': c['stages'], 'order': c['order'], 'ssp': s['ssp'], 'imag': s['imag'],
                 'real': s['real'], 'registers': c['registers'], 'embedded': embedded.get(name, 0)}
        if name in analysis['error']:
            entry['errorConstant'] = analysis['error'][name]
        if name in analysis['internal']:
            entry['internal'] = analysis['internal'][name]
        if name in analysis['downwind']:
            entry['sspDownwind'] = analysis['downwind'][name]
        schemes.append(entry)

    # the splittings: tableaux.txt and catalogue.txt (the library's prints); Lie from selah_additive_splitting.F90
    split_el = array_elements(lib / 'selah_splittings.F90', 'SPLITTING_SCHEMES')
    for e in split_el:
        name = consts.get(e.upper(), e)
        t = tableaux.get(name)
        if t is None or t[1] != 'flows':
            out.append(f'facts: {name} (SPLITTING_SCHEMES) is not a splitting of {EXAMPLES_OUT}/tableaux.txt')
            continue
        if split_cat.get(name) != (t[0], t[2]):
            out.append(f'facts: {name}: catalogue.txt says {split_cat.get(name)}, tableaux.txt {t[0]} flows, '
                       f'order {t[2]}')
        schemes.append({'name': name, 'constant': e, 'family': 'splitting', 'flows': t[0], 'order': t[2],
                        'registers': registers(name, None)})
    add_stmts = fortran_statements(lib / 'selah_additive_splitting.F90')
    additive = array_elements(lib / 'selah_additive_splitting.F90', 'ADDITIVE_SCHEMES')
    for e in additive:
        if e in split_el:
            continue
        name, flows, order, on = consts.get(e.upper(), e), None, None, False
        for s in add_stmts:
            if re.search(rf'(?i)self%scheme\s*==\s*{e}\b', s):
                on = True
            elif on and flows is None and (m := re.match(r'(?i)self%sc%flows\s*=\s*(\d+)_I4P', s)):
                flows = int(m.group(1))
            elif on and order is None and (m := re.match(r'(?i)self%sc%order\s*=\s*(\d+)_I4P', s)):
                order = int(m.group(1))
        if flows is None or order is None:
            out.append(f'facts: {name} (ADDITIVE_SCHEMES): no flows/order set in selah_additive_splitting.F90')
            continue
        schemes.append({'name': name, 'constant': e, 'family': 'splitting', 'flows': flows, 'order': order,
                        'registers': registers(name, None), 'additiveOnly': True})

    # the leapfrog: the filter from leapfrog(), the orders from the module's table, the bounds from A5 (cross-checked
    # with the 4 digits of the Schemes page)
    leap_path = lib / 'selah_leapfrog.F90'
    leap_text = leap_path.read_text()
    filters, case = {}, None
    for s in fortran_statements(leap_path):
        m = re.match(r'(?i)case\s*(?:\((\w+)\)|default)', s)
        if m:
            case = m.group(1).upper() if m.group(1) else None
        m = re.search(r'(?i)leapfrog_filter\(nu=([-\d.]+)_R_P,\s*alpha=([-\d.]+)_R_P\)', s)
        if m and case:
            filters[case] = (float(m.group(1)), float(m.group(2)))
    ev = re.search(r'(?i)\b(\w+) residual evaluation per step', _collapse(re.sub(r'(?m)^\s*!<', ' ', leap_text)))
    evaluations = number(ev.group(1)) if ev else None
    orders = {}
    for head, rows in md_tables(leap_text, '!<'):
        ca, cp = _column(head, 'Amplitude'), _column(head, 'Phase')
        if ca is None or cp is None:
            continue
        for r in rows:
            amp = r[ca].split()[0]
            orders[r[0].strip('`')] = (amp, int(r[cp]))
    bounds, ref_bounds = {}, {}
    for page, store in ((STABILITY_PAGE, bounds), (SCHEMES_PAGE, ref_bounds)):
        p = root / page
        for head, rows in md_tables(p.read_text() if p.is_file() else ''):
            ci = next((i for i, h in enumerate(head) if 'imag' in h.lower()), None)
            cr = next((i for i, h in enumerate(head) if 'real' in h.lower()), None)
            if ci is None or cr is None or _column(head, '\\nu') is None and _column(head, 'Name') is None:
                continue
            for r in rows:
                store[r[0].strip('`')] = (_num(r[ci]), _num(r[cr]))
    for e in array_elements(leap_path, 'LEAPFROG_SCHEMES'):
        name = consts.get(e.upper(), e)
        nu, alpha = filters.get(e.upper(), (None, None))
        amp, phase = orders.get(name, (None, None))
        imag, real = bounds.get(name, (None, None))
        if None in (nu, phase, imag, real, evaluations):
            out.append(f'facts: {name}: filter {nu, alpha}, orders {amp, phase}, bounds {imag, real} (A5) or '
                       f'evaluations {evaluations} not found')
            continue
        ri, rr = ref_bounds.get(name, (None, None))
        if ri is None or abs(ri - imag) > 5e-5 or abs(rr - real) > 5e-5:
            out.append(f'facts: {name}: {SCHEMES_PAGE} gives bounds {ri, rr}, {STABILITY_PAGE} {imag, real}')
        schemes.append({'name': name, 'constant': e, 'family': 'leapfrog', 'evaluations': evaluations, 'order': phase,
                        'amplitudeOrder': amp, 'nu': nu, 'alpha': alpha if nu > 0 else None, 'imag': imag,
                        'real': real, 'registers': registers(name, None)})
    # the SSP linear multistep schemes (#10, phase 3): steps, order, the SSP coefficient and the axis bounds at a
    # constant step and the registers of the multistep form, from the lmm-ssp recipe's output
    rows = {}
    for rec in (root / 'docs/examples/output/schemes-lmm-ssp.txt', root / 'docs/examples/output/schemes-msrk.txt'):
        rows.update({p[0]: p for p in (ln.split() for ln in (rec.read_text().splitlines() if rec.is_file() else []))
                     if len(p) >= 9 and p[0].startswith(('lmm-ssp', 'msrk-ssp')) and p[1].isdigit()})
    for e in array_elements(lib / 'selah_lmm.F90', 'LMM_SSP_SCHEMES') + \
            array_elements(lib / 'selah_lmm.F90', 'MSRK_SSP_SCHEMES'):
        name = consts.get(e.upper(), e)
        r = rows.get(name)
        if r is None:
            out.append(f'facts: {name} (LMM_SSP_SCHEMES, MSRK_SSP_SCHEMES): no row in the lmm-ssp or msrk recipe output')
            continue
        schemes.append({'name': name, 'constant': e, 'family': 'multistep', 'steps': int(r[1]), 'order': int(r[2]),
                        'variableStep': r[3] == 'T', 'evaluations': 1, 'ssp': float(r[4]), 'real': float(r[5]),
                        'imag': float(r[6]), 'registers': {'multistep': int(r[7])}})

    # the diagonally implicit schemes and the IMEX pairs (#13), the fully implicit schemes (#17): stages, order and the
    # registers of their forms, from the library's own print (catalogue.txt's implicit, imex and fully implicit
    # sections), every name of DIRK_SCHEMES, IMEX_SCHEMES and FIRK_SCHEMES and none else; a pair's low-storage form only
    # where registers_needed gives it (depth 2 or 3)
    section, printed = None, {'dirk': {}, 'imex': {}, 'firk': {}}
    for ln in _example_lines(root, 'catalogue.txt'):
        t = ln.split()
        if ln.startswith('implicit '):
            section = 'dirk'
        elif ln.startswith('imex pair '):
            section = 'imex'
        elif ln.startswith('fully implicit '):
            section = 'firk'
        elif not t:
            section = None
        elif section and len(t) >= 4 and t[1].isdigit():
            printed[section][t[0]] = t
    for fam, array in (('dirk', 'DIRK_SCHEMES'), ('imex', 'IMEX_SCHEMES'), ('firk', 'FIRK_SCHEMES')):
        names = [consts.get(e.upper(), e).strip("'\"") for e in array_elements(lib / 'selah_schemes.F90', array)]
        if not names:
            out.append(f'facts: {array} not found in selah_schemes.F90')
        for name in sorted(set(printed[fam]) - set(names)):
            out.append(f'facts: {name} is printed in {EXAMPLES_OUT}/catalogue.txt but is not in {array}')
        for name in names:
            t = printed[fam].get(name)
            if t is None:
                out.append(f'facts: {name} ({array}) is not in {EXAMPLES_OUT}/catalogue.txt')
                continue
            regs = {'fully-implicit': int(t[3])} if fam == 'firk' else {'butcher': int(t[3])}
            if fam == 'imex' and int(t[5]) > 0:
                regs['imex-low-storage'] = int(t[5])
            schemes.append({'name': name, 'constant': None, 'family': fam, 'stages': int(t[1]), 'order': int(t[2]),
                            'registers': regs})
    d['schemes'] = schemes

    # the verification cases: the sidebar (id, title, link), each page's header table (ID, Group) and heading; new
    # when the page is not in the previous release's tree
    old_pages = None
    if d['previousRelease']:
        ls = _git(repo, 'ls-tree', '-r', '--name-only', d['previousRelease'], 'docs/verification')
        old_pages = set(ls.split()) if ls is not None else None
    if old_pages is None:
        out.append(f'facts: the pages of {d["previousRelease"]} are not readable from {repo} (git ls-tree)')
    cases = []
    for cid, title, link in SIDEBAR_CASE.findall((root / CONFIG).read_text()):
        rel = f'docs{link}.md'
        page = root / rel
        if not page.is_file():
            out.append(f'facts: case {cid} links to {link}, which is not a page')
            continue
        row = header_row(page) or {}
        heading = re.search(r'(?m)^#\s+(.+?)\s*$', page.read_text())
        if row.get('ID') != cid or not heading or heading.group(1) != f'{cid} {title}':
            out.append(f'facts: case {cid} "{title}" of the sidebar: {rel} has ID {row.get("ID")} and heading '
                       f'"{heading.group(1) if heading else ""}"')
        cases.append({'id': cid, 'title': title, 'group': row.get('Group', ''), 'link': link,
                      'new': old_pages is not None and rel not in old_pages})
    d['cases'] = cases

    # the mutants: the count (MUTANTS), the recorded run (C6), those whose code is in the previous release
    tree = ast.parse((root / 'scripts/mutation_test.py').read_text())
    names = {n.targets[0].id: n.value.value for n in tree.body if isinstance(n, ast.Assign) and
             isinstance(n.targets[0], ast.Name) and isinstance(n.value, ast.Constant)}

    def value(node: ast.AST) -> str:
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.Name):
            return names[node.id]
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
            return value(node.left) + value(node.right)
        raise ValueError(ast.dump(node))
    mutants = []
    for n in tree.body:
        if isinstance(n, ast.Assign) and any(getattr(t, 'id', '') == 'MUTANTS' for t in n.targets):
            mutants = [tuple(value(e) for e in t.elts) for t in n.value.elts]
    on_previous = 0
    for _name, file, anchor, old, _new in mutants:
        text = _git(repo, 'show', f'{d["previousRelease"]}:{file}') if d['previousRelease'] else None
        if text is not None and anchor in text and old in text[text.index(anchor):]:
            on_previous += 1
    run = re.search(r'\*\*(\d+) of (\d+) mutants killed\*\*\s*\((\d{4}-\d\d-\d\d)',
                    (root / MUTATION_PAGE).read_text()) if (root / MUTATION_PAGE).is_file() else None
    if run is None:
        out.append(f'facts: {MUTATION_PAGE} records no "**N of M mutants killed** (date" run')
    elif int(run.group(2)) != len(mutants):
        out.append(f'facts: {MUTATION_PAGE} records a run of {run.group(2)} mutants, MUTANTS has {len(mutants)}')
    d['mutants'] = {'count': len(mutants), 'killed': int(run.group(1)) if run else None,
                    'date': run.group(3) if run else None, 'onPreviousRelease': on_previous}

    # the golden file: its name (selah_test_golden), cases and values; the kinds of case its labels hold
    gpath = golden_file(root)
    if gpath is None:
        out.append(f'facts: the golden file of {GOLDEN_TEST} is not found')
        d['golden'] = {}
    else:
        lines = golden_lines(gpath)
        values = golden_values(lines)
        kinds: dict[str, int] = {}
        for ln in lines:
            kinds[ln.split()[0]] = kinds.get(ln.split()[0], 0) + 1
        version = re.search(r'_v(\d+)\.txt$', gpath.name)
        d['golden'] = {'file': gpath.name, 'version': int(version.group(1)) if version else None, 'cases': len(lines),
                       'values': values, 'kinds': kinds}
        d['_goldenLabels'] = sorted({' '.join(ln.split()[:2]) for ln in lines})
    return d, out


def _diff(path: str, have, want, out: list[str], source: str) -> None:
    """The differences of a facts.json value from the derived one (floats to 6 significant digits)."""
    if isinstance(want, dict) and isinstance(have, dict):
        for k in sorted(set(want) | set(have)):
            if k not in have:
                out.append(f'facts: {FACTS_JSON}: {path}.{k} is missing; the source has {want[k]!r} ({source})')
            elif k not in want:
                out.append(f'facts: {FACTS_JSON}: {path}.{k} = {have[k]!r} is not in the source ({source})')
            else:
                _diff(f'{path}.{k}', have[k], want[k], out, source)
    elif isinstance(want, list) and isinstance(have, list):
        if len(have) != len(want):
            out.append(f'facts: {FACTS_JSON}: {path} has {len(have)} entries; the source has {len(want)} ({source})')
        for i, (h, w) in enumerate(zip(have, want, strict=False)):
            key = w.get('name', w.get('id', w.get('constant', i))) if isinstance(w, dict) else i
            _diff(f'{path}[{key}]', h, w, out, source)
    elif isinstance(want, float) or isinstance(have, float):
        ok = isinstance(have, (int, float)) and isinstance(want, (int, float)) and \
            abs(have - want) <= 1e-6 * max(1.0, abs(want))
        if not ok:
            out.append(f'facts: {FACTS_JSON}: {path} = {have!r}; the source has {want!r} ({source})')
    elif have != want:
        out.append(f'facts: {FACTS_JSON}: {path} = {have!r}; the source has {want!r} ({source})')


DERIVED_SOURCE = {
    'release': 'git tag', 'previousRelease': 'git tag',
    'programs': 'the test programs of src/tests', 'modes': "fobos: src/tests less each mode's exclude",
    'stepCalls': "selah_stepper.F90: the rank-5 specifics' non-optional dummies",
    'forms': 'selah_storage.F90 FORM_*; selah_stepper.F90 state_aliases_q',
    'schemes': 'RK_SCHEMES, SPLITTING_SCHEMES, ADDITIVE_SCHEMES, LEAPFROG_SCHEMES; docs/examples/output catalogue.txt '
               'and tableaux.txt; A5 (_tables/stability.md, the leapfrog table); selah_storage.F90 registers_needed',
    'cases': 'the sidebar of config.mts, the case pages, git ls-tree of the previous release',
    'mutants': 'MUTANTS of scripts/mutation_test.py, the run of C6, git show of the previous release',
    'golden': 'the golden file of selah_test_golden.F90',
}


def check_runs(root: Path, fx: dict, derived: dict) -> list[str]:
    """The run records (facts.json `runs`): each cell's mode is a fobos mode of the toolchain's compiler with the
    column's flags; a column a toolchain has no mode for says so; every number and date of a record is in its quotes,
    and every quote is on its page."""
    out = []
    cfg = _fobos(root)
    runs = fx.get('runs', {})
    columns = {c['key']: c for c in runs.get('columns', [])}
    install = _collapse((root / INSTALL_PAGE).read_text()) if (root / INSTALL_PAGE).is_file() else ''
    requirements = next((r for _h, rows in md_tables((root / INSTALL_PAGE).read_text()) for r in rows
                         if 'Fortran compiler' in r[0]), []) if (root / INSTALL_PAGE).is_file() else []
    tests_modes = [m for m in cfg.get('modes', 'modes', fallback='').split() if m.startswith('tests-')]

    def fits(mode: str, col: dict) -> bool:
        flags = mode_flags(cfg, mode)
        return all(re.search(p, flags) for p in col.get('require', [])) and \
            not any(re.search(p, flags) for p in col.get('forbid', []))
    for tc in runs.get('toolchains', []):
        where = f'runs {tc["name"]}'
        if not re.search(rf'{re.escape(tc["name"])}[^|]*{re.escape(tc["version"])}', ' '.join(requirements)):
            out.append(f'facts: {where} {tc["version"]}: not the version of the Requirements of {INSTALL_PAGE}')
        own = [m for m in tests_modes if fobos_option(cfg, m, 'compiler') == tc['compiler']]
        for key, records in tc.get('cells', {}).items():
            col = columns.get(key)
            if col is None:
                out.append(f'facts: {where}: cell {key} is not a column of runs.columns')
                continue
            fitting = [m for m in own if fits(m, col)]
            if not records:
                if fitting:
                    out.append(f'facts: {where}, {col["label"]}: "no mode", but fobos has {", ".join(fitting)}')
                continue
            for rec in records:
                label = f'{where}, {col["label"]}, {rec.get("mode")}'
                if rec.get('mode') not in fitting:
                    out.append(f'facts: {label}: not a fobos tests mode of {tc["compiler"]} with the flags of the '
                               f'column ({", ".join(fitting) or "none"})')
                elif rec.get('of') != derived['modes'].get(rec['mode']):
                    out.append(f'facts: {label}: of {rec.get("of")}, the mode builds {derived["modes"].get(rec["mode"])}'
                               f' programs')
                if rec.get('state') in ('ok', 'old') and rec.get('passed') != rec.get('of'):
                    out.append(f'facts: {label}: state {rec["state"]} with {rec.get("passed")}/{rec.get("of")}')
                if rec.get('state') == 'partial' and not rec.get('passed', 0) < rec.get('of', 0):
                    out.append(f'facts: {label}: state partial with {rec.get("passed")}/{rec.get("of")}')
                quoted = ''
                for q in rec.get('cite', []):
                    page = root / q['page']
                    text = _collapse(page.read_text()) if page.is_file() else ''
                    if _collapse(q['text']) not in text:
                        out.append(f'facts: {label}: the quote "{q["text"][:60]}" is not in {q["page"]}')
                    quoted += ' ' + _collapse(q['text'])
                if not rec.get('cite'):
                    out.append(f'facts: {label}: no quote of a record')
                if f'{rec.get("passed")}/{rec.get("of")}' not in quoted and f'{rec.get("passed")} passed' not in quoted:
                    out.append(f'facts: {label}: {rec.get("passed")}/{rec.get("of")} is not in its quotes')
                # every number of the record's words (a date, a job, a thread count; not the 30 of A30) is quoted
                strings = ' '.join(str(v) for k, v in rec.items() if k not in ('cite', 'passed', 'of', 'mode'))
                token = r'(?<![A-Za-z\d])\d+(?:[-.]\d+)*(?![A-Za-z\d])'
                missing = sorted(set(re.findall(token, strings)) - set(re.findall(token, quoted)))
                if missing:
                    out.append(f'facts: {label}: {", ".join(missing)} not in its quotes')
                if rec.get('gpu') and rec['gpu'] not in quoted:
                    out.append(f'facts: {label}: the GPU {rec["gpu"]} is not in its quotes')
    if install and runs.get('toolchains') and 'Where it runs' not in install:
        out.append(f'facts: {INSTALL_PAGE} has no "Where it runs" section for the run records')
    return out


LANDING_PAGES = ('README.md', 'docs/index.md')  # every number they state is a checked fact (check_landing)
SOURCES_PAGE = 'docs/guide/sources.md'          # the works the scheme tables cite, one bullet each
SCHEME_TABLES = ('Runge–Kutta', 'Splitting', 'Multistep')  # README's scheme tables, by their first header cell
FORM_ALIASES = {'two-register': 'shu-osher-2r'}  # a storage form the scheme tables name by neither label nor short
FRACTIONS = {'half': 1 / 2, 'a third': 1 / 3, 'a quarter': 1 / 4}
# what a landing page writes but states no fact: masked (blanked, offsets kept) before the numbers are read
LANDING_MASKS = (
    r'(?s)<script\b.*?</script>',                      # the authors' data
    r'(?s)<!--.*?-->',                                 # comments
    r'(?ms)^[ \t]*(```|~~~).*?^[ \t]*\1[ \t]*$',      # code blocks
    r'(?m)^<<<.*$',                                    # included files (code and its output)
    r'(?m)^\s*(?:width|height|link|light|dark):.*$',  # frontmatter: icon sizes, links, image paths
    r'(?s)<code>.*?</code>',                           # code in HTML
    r'`[^`\n]+`',                                      # inline code: names, not counts
    r'<[^>\n]+>',                                      # HTML tags and their attributes
    r'(?<=\])\([^)\s]*\)',                             # link and image targets
    r'https?://[^\s)<>"\']+',                          # URLs
)


def _blank(text: str, pattern: str) -> str:
    return re.sub(pattern, lambda m: re.sub(r'[^\n]', ' ', m.group(0)), text)


def _sources_bullets(root: Path) -> list[str]:
    """The bullets of the Sources page, each with its continuation lines, collapsed."""
    path = root / SOURCES_PAGE
    return [_collapse(b) for b in re.split(r'(?m)^- ', path.read_text())[1:]] if path.is_file() else []


def _cited(bullets: list[str], cell: str) -> list[str]:
    """The citations "Surname & Surname (year)" of a table cell that no Sources bullet holds (every surname and the
    year in one bullet)."""
    out = []
    for m in re.finditer(r'([A-Z][\wÀ-ſ-]+(?:\s*&\s*[A-Z][\wÀ-ſ-]+)*)\s*\((\d{4})\)', cell):
        names = [n.strip() for n in m.group(1).split('&')]
        if not any(all(n in b for n in names) and m.group(2) in b for b in bullets):
            out.append(m.group(0))
    return out


def _scheme_rows(root: Path, page: str, text: str, fx: dict) -> tuple[list[str], list[tuple[int, int]]]:
    """README's scheme tables (first header cell in SCHEME_TABLES): every cell of every row against facts.json's
    scheme of the row's constant (name, stages, flows or steps, order, SSP coefficient, registers per storage form)
    and the Sources page (the citations). Returns the findings and the spans of the rows checked."""
    out: list[str] = []
    spans: list[tuple[int, int]] = []
    by_const = {s['constant']: s for s in fx.get('schemes', [])}
    forms: dict[str, str] = dict(FORM_ALIASES)
    for x in fx.get('forms', []):
        for k in ('label', 'short', 'value'):
            forms[x[k].lower()] = x['value']
    bullets = _sources_bullets(root)
    leap = (root / LIB / 'selah_leapfrog.F90')
    sm = re.search(r'(?i)\b(\w+)-step method', leap.read_text()) if leap.is_file() else None
    steps = number(sm.group(1)) if sm else None
    head: list[str] | None = None
    pos = 0
    for line in text.splitlines(keepends=True):
        start, pos = pos, pos + len(line)
        cells = [c.strip() for c in line.strip().strip('|').split('|')] if line.lstrip().startswith('|') else None
        if cells is None:
            head = None
            continue
        if head is None:
            head = cells if cells[0] in SCHEME_TABLES else []
            continue
        if not head or set(line.strip()) <= set('|-: '):
            continue
        spans.append((start, pos))
        lineno = text.count('\n', 0, start) + 1
        where = f'landing: {page}:{lineno}: {cells[0]}'
        s = by_const.get(cells[0].strip('`'))
        if s is None:
            out.append(f'{where} is not a scheme of {FACTS_JSON}')
            continue
        for h, cell in zip(head[1:], cells[1:], strict=False):
            val = cell.strip('`')
            if h == 'Name':
                ok = val == s['name']
            elif h in ('Stages', 'Flows'):
                ok = _num(val) == s.get(h.lower())
            elif h == 'Steps':
                ok = (s['family'] == 'leapfrog' and _num(val) == steps) or \
                    (s['family'] == 'multistep' and _num(val) == s.get('steps'))
            elif h == 'Order':
                om, am = re.match(r'(\d+)', val), re.search(r'amplitude\s+(\w+)', val)
                ok = bool(om) and int(om.group(1)) == s['order'] and (not am or am.group(1) == s.get('amplitudeOrder'))
            elif h == 'SSP coefficient':
                ok = abs((_num(val) or 0.0) - s.get('ssp', 0.0)) <= 5e-5
            elif h.startswith('Storage form'):
                regs = {forms.get(w.strip().lower(), w.strip()): int(n)
                        for w, n in re.findall(r'([^,(]+?)\s*\((\d+)\)', cell)}
                ok = regs == s['registers']
            elif h == 'Source':
                missing = _cited(bullets, cell)
                if missing:
                    out.append(f'{where}: {", ".join(missing)} is no work of {SOURCES_PAGE}')
                rest = re.sub(r'\(\d{4}\)', '', cell)
                ok = all(f'-s{n}' in s['name'] for n in re.findall(r'\bS(\d+)\b', rest)) and \
                    not re.search(r'\d', re.sub(r'\bS\d+\b', '', rest))
            else:
                ok = not re.search(r'\d', val)  # a column this check does not know states no number
            if not ok:
                want = {'Name': s['name'], 'Stages': s.get('stages'), 'Flows': s.get('flows'), 'Steps': steps,
                        'Order': f'{s["order"]} (amplitude {s.get("amplitudeOrder")})', 'SSP coefficient': s.get('ssp'),
                        'Source': 'the scheme name\'s digits only'}.get(h, s['registers'] if h.startswith('Storage')
                                                                          else 'no number')
                out.append(f'{where}, {h} "{cell}": the source has {want}')
    return out, spans


def check_landing(root: Path, fx: dict) -> list[str]:
    """Every number of the landing page and the README (LANDING_PAGES) is a fact a rule checks: the counts of the
    prose check, and here the rules of `rules` (against facts.json and the sources) and README's scheme tables. A
    number no rule covers is itself a finding: state it with a rule, or not at all. Code, links, HTML attributes,
    comments and the authors' data are masked first (LANDING_MASKS). Spelled-out counts are checked where a rule's
    pattern finds them; the sweep for uncovered numbers sees digits only."""
    out: list[str] = []
    f = facts(root)
    schemes = {s['name']: s for s in fx.get('schemes', [])}
    mut = fx.get('mutants', {})
    releases = {fx.get('release'), fx.get('previousRelease')} - {None}
    gpus = {r['gpu'] for tc in fx.get('runs', {}).get('toolchains', []) for recs in tc.get('cells', {}).values()
            for r in recs if r.get('gpu') and r.get('state') == 'ok'}
    fpm = root / 'fpm.toml'
    lic = re.search(r'(?m)^license\s*=\s*"([^"]*)"', fpm.read_text()) if fpm.is_file() else None
    spdx = set(lic.group(1).split(' OR ')) if lic else set()
    stepper = fortran_statements(root / LIB / 'selah_stepper.F90')
    ranks = sorted(int(r) for s in stepper if re.match(r'(?i)generic\s*::\s*begin_stage\b', s)
                   for r in re.findall(r'(?i)begin_stage_r(\d)', s))
    layouts = {m.group(1) for s in fortran_statements(root / LIB / 'selah_box.F90')
               for m in [re.search(r'(?i)parameter\s*::\s*(LAYOUT_\w+)\s*=', s)] if m}
    about = _collapse((root / ABOUT).read_text()) if (root / ABOUT).is_file() else ''
    psalms = re.search(r'(\d+) times in the Psalms and (\d+) times in Habakkuk', about)

    def sch(fam: str, st: str, order: str) -> dict | None:
        s = schemes.get(f'{fam.lower()}-{st}{order}')
        return s if s and s.get('stages') == int(st) and s['order'] == int(order) else None

    def per_time(name: str) -> float | None:  # residual evaluations per unit time at the SSP limit, SSP(s,p)
        s = sch(*re.match(r'(\w+)\((\d+),\s*(\d+)\)', name).groups())
        return s['evaluations'] / s['ssp'] if s and s.get('ssp') else None

    rk = [s for s in schemes.values() if s['family'] == 'rk']
    # (pattern, None if the match is right, else what the source has); {N}: a count in digits or words
    rules: list[tuple[str, Callable[[re.Match], str | None]]] = [
        *[(p, lambda m: None) for p, _key in PROSE_PATTERNS],  # checked by check_prose
        # "on the code before vX": every mutant on the previous release's code; "on the code of vX": some on the
        # release's additions (onPreviousRelease < count); X the release either way
        (r'\b({N})\s+of\s+({N})\s+(?:mutants|planted\s+defects)(?:\s+killed)?(?:\s+(?:on|in)\s+the\s+code\s+'
         r'(before|of)\s+(v\d+(?:\.\d+)+))?',
         lambda m: None if (number(m.group(1)), number(m.group(2))) == (mut.get('killed'), mut.get('count')) and
         m.group(4) in (None, fx.get('release')) and
         (m.group(3) is None or (m.group(3) == 'before') == (mut.get('onPreviousRelease') == mut.get('count'))) else
         f'mutants: {mut.get("killed")} of {mut.get("count")} killed, {mut.get("onPreviousRelease")} on the code '
         f'before {fx.get("release")}'),
        (r'\b({N})\s+tests\s+and\s+({N})\s+expected\s+failures\b',
         lambda m: None if (number(m.group(1)), number(m.group(2))) == (f['regular'], f['xfail']) else
         f'{f["regular"]} regular programs and {f["xfail"]} expected failures'),
        (r'\bgolden\s+file\s+of\s+({N})\s+values\b',
         lambda m: None if number(m.group(1)) == fx.get('golden', {}).get('values') else
         f'golden.values {fx.get("golden", {}).get("values")}'),
        (r'\bv\d+\.\d+\.\d+\b', lambda m: None if m.group(0) in releases else f'releases {sorted(releases)}'),
        (r'\b(?:NVIDIA\s+)?(RTX\s+\d{4}|[AHLV]\d{2,3})\b',
         lambda m: None if m.group(1) in gpus else f'run records on the GPUs {sorted(gpus)}'),
        (r'\b({N})\s+compilers\b',
         lambda m: None if number(m.group(1)) == len(fx.get('runs', {}).get('toolchains', [])) else
         f'{len(fx.get("runs", {}).get("toolchains", []))} toolchains in runs'),
        (r'\b(SSP|LSRK)\((\d+),\s*(\d+)\)',
         lambda m: None if sch(*m.groups()) else 'no such scheme (name, stages, order)'),
        (r'\b(?:' + '|'.join(re.escape(n) for n in sorted(schemes, key=len, reverse=True)) + r')\b', lambda m: None),
        (r'\bBlanes[–-]Moan\s+S(\d+)(?:\s+and\s+S(\d+))?',
         lambda m: None if all(f'blanes-moan-s{n}' in schemes for n in m.groups() if n) else 'no such scheme'),
        *[(rf'\b{re.escape(x[k])}\b', lambda m: None) for x in fx.get('forms', []) for k in ('label', 'short')
          if re.search(r'\d', x[k])],  # the forms' names (Williamson 2N), derived from the source
        # "N registers instead of s + 1 (M with an error estimate; P or Q for <the pairs>)": every RK scheme's other
        # forms take one of the counts stated (#14: Kennedy-Carpenter-Lewis's 4 and 5)
        (r'\b({N})\s+registers\s+instead\s+of\s+s\s*\+\s*(\d+)(?:\s*\(({N})\s+with\s+an\s+error\s+estimate'
         r'(?:;\s*({N})\s+or\s+({N})\s+for\s+[^)]*)?\))?',
         lambda m: None if rk and all(n in [number(g) for g in m.group(1, 3, 4, 5) if g]
                                      for s in rk for k, n in s['registers'].items() if k != 'butcher') and
         all(s['registers'].get('butcher') == s['stages'] + int(m.group(2)) for s in rk) else
         'the registers of the RK schemes: ' + ', '.join(f'{s["name"]} {s["registers"]}' for s in rk)),
        (r'\b(SSP|LSRK)\((\d+),\s*(\d+)\)\s+(?:runs\s+)?in\s+({N})\s+registers\b',
         lambda m: None if (s := sch(*m.groups()[:3])) and min(s['registers'].values()) == number(m.group(4)) else
         'the fewest registers of that scheme differ'),
        (r'\b(SSP\(\d+,\s*\d+\))[^.]*?\b(' + '|'.join(FRACTIONS) + r')\s+the\s+residual\s+evaluations\s+of\s+'
         r'(SSP\(\d+,\s*\d+\))\s+per\s+unit\s+time',
         lambda m: None if (a := per_time(m.group(1))) and (b := per_time(m.group(3))) and
         abs(a / b - FRACTIONS[m.group(2)]) <= 0.05 * FRACTIONS[m.group(2)] else
         f'evaluations per unit time at the SSP limit {per_time(m.group(1))} and {per_time(m.group(3))}'),
        (r'\brank\s+(\d)\s+to\s+(\d)\b',
         lambda m: None if ranks and (int(m.group(1)), int(m.group(2))) == (ranks[0], ranks[-1]) else
         f'begin_stage specifics of ranks {ranks}'),
        (r'\b({N})\s+layouts\b',
         lambda m: None if number(m.group(1)) == len(layouts) else f'{len(layouts)} LAYOUT_* parameters'),
        (r'\bLICENSE\.[\w-]+\.md\b', lambda m: None if (root / m.group(0)).is_file() else 'no such file'),
        (r'\bBSD[-\s]+(\d)(?:-Clause)?\b',
         lambda m: None if f'BSD-{m.group(1)}-Clause' in spdx else f'fpm.toml licenses {sorted(spdx)}'),
        (r'\b(?:GPL|General\s+Public\s+License)\s*v(\d+)\b',
         lambda m: None if any(s.startswith(f'GPL-{m.group(1)}.') for s in spdx) else
         f'fpm.toml licenses {sorted(spdx)}'),
        # the Hebrew text's count, not the repository's: the README says what the About page says
        (r'\b(\d+)\s+times\s+in\s+the\s+Psalms\s+and\s+(\d+)\s+times\s+in\s+Habakkuk\b',
         lambda m: None if psalms and m.groups() == psalms.groups() else f'{ABOUT}: {psalms and psalms.group(0)}'),
    ]
    for page in LANDING_PAGES:
        path = root / page
        if not path.is_file():
            continue
        text = path.read_text()
        masked = text
        for pattern in LANDING_MASKS:
            masked = _blank(masked, pattern)
        found, covered = _scheme_rows(root, page, text, fx)
        out += found
        for start, end in covered:  # the table rows are checked cell by cell: no rule reads them again
            masked = masked[:start] + re.sub(r'[^\n]', ' ', masked[start:end]) + masked[end:]
        for pattern, verify in rules:
            for m in re.finditer(pattern.replace('{N}', NUMBER), masked, re.IGNORECASE):
                covered.append(m.span())
                wrong = verify(m)
                if wrong:
                    line = text.count('\n', 0, m.start()) + 1
                    out.append(f'landing: {page}:{line}: "{" ".join(m.group(0).split())}"; the source has {wrong}')
        for m in re.finditer(r'\d+(?:[.,]\d+)*', masked):
            if not any(a <= m.start() and m.end() <= b for a, b in covered):
                line = text.count('\n', 0, m.start()) + 1
                ctx = ' '.join(masked[max(0, m.start() - 30):m.end() + 30].split())
                out.append(f'landing: {page}:{line}: {m.group(0)} ("{ctx}") is a number no check covers')
    return out


def check_facts(root: Path) -> list[str]:
    path = root / FACTS_JSON
    if not path.is_file():
        return [f'facts: no {FACTS_JSON}']
    fx = json.loads(path.read_text())
    derived, out = derive_facts(root, fx)
    for key in DERIVED_KEYS:
        _diff(key, fx.get(key), derived.get(key), out, DERIVED_SOURCE[key])
    # the records and the fixed names: each against its page
    labels = [x['constant'] for x in fx.get('forms', [])]
    out += [f'facts: {FACTS_JSON}: forms[{c}] has no label or short label' for c, x in
            zip(labels, fx.get('forms', []), strict=True) if x.get('label', c) == c or x.get('short', c) == c]
    families = fx.get('familyLabels', {})
    out += [f'facts: {FACTS_JSON}: family {s["family"]} of {s["name"]} has no label in familyLabels'
            for s in fx.get('schemes', []) if s.get('family') not in families]
    stepper_page = _collapse((root / STEPPER_PAGE).read_text()) if (root / STEPPER_PAGE).is_file() else ''
    calls = len(fx.get('stepCalls', []))
    m = re.search(rf'\ball\s+({NUMBER})\s+step\s+calls\b', stepper_page, re.IGNORECASE)
    if not m or number(m.group(1)) != calls:
        out.append(f'facts: {FACTS_JSON}: {calls} step calls; {STEPPER_PAGE} says "{m.group(0) if m else "(no count)"}"')
    golden_page = _collapse((root / GOLDEN_PAGE).read_text()) if (root / GOLDEN_PAGE).is_file() else ''
    labels_text = ' '.join(derived.get('_goldenLabels', [])).lower()
    for item in fx.get('goldenMissing', []):
        if item not in golden_page:
            out.append(f'facts: {FACTS_JSON}: goldenMissing "{item}" is not named on {GOLDEN_PAGE}')
        word_ = re.sub(r'[^a-z ]', '', item.lower()).split()[0]
        if word_ in labels_text:
            out.append(f'facts: {FACTS_JSON}: goldenMissing "{item}", but the golden file has a case "{word_}"')
    issue = fx.get('followUp', {})
    for page in (GOLDEN_PAGE, MUTATION_PAGE):
        text = _collapse((root / page).read_text()) if (root / page).is_file() else ''
        if issue and f'issue #{issue.get("issue")}, {issue.get("decision")}' not in text:
            out.append(f'facts: {FACTS_JSON}: followUp issue #{issue.get("issue")}, {issue.get("decision")} is not '
                       f'named on {page}')
    # the names the ownership map prints: stepper bindings or exports of SELAH; FUNDAL's, used by SELAH's sources
    stmts = fortran_statements(root / LIB / 'selah_stepper.F90')
    bound = {n.lower() for s in stmts for n in re.findall(r'(?i)^(?:procedure|generic)\b[^:]*::\s*(\w+)', s)}
    dummies = {a.strip().lower() for s in stmts for m in [re.match(r'(?i)(?:(?:recursive|pure|impure|elemental|module)\s+)*subroutine\s+initialize\s*\(([^)]*)\)', s)]
               if m for a in m.group(1).split(',')}
    public = {n.lower() for n in exported_names(root)} | bound
    for s in sorted(p for p in (root / LIB).glob('*.F90')):
        for st in fortran_statements(s):
            pm = re.match(r'(?i)public\s*::\s*(.*)', st)
            if pm:
                public |= {n.strip().lower() for n in pm.group(1).split(',')}
    used = ' '.join(p.read_text(errors='replace') for d in (LIB, TESTS, 'docs/examples/src')
                    for p in sorted((root / d).glob('*.[fF]90')) if (root / d).is_dir())
    fundal_names = set(re.findall(r'\bdev_\w+', used))
    for side, items in fx.get('ownership', {}).items():
        for it in items:
            for code in re.findall(r'`([^`]+)`', it.get('what', '') + ' ' + it.get('why', '')):
                ident = re.match(r'(\w+\*?)', code)
                if not ident:
                    continue
                name = ident.group(1).lower()
                if side == 'fundal':
                    ok = any(fnmatch.fnmatch(n, name) for n in fundal_names)
                else:
                    ok = name.rstrip('*') in public or name.rstrip('=*') in dummies or name in ('q',)
                if not ok:
                    out.append(f'facts: {FACTS_JSON}: ownership.{side} names `{code}`, which is not '
                               f'{"a FUNDAL name SELAH uses" if side == "fundal" else "a public name of SELAH"}')
    out += check_runs(root, fx, derived)
    out += check_landing(root, fx)
    return out


def _json(value, indent: int = 0) -> str:
    """JSON with a value on one line when it fits in 116 columns, or holds no list or object other than a list of
    scalars (a scheme, a form: up to 160), else one entry per line (facts.json's layout)."""
    flat = json.dumps(value, ensure_ascii=False)
    inner = value.values() if isinstance(value, dict) else value if isinstance(value, list) else ()
    leaf = all(not isinstance(v, (dict, list)) or isinstance(v, dict) and
               all(not isinstance(x, (dict, list)) for x in v.values()) or
               isinstance(v, list) and all(not isinstance(x, (dict, list)) for x in v) for v in inner)
    if not isinstance(value, (dict, list)) or len(flat) + indent <= 116 or leaf and len(flat) + indent <= 160:
        return flat
    pad = ' ' * (indent + 1)
    if isinstance(value, dict):
        items = [f'{pad}{json.dumps(k, ensure_ascii=False)}: {_json(v, indent + 1)}' for k, v in value.items()]
        return '{\n' + ',\n'.join(items) + '\n' + ' ' * indent + '}'
    return '[\n' + ',\n'.join(pad + _json(v, indent + 1) for v in value) + '\n' + ' ' * indent + ']'


def write_facts(root: Path) -> int:
    """Regenerate the derivable keys of facts.json (DERIVED_KEYS), keeping the records and the fixed names."""
    path = root / FACTS_JSON
    fx = json.loads(path.read_text())
    derived, findings = derive_facts(root, fx)
    for line in findings:
        print(line)
    fx.update({k: derived[k] for k in DERIVED_KEYS})
    path.write_text(_json(fx) + '\n')
    print(f'facts: wrote {FACTS_JSON} ({", ".join(DERIVED_KEYS)})')
    return 1 if findings else 0


EXAMPLES_SRC = 'docs/examples/src'  # the example programs (--examples)
# the derived types whose public type-bound procedures --examples requires in an example: module file -> type
EXAMPLE_TYPES = {'selah_stepper.F90': 'stepper', 'selah_additive_splitting.F90': 'additive_splitting'}
# what no example program needs to use, with the reason: an exported name, or `type%binding`
EXAMPLES_EXEMPT: dict[str, str] = {
    'newton_firk_update': "#17 2.2: the per-cell step behind stepper%solve_iteration, which passes it the stepper's "
                          "registers and the scheme's transformation; the stiff recipe's firk-selah calls the method",
    'firk_transformation': "#17 2.1: the typed T, T^-1 and eigenvalues of a fully implicit scheme, which "
                           "stepper%solve_iteration reads; Schemes tabulates them, and a caller needs them only to "
                           "write its own transformed solve",
    'FIRK_MAX_STAGES': "#19 0.1: the size of firk_transformation's and newton_firk_update's arrays, for a caller "
                       "that writes its own transformed solve (as firk_transformation itself)",
    'downwind_ssp_coefficient': "#16 1.3: the stepper calls it for a downwind scheme's ssp_coefficient(), which the "
                                "downwind example prints",
    'R4P': "PENF's single-precision kind, re-exported for the caller's declarations; no SELAH procedure takes it (the "
           '*-r4 builds make R_P equal to R4P, which the storage recipe prints through R_P)',
    'selah_stage_current': "the box kernel behind stepper%stage_current, which passes it the tableau's row; Tutorial "
                           '13 calls the method, and a direct call has no task the method does not cover',
    'selah_step_error': 'the box kernel behind stepper%step_error, which passes it the weights b and b - b_hat; the '
                        'adaptive-step recipe calls the method',
    'selah_step_error_acc': "the box kernel behind stepper%step_error in the two-register form, which passes it the "
                            "error accumulator and q^n's register; the adaptive-step recipe's low-storage loop calls it",
    'selah_shu_osher_2r_stage_err': "the box kernel behind end_stage in the two-register form of a pair, which passes it "
                                    "the stage's coefficients and b_k - b_hat_k; the low-storage loop runs the form",
    'selah_kcl_stage': "the box kernel behind end_stage in the Kennedy-Carpenter-Lewis forms (#14), which passes it the "
                       "stage's coefficients and registers; the low-storage loop runs the forms",
    'selah_ketcheson_3s_stage': "the box kernel behind end_stage in the 3S* form (#14), which passes it the stage's "
                                "coefficients and registers; the low-storage loop runs the form",
    'selah_rkc_stage': "the box kernel behind end_stage in the Runge-Kutta-Chebyshev form (#14), which passes it the "
                       "stage's coefficients and registers; the catalogue lists the form",
    'selah_history': "the box kernel behind the multistep form's steps, which passes it the weights and the ring "
                     'slots of each level; the checkpoint recipe runs the form',
    'selah_history_stage': "the box kernel behind the multistep form's stage states (the start-up's), which passes it "
                           'the weights and the ring slots; the checkpoint recipe runs the form',
    'selah_lincomb_to': "the out-of-place kernel behind the DIRK stages' recovered derivative (#15 2.1), the copy and "
                        "selah_lincomb in one pass; the stepper calls it, the DIRK recipe runs the stages",
    'selah_axpy_to': "the out-of-place kernel behind the DIRK stages' fixed-point state (#15 2.1), the copy and "
                     "selah_axpy in one pass; the stepper calls it, the DIRK recipe runs the stages",
    'selah_scale_to': "the out-of-place kernel behind the linear-SSP form's start (#15 2.1), the copy and the "
                      "combination in one pass; the stepper calls it, the catalogue lists the form",
    'box_on': "the box with a queue or on the host (#15 4.3, 5.1): stepper%initialize's queue= and on_device= set both "
              "for every call, as the stepper reference and Tutorial 9's try-this show; box_on is the kernels' own way",
    'box_wait': "a wait on the box's queue (#15 4.3): the caller's own `!$acc wait(queue)` does the same, as the "
                "stepper reference and Tutorial 9's try-this show",
    'stepper%stage_current_in_place': "stage_current over h's own register (#15 5.2), bitwise its result; Tutorial 13 "
                                      "calls stage_current, and C9's test compares the two at every stage",
    'selah_scheme_name': "FOODIE's scheme names in SELAH's (#10): a migration aid for a program written against "
                         'FOODIE, shown on Porting from FOODIE (a reference page, as Porting from ADAM) and checked by '
                         'selah_test_foodie_names and scripts/check_foodie_parity.py',
}


def fortran_code(path: Path) -> list[str]:
    """The statements of a Fortran source with comments and character literals cut (a literal becomes ''), the
    continuation lines joined, preprocessor lines dropped."""
    out, buf, quote = [], '', ''
    for raw in path.read_text(errors='replace').splitlines():
        if not quote and raw.lstrip().startswith('#'):
            continue
        code = []
        for ch in raw:
            if quote:
                if ch == quote:
                    quote = ''  # a doubled quote closes and reopens: the literal stays cut either way
                    code.append(ch)
            elif ch in '\'"':
                quote = ch
                code.append(ch)
            elif ch == '!':
                break
            else:
                code.append(ch)
        line = ''.join(code).rstrip()
        if line.endswith('&'):
            buf += line[:-1] + ' '
            continue
        stmt = (buf + line.lstrip().lstrip('&')).strip() if buf else line.strip()
        buf = ''
        if stmt:
            out.append(stmt)
    return out


def _top_level_split(text: str) -> list[str]:
    """text split at the commas outside parentheses and brackets."""
    parts, depth, cur = [], 0, ''
    for ch in text:
        if ch in '([':
            depth += 1
        elif ch in ')]':
            depth -= 1
        if ch == ',' and depth == 0:
            parts.append(cur)
            cur = ''
        else:
            cur += ch
    return [*parts, cur]


def type_bindings(path: Path, type_name: str) -> list[str]:
    """The public type-bound procedures and generics of a derived type (their binding names)."""
    out, inside = [], False
    for s in fortran_statements(path):
        if re.match(rf'(?i)type\s*(?:,[^:]*)?::\s*{type_name}\s*$', s):
            inside = True
        elif inside and re.match(r'(?i)end\s*type\b', s):
            break
        elif inside:
            m = re.match(r'(?i)(procedure|generic)\s*(?:,([^:]*))?::\s*(.*)', s)
            if not m or 'private' in (m.group(2) or '').lower():
                continue
            if m.group(1).lower() == 'generic':
                out.append(m.group(3).split('=>')[0].strip())
            else:
                out += [e.split('=>')[0].strip() for e in m.group(3).split(',')]
    return out


def example_uses(root: Path) -> tuple[set[str], set[str]]:
    """The exported names an example program uses (whole word, any case, not a component `%name`), and the bindings
    `type%name` it calls on a variable it declares of that type (`type(T)` or `class(T)`, in any scope of the file)."""
    names, bindings = set(), set()
    types = set(EXAMPLE_TYPES.values())
    for src in sorted((root / EXAMPLES_SRC).glob('*.[fF]90')):
        stmts = fortran_code(src)
        code = '\n'.join(stmts).lower()
        # a literal's kind (1._r_p, 2_i8p) is a use of the kind's name: split it off the digits
        code = re.sub(r'(?<![\w.])((?:\d+\.?\d*|\.\d+)(?:[ed][+-]?\d+)?)_([a-z]\w*)', r'\1 \2', code)
        for m in re.finditer(r'(?<![\w%])\s*([a-z]\w*)', code):
            if not code[:m.start(1)].rstrip().endswith('%'):
                names.add(m.group(1))
        of_type: dict[str, set[str]] = {}
        for s in stmts:
            m = re.match(r'(?i)(?:type|class)\s*\(\s*(\w+)\s*\)[^:]*::\s*(.*)', s)
            if m and m.group(1).lower() in types:
                for v in _top_level_split(m.group(2)):
                    var = re.match(r'\s*(\w+)', v)
                    if var:
                        of_type.setdefault(var.group(1).lower(), set()).add(m.group(1).lower())
        for m in re.finditer(r'\b(\w+)\s*(?:\([^()]*\)\s*)?%\s*(\w+)', code):
            for t in of_type.get(m.group(1), ()):
                bindings.add(f'{t}%{m.group(2)}')
    return names, bindings


def check_examples(root: Path) -> list[str]:
    names, bindings = example_uses(root)
    required = {n: 'exported by src/lib/selah.F90' for n in exported_names(root)}
    for module, t in EXAMPLE_TYPES.items():
        required |= {f'{t}%{b}': f'a public type-bound procedure of {LIB}/{module}'
                     for b in type_bindings(root / LIB / module, t)}

    def used(key: str) -> bool:
        return key.lower() in (bindings if '%' in key else names)

    out = [f'examples: `{k}` ({why}) is used by no program of {EXAMPLES_SRC} and is not in EXAMPLES_EXEMPT'
           for k, why in required.items() if k not in EXAMPLES_EXEMPT and not used(k)]
    out += [f'examples: EXAMPLES_EXEMPT names `{k}`, which is neither exported nor a public binding: drop it'
            for k in EXAMPLES_EXEMPT if k not in required]
    out += [f'examples: EXAMPLES_EXEMPT names `{k}`, which {EXAMPLES_SRC} now uses: drop its exemption'
            for k in EXAMPLES_EXEMPT if k in required and used(k)]
    return out


# --pages: the page types of the site (issue #7, G2), by the site path that serves each
PAGE_TYPES = {
    'About': '/guide/',
    'Installation': '/guide/installation',
    'Quick start': '/guide/quickstart',
    'Gallery': '/guide/gallery',
    'License': '/guide/license',
    'Reference': '/reference/',
    'Changelog': '/guide/changelog',
    'Contributing': '/guide/contributing',
}


def sidebar_links(root: Path) -> list[str]:
    """The site paths the `'/'` sidebar of config.mts links: the `link:` entries of its array, up to the bracket
    that closes it (quoted strings skipped)."""
    text = (root / CONFIG).read_text()
    m = re.search(r"""(?m)^\s*['"]/['"]\s*:\s*\[""", text)
    if m is None:
        return []
    depth, quote, end = 0, '', len(text)
    for i in range(m.end() - 1, len(text)):
        c = text[i]
        if quote:
            quote = '' if c == quote and text[i - 1] != '\\' else quote
        elif c in '\'"`':
            quote = c
        elif c == '[':
            depth += 1
        elif c == ']':
            depth -= 1
            if depth == 0:
                end = i
                break
    return [site_path(t) for t in re.findall(r"""\blink:\s*['"]([^'"]+)['"]""", text[m.end():end])]


def check_pages(root: Path) -> list[str]:
    links = set(sidebar_links(root))
    out = []
    for name, path in PAGE_TYPES.items():
        if not is_page(root, path):
            out.append(f'pages: the {name} page {path} does not exist (no docs{site_path(path)}.md nor '
                       f'docs{site_path(path)}/index.md)')
        elif site_path(path) not in links:
            out.append(f"pages: the {name} page {path} is not in the '/' sidebar of {CONFIG}")
    return out


# the default checks, run without options: name -> check
CHECKS: dict[str, Callable[[Path], list[str]]] = {
    'prose': check_prose,
    'exports': check_exports,
    'fpm': check_fpm,
    'backends': check_backends,
    'figures': check_figures,
    'license': check_license,
    'install': check_install,
}
# the checks run only on their option
OPTIONAL_CHECKS: dict[str, Callable[[Path], list[str]]] = {
    'redirects': check_redirects,
    'walk': check_walk,
    'about': check_about,
    'facts': check_facts,
    'examples': check_examples,
    'pages': check_pages,
}


def run(root: Path, checks: dict[str, Callable[[Path], list[str]]]) -> list[str]:
    return [f for check in checks.values() for f in check(root)]


# the files the checks read, copied by the self-test
SELF_TEST_FILES = ('src/lib', 'src/tests', 'scripts/mutation_test.py', 'fpm.toml', 'fobos', *PROSE_PAGES,
                   *EXPORT_DIRS, *CASE_DIRS, 'docs', REDIRECTS, CONFIG, CITATION, FACTS_JSON, EXAMPLES_OUT,
                   CATALOGUE_SRC, EXAMPLES_SRC)


def _pages_only(directory: str, names: list[str]) -> set[str]:
    """copytree's ignore for docs/: the pages and the theme's sources, no build products, assets or packages."""
    return {n for n in names if n in (*NOT_PAGES, 'api') or
            (Path(directory, n).is_file() and not n.endswith(('.md', '.ts', '.mts')))}


# the synthetic built site of the --walk self-test: its pages in sidebar order, each Next link to the following one
WALK_SITE = ('/guide/', '/guide/a', '/tutorial/', '/tutorial/b', '/guide/z')


def _fake_site(root: Path, nexts: dict[str, str | None] | None = None) -> None:
    """Write WALK_SITE as VitePress renders it (a VPSidebar aside, a pager-link next anchor) into root's dist;
    nexts overrides a page's Next link (None: no link)."""
    base = re.search(r"""\bbase:\s*['"]([^'"]+)['"]""", (root / CONFIG).read_text()).group(1)
    href = {p: base + p.lstrip('/') + ('' if p.endswith('/') else '.html') for p in WALK_SITE}
    aside = '<aside class="VPSidebar" data-v-1>' + ''.join(f'<a class="VPLink link link" href="{href[p]}">x</a>'
                                                          for p in WALK_SITE) + '</aside>'
    dist = root / DIST
    shutil.rmtree(dist, ignore_errors=True)
    for i, page in enumerate(WALK_SITE):
        nxt = (nexts or {}).get(page, WALK_SITE[i + 1] if i + 1 < len(WALK_SITE) else None)
        pager = f'<a class="VPLink link pager-link next" href="{href[nxt]}" data-v-2>Next</a>' if nxt else ''
        out = built_page(dist, href[page], base)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(f'<html><body>{aside}<main>{page}</main>{pager}</body></html>')


def vitepress_slug(heading: str) -> str:
    """The id VitePress gives a heading (its slugify: accents and the punctuation of its set become '-', lower case;
    an en dash is not in the set and stays)."""
    s = unicodedata.normalize('NFKD', heading)
    s = re.sub(r'[\u0300-\u036F\u0000-\u001f]', '', s)
    s = re.sub(r"""[\s~`!@#$%^&*()\-_+=\[\]{}|\\;:"'\u201c\u201d\u2018\u2019<>,.?/]+""", '-', s)
    s = re.sub(r'-{2,}', '-', s)
    s = re.sub(r'^(\d)', r'_\1', s)
    return s.strip('-').lower()


def _fake_reference(root: Path) -> None:
    """Write the built pages of docs/reference/ into root's dist, each with the ids of its headings (VitePress's
    slug, or an explicit {#id}), for the --about self-test."""
    for md in sorted((root / 'docs' / REFERENCE.strip('/')).glob('*.md')):
        ids = []
        for h in re.findall(r'(?m)^#{1,6}\s+(.+?)\s*$', md.read_text()):
            custom = re.search(r'\{#([^}]+)\}\s*$', h)
            ids.append(custom.group(1) if custom else vitepress_slug(re.sub(r'`', '', h)))
        rel = REFERENCE.strip('/') + ('/index.html' if md.stem == 'index' else f'/{md.stem}.html')
        out = root / DIST / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text('<html><body>' + ''.join(f'<h2 id="{i}">x</h2>' for i in ids) + '</body></html>')


def _edit(path: Path, old: str, new: str, count: int = 1) -> None:
    text = path.read_text()
    if old not in text:
        raise SystemExit(f'self-test: anchor {old!r} not in {path}')
    path.write_text(text.replace(old, new, count))


def _append(path: Path, text: str) -> None:
    path.write_text(path.read_text() + text)


def _edit_re(path: Path, pattern: str, new: str | Callable[[re.Match], str]) -> None:
    text, n = re.subn(pattern, new, path.read_text(), count=1)
    if not n:
        raise SystemExit(f'self-test: pattern {pattern!r} not in {path}')
    path.write_text(text)


def _edit_json(root: Path, change: Callable[[dict], object]) -> None:
    """Change facts.json in place (the self-test's planted facts)."""
    path = root / FACTS_JSON
    fx = json.loads(path.read_text())
    change(fx)
    path.write_text(json.dumps(fx, ensure_ascii=False))


def _scheme(fx: dict, name: str) -> dict:
    return next(s for s in fx['schemes'] if s['name'] == name)


def _insert_about_item(root: Path, item: str) -> None:
    """Add an item at the head of the About page's "What it has" list."""
    _edit_re(root / ABOUT, rf'(?m)^(##\s+{re.escape(ABOUT_LIST)}[ \t]*\n\n)', lambda m: m.group(1) + item + '\n')


def _plant_mode(root: Path) -> None:
    """A new mode and a new varset in the fobos, each also in its table of the Installation page: correct."""
    _edit(root / 'fobos', 'modes = static-gnu ', 'modes = static-planted static-gnu ')
    _append(root / 'fobos', '\n[static-planted]\nhelp = Planted\ntemplate = template-lib-static template-gnu\n'
            '\n[varset:cc100]\n$GPU_CC = cc100\n')
    _edit_re(root / INSTALL_PAGE, r'(?m)^(\| `static-gnu` \|.*\n)', lambda m: m.group(1) + '| `static-planted` | Planted |\n')
    _edit_re(root / INSTALL_PAGE, r'(?m)^(\| `cc80` \|.*\n)', lambda m: m.group(1) + '| `cc100` | planted |\n')


def _plant_binding(root: Path) -> None:
    """A public type-bound procedure of the stepper that no example calls (--examples)."""
    _edit(root / LIB / 'selah_stepper.F90', '      procedure, pass(self) :: stage_state_is_q\n',
          '      procedure, pass(self) :: stage_state_is_q\n      procedure, pass(self) :: planted_binding\n')


def self_test(src: Path) -> int:
    """Plant each kind of stale fact in a scratch copy: each must add a finding; each correct statement none."""
    f = facts(src)
    prog = test_programs(src)[0]
    # a program device.md does not record (a hard-coded name goes stale when a device run records it)
    recorded = set(re.findall(r'\b(selah_\w+)', (src / DEVICE_PAGE).read_text()))
    host_only = next(p for p in test_programs(src) if p not in recorded)
    # a scoped mutation statement of its own: the landing states the scope only when it holds for the latest tag
    fxm = json.loads((src / FACTS_JSON).read_text())
    mut_fx, mut_release = fxm['mutants'], fxm['release']
    mut_scope = 'before' if mut_fx['onPreviousRelease'] == mut_fx['count'] else 'of'
    planted: dict[str, tuple[Callable[[Path], None], bool]] = {
        'prose-programs-digits': (lambda r: _append(r / 'docs/index.md', f'\n{f["programs"] + 4} test programs.\n'),
                                  True),
        'prose-programs-words': (lambda r: _append(r / 'README.md', '\nNinety-nine programs run.\n'), True),
        'prose-rk': (lambda r: _append(r / 'docs/guide/index.md', f'\n{f["rk"] + 1} Runge\u2013Kutta\nschemes.\n'),
                     True),
        'prose-splittings': (lambda r: _append(r / 'README.md', '\nthree splittings\n'), True),
        'prose-forms': (lambda r: _append(r / 'docs/guide/index.md', '\nin ten storage\n  forms\n'), True),
        'prose-mutants': (lambda r: _append(r / 'docs/verification/regression.md', '\n27 of 27 mutants killed\n'),
                          True),
        # the verification landings' cards (C4, C6): a stale count each, and the right ones
        'prose-card-golden': (lambda r: _append(r / 'docs/verification/index.md',
                                                f'\n<span>{f["golden"] - 288} values pinned in a file</span>\n'), True),
        'prose-card-golden-table': (lambda r: _append(r / 'docs/verification/contracts/index.md',
                                                      '\n| C4 | contract | 15168 values, written once |\n'), True),
        'prose-card-defects': (lambda r: _append(r / 'docs/verification/contracts/index.md',
                                                 f'\n| C6 | contract | {f["mutants"] - 58} deliberate defects |\n'),
                               True),
        'prose-card-correct': (lambda r: _append(r / 'docs/verification/index.md',
                                                 f'\n{f["golden"]} values pinned, {f["mutants"]} deliberate defects\n'),
                               False),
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
            f'| ID | Backends | Figure | Program |\n|---|---|---|---|\n| X1 | CPU; GPU (A30) | no | `{host_only}` |\n'),
            True),
        'gpu-claim-no-program': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Backends | Figure | Program |\n|---|---|---|---|\n| X1 | GPU | no | every program |\n'), True),
        'no-backends-column': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Figure | Program |\n|---|---|---|\n| X1 | no | `selah_test_kinds` |\n'), True),
        # figures: Figure = yes with no image, = no with one, an image with no dark twin, an image that does not exist
        'figures-yes-no-image': (lambda r: _edit(r / CASE_DIRS[2] / 'forms.md', '![Forms](/verification/forms.png)',
                                                 'Forms: see the table.'), True),
        'figures-no-with-image': (lambda r: _append(r / CASE_DIRS[2] / 'golden.md',
                                                    '\n![Forms](/verification/forms.png)\n'), True),
        'figures-no-dark-twin': (lambda r: (r / PUBLIC / 'verification/forms-dark.png').unlink(), True),
        'figures-missing-image': (lambda r: _append(r / CASE_DIRS[2] / 'forms.md',
                                                    '\n<img src="/verification/planted.png" alt="planted">\n'), True),
        'license-file-unlisted': (lambda r: (r / 'LICENSE.apache.md').write_text('Apache License\n'), True),
        'license-row-no-spdx': (lambda r: _edit(r / LICENSE_PAGE, '| MIT | [LICENSE.mit.md]', '|  | [LICENSE.mit.md]'),
                                True),
        'license-spdx-not-in-fpm': (lambda r: _edit(r / 'fpm.toml', ' OR MIT"', ' OR Apache-2.0"'), True),
        # install: the page's mode and varset tables against fobis build --lmodes (or the fobos when FoBiS is absent)
        'install-mode-missing': (lambda r: _edit_re(r / INSTALL_PAGE, r'(?m)^\| `tests-gnu-omp` \|.*\n', ''), True),
        'install-mode-extra': (lambda r: _edit_re(r / INSTALL_PAGE, r'(?m)^(\| `static-gnu` \|.*\n)',
                                                  lambda m: m.group(1) + '| `static-planted` | Planted |\n'), True),
        'install-help-stale': (lambda r: _edit(r / INSTALL_PAGE, '| Static library, gfortran, optimised |',
                                               '| Static library, gfortran, debug |'), True),
        'install-varset-extra': (lambda r: _edit_re(r / INSTALL_PAGE, r'(?m)^(\| `cc80` \|.*\n)',
                                                    lambda m: m.group(1) + '| `cc75` | planted |\n'), True),
        'install-varset-missing': (lambda r: _append(r / 'fobos', '\n[varset:cc100]\n$GPU_CC = cc100\n'), True),
        'install-fallback-mode-missing': (lambda r: _edit_re(r / INSTALL_PAGE, r'(?m)^\| `tests-gnu-omp` \|.*\n',
                                                             ''), True),
        # correct statements: no new finding
        'license-added-everywhere': (lambda r: ((r / 'LICENSE.apache.md').write_text('Apache License\n'),
                                                _append(r / LICENSE_PAGE, '\n| License | SPDX | File |\n|---|---|---|\n'
                                                        '| Apache | `Apache-2.0` | '
                                                        '[LICENSE.apache.md](../../LICENSE.apache.md) |\n'),
                                                _edit(r / 'fpm.toml', ' OR MIT"', ' OR MIT OR Apache-2.0"')), False),
        'correct-counts': (lambda r: _append(r / 'README.md',
                                             f'\n{f["programs"]} test programs, {f["rk"]} Runge\u2013Kutta schemes, '
                                             f'{f["splittings"]} splittings, {f["forms"]} storage forms, '
                                             f'{f["mutants"]} of {f["mutants"]} mutants.\n'), False),
        'install-correct': (lambda r: _plant_mode(r), False),
        'figures-correct': (lambda r: (_edit(r / CASE_DIRS[2] / 'golden.md', '| no | `selah_test_golden`,',
                                             '| yes | `selah_test_golden`,'),
                                       _append(r / CASE_DIRS[2] / 'golden.md',
                                               '\n![Forms](/verification/forms.png)\n\n'
                                               '[a linked figure, not an embed](/verification/planted.png)\n')), False),
        'install-fallback-correct': (lambda r: _plant_mode(r), False),
        'gpu-claim-recorded': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Backends | Figure | Program |\n|---|---|---|---|\n| X1 | GPU (A30) | no | `selah_test_kinds`, '
            '`selah_test_device_kernels` |\n'), False),
        # (the program count moves, so only the fpm findings are compared)
        'xfail-not-in-fpm': (lambda r: (r / TESTS / 'selah_test_xfail_planted.F90').write_text(
            'program selah_test_xfail_planted\nendprogram selah_test_xfail_planted\n'), False),
        # --redirects: a moved page still there, a redirect to nowhere, links to an old path (absolute, relative)
        'redirect-shadowed': (lambda r: (r / 'docs/guide/stepper.md').write_text('# Stepper\n'), True),
        'redirect-to-no-page': (lambda r: _edit(r / REDIRECTS, "  '/guide/api':",
                                                "  '/guide/planted': '/reference/planted',\n  '/guide/api':"), True),
        'link-to-old-path': (lambda r: _append(r / 'docs/index.md', '\n[Stepper](/guide/stepper#leapfrog)\n'), True),
        'relative-link-to-old-path': (lambda r: _append(r / 'docs/guide/index.md', '\n[Kernels](./kernels)\n'), True),
        'link-to-new-path': (lambda r: _append(r / 'docs/guide/index.md', '\n[Stepper](/reference/stepper#leapfrog), '
                                               '[Schemes](../reference/schemes)\n'), False),
        # --walk, on the synthetic site of the base copy: a chain cut short, a page skipped, a cycle, a page in no sidebar
        'walk-chain-broken': (lambda r: _fake_site(r, {'/tutorial/': None}), True),
        'walk-skips-page': (lambda r: _fake_site(r, {'/guide/': '/tutorial/'}), True),
        'walk-cycle': (lambda r: _fake_site(r, {'/tutorial/b': '/guide/a'}), True),
        'walk-out-of-order': (lambda r: _fake_site(r, {'/guide/': '/tutorial/', '/tutorial/': '/guide/a',
                                                       '/guide/a': '/tutorial/b'}), True),
        'walk-orphan-page': (lambda r: (_fake_site(r), (r / DIST / 'tutorial/planted.html').write_text(
            '<html><body><main>planted</main></body></html>')), True),
        'walk-correct': (lambda r: _fake_site(r), False),
        # --about: an item with no reference link, a link to no page, a link to no anchor, a stale CITATION.cff
        'about-item-no-reference': (lambda r: _insert_about_item(r, '- **Planted**: no link, or [one](/guide/)'),
                                    True),
        'about-link-no-page': (lambda r: _insert_about_item(r, '- **Planted** ([X](/reference/planted))'), True),
        'about-link-no-anchor': (lambda r: _insert_about_item(r, '- **Planted**\n  ([X](/reference/stepper#planted))'),
                                 True),
        'about-citation-stale': (lambda r: _edit_re(r / CITATION, r'(?m)^version:.*$', 'version: "0.0.1"'), True),
        'about-bibtex-stale': (lambda r: _edit_re(r / ABOUT, r'(?m)^(\s*version\s*=\s*)\{[^}]*\}', r'\1{0.0.1}'),
                               True),
        'about-correct': (lambda r: _insert_about_item(r, '- **Planted**: relative\n'
                                                       '  ([masks](../reference/stepper#masks)), '
                                                       'no anchor ([precision](/reference/precision))'), False),
        # --facts: a wrong count, a wrong bound and a wrong job in facts.json; a source moved under a stale fact; and,
        # correct, a bound changed in the source and in facts.json alike
        'facts-wrong-count': (lambda r: _edit_json(r, lambda f: f['programs'].update(total=f['programs']['total'] + 1)),
                              True),
        'facts-wrong-bound': (lambda r: _edit_json(r, lambda f: _scheme(f, 'ssp-33').update(imag=1.8)), True),
        'facts-wrong-job': (lambda r: _edit_json(r, lambda f: f['runs']['toolchains'][1]['cells']['gpu'][0].update(
            where='medooza job 1370966')), True),
        'facts-wrong-of': (lambda r: _edit_json(r, lambda f: f['runs']['toolchains'][0]['cells']['r4'][0].update(
            passed=99, of=99)), True),
        'facts-source-moved': (lambda r: _edit(r / STABILITY_TABLE, '| `ssp-33` | 3 | 3 | 3 | -2.512745 | 1.732051 |',
                                               '| `ssp-33` | 3 | 3 | 3 | -2.512745 | 1.832051 |'), True),
        'facts-correct': (lambda r: (_edit(r / STABILITY_TABLE, '| `ssp-33` | 3 | 3 | 3 | -2.512745 | 1.732051 |',
                                           '| `ssp-33` | 3 | 3 | 3 | -2.512745 | 1.832051 |'),
                                     _edit_json(r, lambda f: _scheme(f, 'ssp-33').update(imag=1.832051))), False),
        # --facts, the landing page and the README (check_landing): a number no rule covers, and wrong facts of
        # each kind; correct, one statement per rule
        'facts-landing-uncovered': (lambda r: _append(r / 'docs/index.md', '\nIt runs 12 times faster.\n'), True),
        'facts-landing-gpu': (lambda r: _append(r / 'README.md', '\nIt passes on an NVIDIA V100.\n'), True),
        # README lists the schemes as bullets (no number): a scheme table, if one comes back, is checked cell by cell
        'facts-landing-table': (lambda r: _append(r / 'README.md', '\n| Runge–Kutta | Name | Stages | Order | Storage '
                                                  'forms | Source |\n|---|---|---|---|---|---|\n| `SCHEME_RK4` | `rk4` '
                                                  '| 4 | 4 | Butcher (4) | Kutta (1901) |\n'), True),
        'facts-landing-source': (lambda r: _append(r / 'README.md', '\n| Runge–Kutta | Name | Stages | Order | Storage '
                                                   'forms | Source |\n|---|---|---|---|---|---|\n| `SCHEME_RK4` | '
                                                   '`rk4` | 4 | 4 | Butcher (5) | Kutta (1902) |\n'), True),
        'facts-landing-table-correct': (lambda r: _append(r / 'README.md', '\n| Runge–Kutta | Name | Stages | Order | '
                                                          'Storage forms | Source |\n|---|---|---|---|---|---|\n| '
                                                          '`SCHEME_RK4` | `rk4` | 4 | 4 | Butcher (5) | Kutta (1901) |\n'),
                                        False),
        'facts-landing-golden': (lambda r: _edit_re(r / 'docs/index.md', r'golden file of \d+ values',
                                                    'golden file of 1313 values'), True),
        'facts-landing-mutants': (lambda r: _edit_re(r / 'docs/index.md', r'\d+ of (\d+) mutants',
                                                     lambda m: f'27 of {m.group(1)} mutants'), True),
        'facts-landing-release': (lambda r: _append(r / 'docs/index.md', f'\nThe runs killed {mut_fx["killed"]} of '
                                                    f'{mut_fx["count"]} mutants on the code {mut_scope} v0.9.0.\n'), True),
        'facts-landing-mutant-scope': (lambda r: _append(r / 'docs/index.md', f'\nThe runs killed {mut_fx["killed"]} of '
                                                         f'{mut_fx["count"]} mutants on the code '
                                                         f'{"of" if mut_scope == "before" else "before"} {mut_release}.\n'), True),
        'facts-landing-rank': (lambda r: _edit(r / 'docs/index.md', 'rank 1 to 5', 'rank 1 to 6'), True),
        # the registers of the low-storage forms (#14): a count the forms do not take
        'facts-landing-registers': (lambda r: _edit(r / 'README.md', '4 or 5 for the Kennedy–Carpenter–Lewis pairs',
                                                    '4 or 6 for the Kennedy–Carpenter–Lewis pairs'), True),
        'facts-landing-half': (lambda r: _edit(r / 'README.md', 'with half the residual', 'with a third the residual'),
                               True),
        'facts-landing-psalms': (lambda r: _edit_re(r / 'README.md', r'\d+ times in the Psalms', '72 times in the Psalms'),
                                 True),
        'facts-landing-correct': (lambda r: _append(r / 'docs/index.md', '\nSSP(3,3) runs in 2 registers, LSRK(5,4) in '
                                                    f'two; {f["regular"]} tests and {f["xfail"]} expected failures; on '
                                                    'an RTX 4070; BSD 3-Clause, LICENSE.mit.md; three compilers; two '
                                                    'layouts; rk4, Blanes\u2013Moan S6 and S10, Williamson 2N.\n'),
                                  False),
        # --examples: an exported name no example uses, one named in a comment and a string only, a public binding no
        # example calls, one called on a variable of the other type; as correct, both used, and a stale exemption
        'examples-unused-export': (lambda r: _edit(r / LIB / 'selah.F90', 'public :: stepper\n',
                                                   'public :: stepper\npublic :: planted_export_name\n'), True),
        'examples-comment-string-only': (lambda r: (_edit(r / LIB / 'selah.F90', 'public :: stepper\n',
                                                          'public :: stepper\npublic :: planted_export_name\n'),
                                                    (r / EXAMPLES_SRC / 'planted.F90').write_text(
                                                        'program planted\n! planted_export_name\nprint *, '
                                                        '"planted_export_name", \'planted_export_name\'\n'
                                                        'endprogram planted\n')), True),
        'examples-unused-binding': (lambda r: _plant_binding(r), True),
        'examples-binding-other-type': (lambda r: (_plant_binding(r), (r / EXAMPLES_SRC / 'planted.F90').write_text(
            'program planted\nuse selah\ntype(additive_splitting) :: st\ncall st%planted_binding()\n'
            'endprogram planted\n')), True),
        'examples-stale-exemption': (lambda r: _edit(r / LIB / 'selah.F90', 'public :: I4P, I8P, R4P, R8P, R_P',
                                                     'public :: I4P, I8P, R8P, R_P'), True),
        'examples-kind-suffix': (lambda r: (_edit(r / LIB / 'selah.F90', 'public :: stepper\n',
                                                  'public :: stepper\npublic :: planted_kind\n'),
                                            (r / EXAMPLES_SRC / 'planted.F90').write_text(
                                                'program planted\nprint *, 1.5e-3_planted_kind\nendprogram planted\n')),
                                 False),
        'examples-correct': (lambda r: (_edit(r / LIB / 'selah.F90', 'public :: stepper\n',
                                              'public :: stepper\npublic :: planted_export_name\n'),
                                        _plant_binding(r), (r / EXAMPLES_SRC / 'planted.F90').write_text(
            'program planted\nuse selah\ntype(stepper) :: sa, sb(2)\ncall sb(1) % planted_binding( &\n'
            '  planted_export_name)\nendprogram planted\n')), False),
        # --pages: a page type with no page, one the sidebar does not link; as correct, an entry moved to another group
        'pages-missing-type': (lambda r: (r / 'docs/guide/gallery.md').unlink(), True),
        'pages-not-in-sidebar': (lambda r: _edit_re(r / CONFIG, r"(?m)^.*\{ text: 'Changelog',.*\n", ''), True),
        'pages-moved-in-sidebar': (lambda r: (_edit_re(r / CONFIG, r"(?m)^.*\{ text: 'Contributing',.*\n", ''),
                                              _edit_re(r / CONFIG, r"(?m)^(.*\{ text: 'License',.*\n)",
                                                       lambda m: m.group(1) + "          { text: 'Contributing', "
                                                       "link: '/guide/contributing' },\n")), False),
    }
    only = {'xfail-not-in-fpm': 'fpm:'}
    redirects, walk, about = {'redirects': check_redirects}, {'walk': check_walk}, {'about': check_about}
    facts_check, examples, pages = {'facts': check_facts}, {'examples': check_examples}, {'pages': check_pages}
    checks_of = {n: redirects for n in planted if n.startswith(('redirect', 'link', 'relative'))}
    checks_of |= {n: walk for n in planted if n.startswith('walk')}
    checks_of |= {n: about for n in planted if n.startswith('about')}
    checks_of |= {n: facts_check for n in planted if n.startswith('facts')}
    checks_of |= {n: examples for n in planted if n.startswith('examples')}
    checks_of |= {n: pages for n in planted if n.startswith('pages')}
    fallback = {'install': functools.partial(check_install, use_fobis=False)}  # FoBiS absent: the fobos parsed
    checks_of |= {n: fallback for n in planted if n.startswith('install-fallback')}
    global TAG_REPO
    TAG_REPO = src  # the scratch copy has no .git: the tags are the source's
    bad = 0
    with tempfile.TemporaryDirectory() as d:
        base = Path(d) / 'base'
        for rel in SELF_TEST_FILES:
            s, t = src / rel, base / rel
            if rel == 'docs':
                shutil.copytree(s, t, ignore=_pages_only, dirs_exist_ok=True)
            elif s.is_dir():
                shutil.copytree(s, t, ignore=shutil.ignore_patterns('*.mod', '*.o'), dirs_exist_ok=True)
            elif s.is_file():
                t.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(s, t)
        for lic in src.glob('LICENSE.*.md'):  # the root's license files (check_license)
            shutil.copy2(lic, base / lic.name)
        for png in (src / PUBLIC).rglob('*.png'):  # the figures the pages embed (check_figures), as empty files
            (base / png.relative_to(src)).parent.mkdir(parents=True, exist_ok=True)
            (base / png.relative_to(src)).touch()
        _fake_site(base)
        _fake_reference(base)
        before = {id(c): set(run(base, c)) for c in (CHECKS, redirects, walk, about, fallback, facts_check,
                                                     examples, pages)}
        for name, (plant, expect) in planted.items():
            tree = Path(d) / name
            shutil.copytree(base, tree)
            plant(tree)
            checks = checks_of.get(name, CHECKS)
            new = sorted(x for x in set(run(tree, checks)) - before[id(checks)] if x.startswith(only.get(name, '')))
            ok = bool(new) == expect
            bad += not ok
            print(f'self-test {name:26s} new findings {len(new)} (expected {"> 0" if expect else "0"}): '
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
    ap.add_argument('--write', action='store_true', help='with --facts: regenerate the derivable keys of facts.json')
    args = ap.parse_args()
    root = Path(args.root)
    if args.self_test:
        return self_test(root)
    if args.write:
        if not args.facts:
            ap.error('--write goes with --facts')
        write_facts(root)
    chosen = {k: c for k, c in OPTIONAL_CHECKS.items() if getattr(args, k.replace('-', '_'))}
    f = facts(root)
    print(f'facts: {f["programs"]} test programs ({f["regular"]} regular, {f["xfail"]} xfail); schemes: {f["rk"]} '
          f'Runge-Kutta, {f["splittings"]} splittings, {f["leapfrog"]} leapfrog, {f["additive"]} additive; '
          f'{f["forms"]} storage forms; {f["mutants"]} mutants')
    findings = run(root, chosen or CHECKS)
    if 'examples' in chosen:  # the names no example needs to use, each with its reason
        print(f'examples: {len(EXAMPLES_EXEMPT)} exempt (EXAMPLES_EXEMPT):')
        for name, why in EXAMPLES_EXEMPT.items():
            print(f'    {name}: {why}')
    for line in findings:
        print(line)
    print(f'check_docs: {len(findings)} finding(s)')
    return 1 if findings else 0


if __name__ == '__main__':
    sys.exit(main())
