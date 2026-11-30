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

`--self-test` plants each kind of stale fact in a scratch copy of the files the checks read (a wrong count in a page,
a new storage form, a new test program, an unnamed export, a missing fpm entry, a GPU claim with no recorded run, a
dropped mutant, a license file the License page does not list, a row with no SPDX id, an id fpm.toml does not name;
for install a mode missing from the page (with FoBiS and with the fobos parsed), a mode the fobos lacks, a stale help
text, a varset the fobos lacks and one the page lacks, and as correct statements a mode and a varset added to both;
for --redirects a redirected path that is still a page, a redirect to no page, a link to an old path,
absolute or relative; for --walk, on a small synthetic built site, a broken chain, a skipped page, a cycle and an
order other than the sidebar's; for --about, on built reference pages synthesised with VitePress's slug rule, an
item with no reference link, a link to no page, a link to no anchor and a CITATION.cff version that is not the
latest tag) and requires a new finding for each, and no new finding for the correct statements it also plants.

Extension point: a later check (--facts, --pages of issue #7) is a function `(root) -> list of
findings` registered in OPTIONAL_CHECKS under its option name; main() adds the option and runs it when given.

Usage: python3 scripts/check_docs.py [--root DIR] [--self-test] [--redirects] [--walk] [--about]
       (exit status 1 on a finding)
"""

from __future__ import annotations

import argparse
import ast
import configparser
import fnmatch
import functools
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
CASE_DIRS = ('docs/verification/accuracy', 'docs/verification/properties', 'docs/verification/contracts')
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


# the default checks, run without options: name -> check
CHECKS: dict[str, Callable[[Path], list[str]]] = {
    'prose': check_prose,
    'exports': check_exports,
    'fpm': check_fpm,
    'backends': check_backends,
    'license': check_license,
    'install': check_install,
}
# the checks run only on their option (--facts, --pages: later steps of issue #7)
OPTIONAL_CHECKS: dict[str, Callable[[Path], list[str]]] = {
    'redirects': check_redirects,
    'walk': check_walk,
    'about': check_about,
}


def run(root: Path, checks: dict[str, Callable[[Path], list[str]]]) -> list[str]:
    return [f for check in checks.values() for f in check(root)]


# the files the checks read, copied by the self-test
SELF_TEST_FILES = ('src/lib', 'src/tests', 'scripts/mutation_test.py', 'fpm.toml', 'fobos', *PROSE_PAGES,
                   *EXPORT_DIRS, *CASE_DIRS, 'docs', REDIRECTS, CONFIG, CITATION)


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


def self_test(src: Path) -> int:
    """Plant each kind of stale fact in a scratch copy: each must add a finding; each correct statement none."""
    f = facts(src)
    prog = test_programs(src)[0]
    # a program device.md does not record (a hard-coded name goes stale when a device run records it)
    recorded = set(re.findall(r'\b(selah_\w+)', (src / DEVICE_PAGE).read_text()))
    host_only = next(p for p in test_programs(src) if p not in recorded)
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
            f'| ID | Backends | Program |\n|---|---|---|\n| X1 | CPU; GPU (A30) | `{host_only}` |\n'), True),
        'gpu-claim-no-program': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Backends | Program |\n|---|---|---|\n| X1 | GPU | every program |\n'), True),
        'no-backends-column': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Program |\n|---|---|\n| X1 | `selah_test_kinds` |\n'), True),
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
        'install-fallback-correct': (lambda r: _plant_mode(r), False),
        'gpu-claim-recorded': (lambda r: (r / CASE_DIRS[0] / 'planted.md').write_text(
            '| ID | Backends | Program |\n|---|---|---|\n| X1 | GPU (A30) | `selah_test_kinds`, '
            '`selah_test_device_kernels` |\n'), False),
        # (the program count moves, so only the fpm findings are compared)
        'xfail-not-in-fpm': (lambda r: (r / TESTS / 'selah_test_xfail_planted.F90').write_text(
            'program selah_test_xfail_planted\nendprogram selah_test_xfail_planted\n'), False),
        # --redirects: a moved page still there, a redirect to nowhere, links to an old path (absolute, relative)
        'redirect-shadowed': (lambda r: (r / 'docs/guide/stepper.md').write_text('# Stepper\n'), True),
        'redirect-to-no-page': (lambda r: _edit(r / REDIRECTS, "  '/guide/api':",
                                                "  '/guide/planted': '/reference/planted',\n  '/guide/api':"), True),
        'link-to-old-path': (lambda r: _append(r / 'docs/index.md', '\n[Stepper](/guide/stepper#leapfrog)\n'), True),
        'relative-link-to-old-path': (lambda r: _append(r / 'docs/guide/index.md', '\n[Schemes](./schemes)\n'), True),
        'link-to-new-path': (lambda r: _append(r / 'docs/guide/index.md', '\n[Stepper](/reference/stepper#leapfrog), '
                                               '[Schemes](../reference/schemes)\n'), False),
        # --walk, on the synthetic site of the base copy: a chain cut short, a page skipped, a cycle
        'walk-chain-broken': (lambda r: _fake_site(r, {'/tutorial/': None}), True),
        'walk-skips-page': (lambda r: _fake_site(r, {'/guide/': '/tutorial/'}), True),
        'walk-cycle': (lambda r: _fake_site(r, {'/tutorial/b': '/guide/a'}), True),
        'walk-out-of-order': (lambda r: _fake_site(r, {'/guide/': '/tutorial/', '/tutorial/': '/guide/a',
                                                       '/guide/a': '/tutorial/b'}), True),
        'walk-correct': (lambda r: _fake_site(r), False),
        # --about: an item with no reference link, a link to no page, a link to no anchor, a stale CITATION.cff
        'about-item-no-reference': (lambda r: _insert_about_item(r, '- **Planted**: no link, or [one](/guide/)'),
                                    True),
        'about-link-no-page': (lambda r: _insert_about_item(r, '- **Planted** ([X](/reference/planted))'), True),
        'about-link-no-anchor': (lambda r: _insert_about_item(r, '- **Planted**\n  ([X](/reference/stepper#planted))'),
                                 True),
        'about-citation-stale': (lambda r: _edit_re(r / CITATION, r'(?m)^version:.*$', 'version: "0.0.1"'), True),
        'about-correct': (lambda r: _insert_about_item(r, '- **Planted**: relative\n'
                                                       '  ([masks](../reference/stepper#masks)), '
                                                       'no anchor ([precision](/reference/precision))'), False),
    }
    only = {'xfail-not-in-fpm': 'fpm:'}
    redirects, walk, about = {'redirects': check_redirects}, {'walk': check_walk}, {'about': check_about}
    checks_of = {n: redirects for n in planted if n.startswith(('redirect', 'link', 'relative'))}
    checks_of |= {n: walk for n in planted if n.startswith('walk')}
    checks_of |= {n: about for n in planted if n.startswith('about')}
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
        _fake_site(base)
        _fake_reference(base)
        before = {id(c): set(run(base, c)) for c in (CHECKS, redirects, walk, about, fallback)}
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
