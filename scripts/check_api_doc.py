#!/usr/bin/env python3
"""Check that the generated API reference lists every name the facade module src/lib/selah.F90 exports.

Why: `use selah` is the whole API, and its generated page (docs/api/src/lib/selah.md, written by formal: run
`npm run docs:api` in docs/ first) must list each exported name under Re-exports; a formal that dropped one would leave
it invisible to users. Exit status 1, with the missing names, if any.

Also checks that the catalogue pages name every time integrator SELAH has: docs/ford.md (the API overview) every
exported SCHEME_* constant; README.md, docs/reference/schemes.md, docs/guide/schemes.md and docs/guide/sources.md
(CATALOGUE_PAGES: the sources page names every scheme next to the work it comes from) every scheme, each by its
constant or by its name (`ssp-54`), the fixed lists without a constant too (MAGNUS_SCHEMES, NYSTROM_SCHEMES, read from
their modules), and every family whose members are numbered (`ab-<k>`, `bdf-<k>`, ...: the token PATTERN_FAMILIES
gives, its source checked to exist). A scheme or a family added to the library and to no page
fails the check; so does a scheme no page of docs/verification names (the test or the case that verifies it).
docs/index.md listed the constants until the docs refactor of #7 moved the catalogue to the reference.

Usage: python3 scripts/check_api_doc.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
names = []
for line in (root / 'src/lib/selah.F90').read_text().splitlines():
    m = re.match(r'\s*public\s*::\s*(.*)', line)
    if m:
        names += [n.strip() for n in m.group(1).split(',') if n.strip()]
page = root / 'docs/api/src/lib/selah.md'
if not page.is_file():
    print(f'{page.relative_to(root)} not found: run `npm run docs:api` in docs/ first')
    sys.exit(1)
doc = page.read_text()
reexports = doc[doc.index('## Re-exports'):] if '## Re-exports' in doc else ''
missing = [n for n in names if not re.search(r'`' + re.escape(n) + r'`', reexports, re.IGNORECASE)]
print(f'{len(names)} names exported by selah.F90; missing from the Re-exports of {page.relative_to(root)}: '
      f'{missing or "none"}')
status = 1 if missing else 0
# The catalogue pages list the time integrators. The API overview: every exported SCHEME_* constant.
schemes = [n for n in names if n.startswith('SCHEME_') and n != 'SCHEME_NAME_LEN']  # a length, not a scheme
for page in ('docs/ford.md',):
    text = (root / page).read_text()
    absent = [n for n in schemes if f'`{n}`' not in text]
    print(f'{len(schemes)} schemes exported; missing from {page}: {absent or "none"}')
    status |= 1 if absent else 0
# The catalogue pages: every scheme by its constant or its name, the lists without constants, the numbered families.
lib = root / 'src/lib'
source = {f.name: f.read_text() for f in sorted(lib.glob('*.F90'))}  # sorted: the glob's order is the filesystem's
value = {}  # SCHEME_X -> its name, from the parameter statements
for text in source.values():
    for m in re.finditer(r"(?i)\b(SCHEME_\w+)\s*=\s*'([^']+)'", text):
        value[m.group(1).upper()] = m.group(2)
listed = {}  # the fixed lists that have no constants: name -> list
for lst in ('MAGNUS_SCHEMES', 'NYSTROM_SCHEMES', 'DIRK_SCHEMES', 'IMEX_SCHEMES', 'FIRK_SCHEMES'):
    # the file that defines the list, not the first that names it: a comment or a message may write "LIST (..."
    m = next((d for d in (re.search(rf'(?is)\b{lst}\s*\(\s*\d+\s*\)\s*=\s*\[[^:]*::(.*?)\]', t)
                          for t in source.values()) if d), None)
    if not m:
        print(f'{lst} not found in {lib.relative_to(root)}'); status = 1
        continue
    for name in re.findall(r"'([^']+)'", m.group(1)):
        listed[name] = lst
# a numbered family: the token the pages write, and the source that makes its names (a regex over src/lib)
PATTERN_FAMILIES = {'`ab-<k>`': r'function\s+ab_name\b', '`am-<k>`': r'function\s+am_name\b',
                    '`abm-<k>`': r'function\s+abm_name\b', '`bdf-<k>`': r'function\s+bdf_name\b',
                    '`lssp-<s>`': r'function\s+lssp_name\b', '`lssp-<s>-1`': r'function\s+lssp_name\b',
                    '`stormer-<k>`': r'stormer-k', '`cowell-<k>`': r'cowell-k',
                    '`nordsieck_stepper`': r'type\b[^\n]*::\s*nordsieck_stepper\b'}
every = '\n'.join(source.values())
for token, rx in PATTERN_FAMILIES.items():
    if not re.search(rx, every, re.IGNORECASE):
        print(f'PATTERN_FAMILIES: {token} has no source ({rx}): a family removed from the library'); status = 1
CATALOGUE_PAGES = ('README.md', 'docs/reference/schemes.md', 'docs/guide/schemes.md', 'docs/guide/sources.md')
for page in CATALOGUE_PAGES:
    path = root / page
    if not path.is_file():
        print(f'{page}: no such page'); status = 1
        continue
    text = path.read_text()
    absent = [n for n in schemes if f'`{n}`' not in text and f'`{value.get(n.upper(), "?")}`' not in text]
    absent += [n for n in listed if f'`{n}`' not in text]
    absent += [t.strip('`') for t in PATTERN_FAMILIES if t not in text]
    print(f'{len(schemes) + len(listed)} schemes and {len(PATTERN_FAMILIES)} numbered families; missing from '
          f'{page}: {absent or "none"}')
    status |= 1 if absent else 0
# the verification pages, together: every scheme and family named on at least one (the test or the case that verifies
# it), so that a scheme no page says is verified fails
verification = '\n'.join(p.read_text() for p in sorted((root / 'docs/verification').rglob('*.md')))
absent = [n for n in schemes if f'`{n}`' not in verification and f'`{value.get(n.upper(), "?")}`' not in verification]
absent += [n for n in listed if f'`{n}`' not in verification]
absent += [t.strip('`') for t in PATTERN_FAMILIES if t not in verification]
print(f'{len(schemes) + len(listed)} schemes and {len(PATTERN_FAMILIES)} numbered families; named on no verification '
      f'page: {absent or "none"}')
status |= 1 if absent else 0
sys.exit(status)
