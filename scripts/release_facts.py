#!/usr/bin/env python3
"""The facts a release changes, written before the release is tagged (scripts/release_hook.sh, called by release.sh).

A release tag moves facts that check_docs.py derives from the tags: facts.json's `release`, `previousRelease`, the
`new` flag of each verification case (its page not in the previous release's tree), `mutants.onPreviousRelease` (the
mutants whose code the previous release already has), the landing lines that say on which code the mutants were
killed (README.md, docs/index.md), and CITATION.cff's version and date. Unless the release commit carries them, the
Matrix workflow's facts check fails on that very commit (it did for v0.4.0 and v0.4.1).

The values are check_docs.py's own derivations, computed as if the new tag existed (its tag list is given the new tag
first), and written into the files as text: facts.json keeps its formatting (`--facts --write` would reformat its
run records). Afterwards check_docs.py's facts, landing and about checks run the same way, and any finding stops the
hook.

Usage (from the repository root):

    python3 scripts/release_facts.py --check vX.Y.Z   what would change; nothing written; non-zero if it cannot
    python3 scripts/release_facts.py vX.Y.Z           write the files, print their paths (one per line)
"""

from __future__ import annotations

import argparse
import datetime
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'scripts'))
import check_docs as cd  # noqa: E402

MUTANTS_LINE = re.compile(r'\b(\w+(?:-\w+)?)(\s+of\s+)(\w+(?:-\w+)?)(\s+mutants(?:\s+killed)?\s+(?:on|in)\s+the\s+code\s+)'
                          r'(before|of)(\s+)v\d+(?:\.\d+)+')


def version_key(tag: str) -> tuple[int, ...]:
    return tuple(int(x) for x in tag.removeprefix('v').split('.'))


def simulate(new: str) -> list[str]:
    """Make check_docs see the tag `new` as the latest; return the existing tags, newest first."""
    existing = cd._releases(ROOT)
    cd._releases = lambda repo: [new, *existing]  # noqa: ARG005
    cd.latest_tag = lambda repo: new  # noqa: ARG005
    return existing


def edits(new: str) -> dict[Path, str]:
    """The new text of each file the release changes (only those that change)."""
    fpath = ROOT / cd.FACTS_JSON
    text = fpath.read_text()
    hand = json.loads(text)
    d, _ = cd.derive_facts(ROOT, hand)
    out: dict[Path, str] = {}

    def sub(pattern: str, repl: str, s: str) -> str:
        s2, n = re.subn(pattern, repl, s)
        if n != 1:
            raise SystemExit(f'release_facts: {fpath.name}: {pattern!r} matched {n} times, not once')
        return s2

    t = sub(r'"release":\s*"[^"]*"', f'"release": "{d["release"]}"', text)
    t = sub(r'"previousRelease":\s*(?:"[^"]*"|null)', f'"previousRelease": "{d["previousRelease"]}"', t)
    t = sub(r'"onPreviousRelease":\s*\d+', f'"onPreviousRelease": {d["mutants"]["onPreviousRelease"]}', t)
    for case in d['cases']:
        flag = 'true' if case['new'] else 'false'
        t = sub(r'(\{"id":\s*"' + re.escape(case['id']) + r'"[^}]*"new":\s*)(?:true|false)', r'\g<1>' + flag, t)
    json.loads(t)
    if t != text:
        out[fpath] = t

    before = d['mutants']['onPreviousRelease'] == d['mutants']['count']
    for rel in cd.LANDING_PAGES:
        p = ROOT / rel
        s = p.read_text()
        s2 = MUTANTS_LINE.sub(lambda m: f'{m.group(1)}{m.group(2)}{m.group(3)}{m.group(4)}'
                              f'{"before" if before else "of"}{m.group(6)}{new}', s)
        if s2 != s:
            out[p] = s2

    cff = ROOT / cd.CITATION
    s = cff.read_text()
    s2 = re.sub(r'(?m)^(version:\s*)(["\']?)[^"\'\s#]+\2', lambda m: f'{m.group(1)}{m.group(2)}{new.removeprefix("v")}'
                f'{m.group(2)}', s)
    s2 = re.sub(r'(?m)^(date-released:\s*)(["\']?)[^"\'\s#]+\2',
                lambda m: f'{m.group(1)}{m.group(2)}{datetime.date.today().isoformat()}{m.group(2)}', s2)
    if s2 != s:
        out[cff] = s2

    about = ROOT / cd.ABOUT  # its BibTeX entry: version and month, as CITATION.cff's
    s = about.read_text()
    s2 = re.sub(r'(?m)^(\s*version\s*=\s*)\{[^}]*\}', lambda m: f'{m.group(1)}{{{new.removeprefix("v")}}}', s)
    s2 = re.sub(r'(?m)^(\s*month\s*=\s*)\{[^}]*\}', lambda m: f'{m.group(1)}{{{datetime.date.today().month}}}', s2)
    if s2 != s:
        out[about] = s2
    return out


def findings() -> list[str]:
    """check_docs.py's facts, landing and about findings on the files as they now are (the new tag simulated)."""
    fx = json.loads((ROOT / cd.FACTS_JSON).read_text())
    found = cd.check_facts(ROOT) + cd.check_landing(ROOT, fx)
    found += [f for f in cd.check_about(ROOT) if 'CITATION' in f]
    return found


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--check', action='store_true', help='report what would change; write nothing')
    ap.add_argument('tag', help='the new release tag, vX.Y.Z')
    args = ap.parse_args()
    new = args.tag if args.tag.startswith('v') else f'v{args.tag}'
    if not re.fullmatch(r'v\d+\.\d+\.\d+', new):
        print(f'release_facts: {args.tag} is not vX.Y.Z', file=sys.stderr)
        return 1
    existing = simulate(new)
    if new in existing:
        print(f'release_facts: the tag {new} exists', file=sys.stderr)
        return 1
    if existing and version_key(new) <= version_key(existing[0]):
        print(f'release_facts: {new} is not after the latest tag, {existing[0]}', file=sys.stderr)
        return 1
    changes = edits(new)
    if args.check:
        for p in changes:
            print(f'release_facts: would update {p.relative_to(ROOT)}', file=sys.stderr)
        return 0
    for p, text in changes.items():
        p.write_text(text)
    bad = findings()
    if bad:
        print('release_facts: check_docs still finds, with the tag simulated:', file=sys.stderr)
        for f in bad:
            print(f'  {f}', file=sys.stderr)
        return 1
    for p in changes:
        print(p.relative_to(ROOT))
    return 0


if __name__ == '__main__':
    sys.exit(main())
