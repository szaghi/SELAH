#!/usr/bin/env python3
"""Write the Gallery page (docs/guide/gallery.md) from the figures and casts the documentation's pages show.

Why: a figure no page shows is dead weight that still ships, and a gallery written by hand misses the next figure. This
script derives the page from the pages themselves (SELAH issue #7, step 5.2; after SETH's docs/scripts/make_gallery.py),
so the gallery cannot drift from them, and ``--check`` fails on a figure of docs/public that no page shows.

The pages read: docs/**/*.md, less api/, examples/, node_modules/, .vitepress/, public/, the srcExclude globs of
config.mts, the landing page (its strip is drawn from this gallery) and the gallery itself. What a page shows: a
markdown image ``![alt](path)``, an ``<img src>`` (or ``:src="withBase('path')"``), and a ``<video poster>`` or
``<source src>``. A path under docs/public is an item:

- a figure: ``<name>.<ext>``; its dark twin ``<name>-dark.<ext>`` counts with it (the theme swaps it in);
- a cast: ``casts/<name>-light|dark.webm|mp4|png``, the six files of one animation (two themes, two codecs, posters).

Each item is one card. It links the page that shows it: of the pages that do, the first that is not an index page,
lives in the item's home section (the first directory under docs/public; public/guide/ figures belong to guide/ and
reference/), comes first in the sidebar, at the nearest heading above the figure. The card's title is that page's
title (a verification case's title carries its ID: "A5 Linear stability"), with the heading appended unless it is
one every case or chapter has (GENERIC: "Concepts . The box"). Its caption: for a figure, the alt text
when it describes (six words or more), else the first sentence of the italic caption paragraph under the figure, else
the alt text; for a cast, its aria-label. The category is the page's section (CATEGORIES, by longest prefix), in the
order of CATEGORIES; within a category, the sidebar order, then the line on the page. A category with no card is not
rendered.

Not figures, and never cards: the files of EXCLUDED (each with its reason). A figure that no page shows any longer but
is kept on purpose is in RETIRED with its reason, and ``--check`` names it on every run.

``--check`` writes nothing: exit status 1 when a figure or cast of docs/public is shown by no page (or its page is in
no category, or has no caption), when a dark twin has no light figure, when an entry of EXCLUDED or RETIRED is stale
(no such file; a retired figure shown again), or when docs/guide/gallery.md differs from what this script writes.

Usage: python3 scripts/make_gallery.py [--check]
"""

from __future__ import annotations

import argparse
import fnmatch
import html
import re
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'scripts'))
from check_docs import vitepress_slug  # noqa: E402  (VitePress's heading ids, as check_docs.py computes them)

DOCS = ROOT / 'docs'
PUBLIC = DOCS / 'public'
PAGE = DOCS / 'guide' / 'gallery.md'
CONFIG = DOCS / '.vitepress' / 'config.mts'
SKIP_PARTS = {'api', 'examples', 'node_modules', '.vitepress', 'public'}
SKIP_PAGES = {DOCS / 'index.md', PAGE}

# docs/public paths (a trailing / for a directory) that are not figures, with the reason
EXCLUDED: dict[str, str] = {
    'apple-touch-icon.png': "the iOS home-screen icon (config.mts's head), a brand asset",
    'favicon.svg': "the favicon, washi (config.mts's head)",
    'favicon-dark.svg': "the favicon, silver ink (config.mts's head)",
    'favicon-16.png': "the favicon's PNG fallback (config.mts's head)",
    'favicon-32.png': "the favicon's PNG fallback (config.mts's head)",
    'og.png': "the Open Graph card (config.mts's head, og:image; also the GitHub social preview), made by "
              "scripts/og_card.py",
    'logo.svg': 'the hero mark of the landing and About pages, washi (docs/brand/IDENTITY.md)',
    'logo-dark.svg': 'the hero mark, silver ink (docs/brand/IDENTITY.md)',
    'logo-nav.svg': "the navbar mark, washi (config.mts's themeConfig.logo)",
    'logo-nav-dark.svg': "the navbar mark, silver ink (config.mts's themeConfig.logo)",
    'icons/': 'the feature and use-card icons of the landing and About pages, light and -dark (docs/brand/)',
    'avatars/': "the authors' avatars of the landing page",
}
# figures no page shows, kept on purpose: shown by no card, named by every --check
RETIRED: dict[str, str] = {
    'guide/conv-contract.png': 'the stage contract as a static figure, replaced on Concepts (and the Stepper '
                               'reference) by the SelahStageContract infographic (I1); docs/scripts/'
                               'make_convention_figures.py still draws it: delete both, or show it again',
}

# (heading, its group heading or None, the page sections it gathers, its one-line introduction), in page order
CATEGORIES: list[tuple[str, str | None, tuple[str, ...], str]] = [
    ('AMOS Oracles', 'Verification', ('verification/amos', 'verification/methodology'),
     'External-oracle 3-D PDE stage-time orders, 4-grid Roache GCI and cold-plasma particle-pusher verification against AMOS.'),
    ('Accuracy', 'Verification', ('verification/accuracy',),
     'Orders of accuracy, stability regions and amplification factors, each against its closed form.'),
    ('Properties', 'Verification', ('verification/properties',),
     'Strong stability, energy, conservation and exact decay: what a scheme keeps over many steps.'),
    ('Contracts', 'Verification', ('verification/contracts',),
     'Identities the library promises: storage forms, companion states, stage currents.'),
    ('Tutorial', None, ('tutorial',),
     "The chapters' figures: what the chapter's own program printed, or the verification case it builds on."),
    ('Cookbook', None, ('cookbook',),
     "The recipes' figures."),
    ('Concepts', None, ('guide', 'reference'),
     'The box, the layouts and the registers: the rules a kernel and a stepper follow.'),
    ('Performance', None, ('reference/performance',),
     'Measured on the GPU: kernel by kernel and whole steps against ADAM, and the dense Magnus action through #12.'),
]
GROUP_INTRO = {'Verification': 'The figures of the verification cases, by group: each drawn from the data its '
                               'program writes (`scripts/run_vv.sh`), each card opening its case.'}
HOME = {'guide': ('guide', 'reference')}  # an item's home sections, by its first directory under docs/public
DESCRIBES = 6  # an alt text of this many words or more is a description, not a label
GENERIC = {'Results', 'Running it', 'Findings'}  # headings every case or chapter has: not added to a card's title

MD_IMAGE = re.compile(r'!\[((?:[^\]\\]|\\.)*)\]\(\s*<?([^)\s>]+)')
TAG = re.compile(r'<(img|video|source)\b[^>]*>', re.I)
CAST = re.compile(r'(?P<stem>.*/)?casts/(?P<name>[^/]+)-(?P<theme>light|dark)\.(?:webm|mp4|png)$')


class GalleryError(Exception):
    """What keeps the gallery from matching the pages and docs/public."""


@dataclass(frozen=True)
class Use:
    """One place a page shows an item."""

    page: Path
    line: int
    label: str    # the alt text (a figure) or the aria-label (a cast)
    caption: str  # the italic caption paragraph under a figure ('' if none)


@dataclass(frozen=True)
class Card:
    key: str      # a figure's docs/public path, or casts:<dir>/casts/<name>
    page: Path
    line: int
    title: str
    anchor: str
    caption: str
    alt: str
    category: str
    rank: int


def site_pages() -> list[Path]:
    """The pages that can show an item."""
    globs = re.findall(r"'([^']+)'", re.search(r'srcExclude:\s*\[([^\]]*)\]', CONFIG.read_text()).group(1))
    out = []
    for p in DOCS.rglob('*.md'):
        rel = p.relative_to(DOCS)
        if SKIP_PARTS & set(rel.parts) or p in SKIP_PAGES or any(fnmatch.fnmatch(rel.as_posix(), g) for g in globs):
            continue
        out.append(p)
    return sorted(out)


def link_of(page: Path) -> str:
    """docs/guide/index.md -> /guide/, docs/tutorial/01-by-hand.md -> /tutorial/01-by-hand."""
    rel = page.relative_to(DOCS).with_suffix('').as_posix()
    return '/' + (rel[: -len('index')] if rel.endswith('index') else rel)


def sidebar_order() -> dict[str, int]:
    order: dict[str, int] = {}
    for link in re.findall(r"link:\s*'(/[^']*)'", CONFIG.read_text()):
        order.setdefault(link, len(order))
    return order


def excluded(rel: str) -> bool:
    return any(rel == e or (e.endswith('/') and rel.startswith(e)) for e in EXCLUDED)


def key_of(rel: str) -> str:
    """The item a docs/public path belongs to: a cast's key, or the light figure's path."""
    m = CAST.fullmatch(rel)
    if m:
        return f'casts:{m.group("stem") or ""}casts/{m.group("name")}'
    p = Path(rel)
    return p.with_name(p.stem[: -len('-dark')] + p.suffix).as_posix() if p.stem.endswith('-dark') else rel


def inventory() -> tuple[set[str], list[str]]:
    """The items of docs/public, and the findings of the files that belong to none."""
    items, out = set(), []
    for f in sorted(PUBLIC.rglob('*')):
        rel = f.relative_to(PUBLIC).as_posix()
        if not f.is_file() or excluded(rel):
            continue
        key = key_of(rel)
        if not key.startswith('casts:') and key != rel and not (PUBLIC / key).is_file():
            out.append(f'docs/public/{rel}: a dark twin with no light figure {key}')
            continue
        items.add(key)
    return items, out


def blank_code(text: str) -> str:
    """The page with its fenced code blocks blanked (offsets and lines kept)."""
    return re.sub(r'(?ms)^[ \t]*(```|~~~).*?^[ \t]*\1[ \t]*$', lambda m: re.sub(r'[^\n]', ' ', m.group(0)), text)


def public_rel(target: str) -> str | None:
    """A page's image or video path as a docs/public path (None: not under docs/public)."""
    target = re.split(r'[?#]', target, maxsplit=1)[0]
    target = re.sub(r'^/SELAH(?=/)', '', target)
    return target[1:] if target.startswith('/') and (PUBLIC / target[1:]).is_file() else None


def italic_caption(lines: list[str], line: int) -> str:
    """The italic paragraph that follows the line of a figure (its first sentence), '' if none."""
    i = line  # lines is 0-based: lines[line] is the line after the figure's
    while i < len(lines) and not lines[i].strip():
        i += 1
    para = []
    while i < len(lines) and lines[i].strip():
        para.append(lines[i].strip())
        i += 1
    text = ' '.join(para)
    if not (text.startswith('*') and not text.startswith('**') and text.endswith('*')):
        return ''
    return first_sentence(text[1:-1])


def first_sentence(text: str) -> str:
    text = re.sub(r'\[([^\]]*)\]\([^)]*\)', r'\1', text)  # a link: its text (a card is a link already)
    math = code = False
    for i, c in enumerate(text):
        if c == '$' and not code:
            math = not math
        elif c == '`' and not math:
            code = not code
        elif c in '.:' and not math and not code and text[i + 1:i + 2] == ' ' and text[i + 2:i + 3].isupper():
            text = text[: i + 1] if c == '.' else text[:i] + '.'
            break
    text = re.sub(r'\s*\(`[^`]*`\)', '', text).strip()  # a script's name in parentheses
    return text if text.endswith('.') else text + '.'


def usages(texts: dict[Path, str]) -> dict[str, list[Use]]:
    """Every place a page shows an item, by the item's key."""
    found: dict[str, list[Use]] = {}
    for page, raw in texts.items():
        text = blank_code(raw)
        lines = raw.splitlines()
        for m in MD_IMAGE.finditer(text):
            rel = public_rel(m.group(2))
            if rel:
                line = text.count('\n', 0, m.start()) + 1
                caption = italic_caption(lines, line)
                found.setdefault(key_of(rel), []).append(Use(page, line, m.group(1).replace('\\', ''), caption))
        for m in TAG.finditer(text):
            tag = m.group(0)
            attrs = dict(re.findall(r'\b(src|poster|alt|aria-label)="([^"]*)"', tag))
            bound = re.search(r""":src="withBase\('([^']+)'\)\"""", tag)
            line = text.count('\n', 0, m.start()) + 1
            for target in (attrs.get('src'), attrs.get('poster'), bound and bound.group(1)):
                rel = public_rel(target) if target else None
                if rel:
                    label = html.unescape(attrs.get('alt') or attrs.get('aria-label') or '')
                    found.setdefault(key_of(rel), []).append(Use(page, line, label, ''))
    return found


def title_of(text: str) -> str:
    m = re.search(r'^#\s+(.+?)\s*$', text, re.M) or re.search(r'^title:\s*(.+?)\s*$', text, re.M)
    return re.sub(r'\s*\{#[\w-]+\}$', '', m.group(1)) if m else ''


def heading_at(text: str, line: int) -> tuple[str, str]:
    """The last heading of level 2 or 3 above a line, and its id (both '' if none)."""
    heading = ''
    for row in blank_code(text).splitlines()[: line - 1]:
        if re.match(r'#{2,3}\s', row):
            heading = re.sub(r'^#{2,3}\s+', '', row).strip()
    custom = re.search(r'\s*\{#([^}]+)\}\s*$', heading)
    if custom:
        return heading[: custom.start()], custom.group(1)
    return heading.replace('`', ''), vitepress_slug(heading.replace('`', '')) if heading else ''


def category_of(page: Path) -> str | None:
    rel = page.relative_to(DOCS).with_suffix('').as_posix()
    best = max(((len(s), name) for name, _, sections, _ in CATEGORIES for s in sections
                if rel == s or rel.startswith(s + '/')), default=None)
    return best[1] if best else None


def collect() -> tuple[list[Card], list[str]]:
    """The cards, and the findings: items shown by no page, stale exclusions."""
    texts = {p: p.read_text(encoding='utf-8') for p in site_pages()}
    order = sidebar_order()
    items, out = inventory()
    uses = usages(texts)
    out += [f'EXCLUDED names docs/public/{e}, which does not exist: drop it' for e in EXCLUDED
            if not (PUBLIC / e).exists()]
    for key in sorted(RETIRED):
        if key not in items:
            out.append(f'RETIRED names docs/public/{key}, which does not exist: drop it')
        elif key in uses:
            out.append(f'RETIRED names docs/public/{key}, which {uses[key][0].page.relative_to(ROOT)} shows: drop it')
    cards = []
    for key in sorted(items - set(RETIRED)):
        shown = 'docs/public/' + (key[len('casts:'):] + '-{light,dark}.*' if key.startswith('casts:') else key)
        if key not in uses:
            out.append(f'{shown}: shown by no page (a figure of docs/public that no page embeds)')
            continue
        top = key.removeprefix('casts:').split('/')[0]
        home = HOME.get(top, (top,))

        def preference(u: Use, home: tuple[str, ...] = home) -> tuple[bool, bool, int, int]:
            return (u.page.name == 'index.md', u.page.relative_to(DOCS).parts[0] not in home,
                    order.get(link_of(u.page), len(order)), u.line)

        use = min(uses[key], key=preference)
        category = category_of(use.page)
        if category is None:
            out.append(f'{shown}: its page {use.page.relative_to(ROOT)} is in no category of CATEGORIES')
            continue
        described = len(use.label.split()) >= DESCRIBES
        caption = use.label if key.startswith('casts:') or described else use.caption or use.label
        if not caption:
            out.append(f'{shown}: no alt text, aria-label or caption on {use.page.relative_to(ROOT)}')
            continue
        heading, anchor = heading_at(texts[use.page], use.line)
        title = title_of(texts[use.page])
        if heading and heading not in GENERIC:
            title += ' · ' + heading
        cards.append(Card(key, use.page, use.line, title, anchor, caption, use.label or caption, category,
                          order.get(link_of(use.page), len(order))))
    return cards, out


def md_text(text: str) -> str:
    """Text safe inside a markdown link's brackets."""
    return text.replace('[', r'\[').replace(']', r'\]')


def card(c: Card) -> str:
    link = link_of(c.page) + (f'#{c.anchor}' if c.anchor else '')
    if not c.key.startswith('casts:'):
        return (f'[![{md_text(c.alt)}](/{c.key})<strong>{md_text(c.title)}</strong>'
                f'<span>{md_text(c.caption)}</span>]({link})')
    path = '/' + c.key[len('casts:'):]
    label = html.escape(c.caption, quote=True)
    videos = [f'<video class="{t}-only" controls loop muted playsinline preload="none" poster="{path}-{t}.png" '
              f'aria-label="{label}"><source src="{path}-{t}.webm" type="video/webm">'
              f'<source src="{path}-{t}.mp4" type="video/mp4"></video>' for t in ('light', 'dark')]
    return '\n'.join(['<figure class="selah-cast">', *videos,
                      f'<figcaption><a href="..{link}"><strong>{html.escape(c.title)}</strong>'
                      f'<span>{html.escape(c.caption)}</span></a></figcaption>', '</figure>'])


def render(cards: list[Card]) -> str:
    by = {name: sorted((c for c in cards if c.category == name), key=lambda c: (c.rank, c.line, c.key))
          for name, _, _, _ in CATEGORIES}
    n_fig = sum(not c.key.startswith('casts:') for c in cards)
    n_cast = len(cards) - n_fig
    out = [
        '---', 'title: Gallery', 'aside: false', '---', '',
        '<!-- written by scripts/make_gallery.py from the pages and docs/public: do not edit; rerun the script -->', '',
        '# Gallery', '',
        f'<p class="selah-lead">Every figure and animation these pages show, {n_fig} figures and {n_cast} '
        f'animation{"s" if n_cast != 1 else ""}, by category. Each card opens the page that explains it, at the '
        'section that shows it. Every figure follows the site\'s light and dark theme: the dark one is a silver-ink '
        'twin drawn by the same script, not an inverted copy.</p>', '',
        '<ul class="selah-gallery-cats">',
    ]
    for name, _, _, _ in CATEGORIES:
        if by[name]:
            out.append(f'<li><a href="#{vitepress_slug(name)}">{name} <span>{len(by[name])}</span></a></li>')
    out.append('</ul>')
    group = None
    for name, parent, _, intro in CATEGORIES:
        if not by[name]:
            continue
        level = '###' if parent else '##'
        if parent and parent != group:
            out += ['', f'## {parent}', '', GROUP_INTRO.get(parent, '')]
        group = parent
        out += ['', f'{level} {name}', '', intro, '', '<div class="selah-gallery selah-gallery-wide">', '']
        for c in by[name]:
            out += [card(c), '']
        out.append('</div>')
    return '\n'.join(out) + '\n'


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--check', action='store_true',
                    help='compare the page with the pages and docs/public, write nothing')
    args = ap.parse_args()
    cards, findings = collect()
    text = render(cards)
    if args.check:
        current = PAGE.read_text(encoding='utf-8') if PAGE.is_file() else ''
        if current != text:
            findings.append(f'{PAGE.relative_to(ROOT)} differs from what scripts/make_gallery.py writes: rerun it')
    for f in findings:
        print(f'make_gallery: {f}', file=sys.stderr)
    n_cast = sum(c.key.startswith('casts:') for c in cards)
    counts = f'{len(cards) - n_cast} figures, {n_cast} casts'
    retired = ', '.join(f'docs/public/{k}' for k in sorted(RETIRED))
    if findings:
        print(f'make_gallery: {len(findings)} finding(s)', file=sys.stderr)
        return 1
    if not args.check:
        PAGE.write_text(text, encoding='utf-8')
        print(f'make_gallery: wrote {PAGE.relative_to(ROOT)} ({counts})')
    else:
        print(f'make_gallery: ok ({counts})')
    if retired:
        print(f'make_gallery: retired, shown by no page on purpose (RETIRED): {retired}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
