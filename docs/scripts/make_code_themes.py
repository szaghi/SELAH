#!/usr/bin/env python3
"""Write SELAH's code-highlighting themes: GitHub's (Shiki's github-light / github-dark, as VitePress bundles them) with
every token colour that misses WCAG 4.5:1 on SELAH's code grounds deepened (light) or lifted (dark).

Why: VitePress highlights with github-light / github-dark, drawn for white and #24292e grounds. On washi's code ground
(#ebe3d3) the keyword red scores 3.59:1, the comment grey 3.77:1 and the orange 2.74:1; on silver ink's (#0a0d11) the
comment grey scores 4.04:1 (docs/scripts/check_contrast.py --all). Each failing colour is moved in HSL lightness only,
hue and saturation kept, by the least step that reaches TARGET on the darkest ground a token can sit on: the code
ground under a highlighted line (VitePress's --vp-code-line-highlight-color, a 14-16 % grey wash). A colour that
already passes is left as it is, so the themes stay GitHub's wherever GitHub's pass.

Output: docs/.vitepress/theme/code/selah-light.json and selah-dark.json, loaded by the markdown block of config.mts.
Rerun after a VitePress (Shiki) upgrade; the script prints each change with its ratios before and after.

Usage: python3 docs/scripts/make_code_themes.py [--check]   (--check: exit 1 if the written files are stale)
"""

from __future__ import annotations

import argparse
import colorsys
import json
import subprocess
import sys
from pathlib import Path

DOCS = Path(__file__).resolve().parents[1]
OUT = DOCS / '.vitepress' / 'theme' / 'code'
TARGET = 4.6  # WCAG 4.5:1 for normal text, with a margin for rounding in the browser's compositing
# (name, base theme, the code ground of custom.css, VitePress's highlighted-line wash over it, direction)
THEMES = (
    ('selah-light', 'github-light', '#ebe3d3', (142, 150, 170, 0.14), -1),
    ('selah-dark', 'github-dark', '#0a0d11', (101, 117, 133, 0.16), +1),
)


def rgb(h: str) -> tuple[float, float, float]:
    h = h.lstrip('#')[:6]
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def hexs(c: tuple[float, float, float]) -> str:
    return '#' + ''.join(f'{round(v):02x}' for v in c)


def lum(c: tuple[float, float, float]) -> float:
    def lin(v: float) -> float:
        v /= 255
        return v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4
    return 0.2126 * lin(c[0]) + 0.7152 * lin(c[1]) + 0.0722 * lin(c[2])


def ratio(a, b) -> float:
    x, y = lum(a), lum(b)
    return (max(x, y) + 0.05) / (min(x, y) + 0.05)


def over(top: tuple[float, float, float, float], bottom: tuple[float, float, float]) -> tuple[float, float, float]:
    return tuple(top[i] * top[3] + bottom[i] * (1 - top[3]) for i in range(3))


def fix(colour: str, grounds: list, direction: int) -> str:
    """The colour, its lightness moved in `direction` by the least 0.5 % step that passes TARGET on every ground."""
    c = rgb(colour)
    if all(ratio(c, g) >= TARGET for g in grounds):
        return colour
    h, light, s = colorsys.rgb_to_hls(*(v / 255 for v in c))
    while 0 < light < 1:
        light = min(1.0, max(0.0, light + direction * 0.005))
        c = rgb(hexs(tuple(v * 255 for v in colorsys.hls_to_rgb(h, light, s))))  # the written, rounded colour
        if all(ratio(c, g) >= TARGET for g in grounds):
            return hexs(c)
    raise SystemExit(f'{colour}: no lightness reaches {TARGET}:1')


def base_theme(name: str) -> dict:
    js = f"import('@shikijs/themes/{name}').then(m => process.stdout.write(JSON.stringify(m.default)))"
    return json.loads(subprocess.run(['node', '-e', js], cwd=DOCS, capture_output=True, text=True, check=True).stdout)


def build() -> dict[str, str]:
    files = {}
    for name, base, ground, wash, direction in THEMES:
        theme = base_theme(base)
        g = rgb(ground)
        grounds = [g, over(wash, g)]
        changes: dict[str, str] = {}

        def visit(settings: dict) -> None:
            fg = settings.get('foreground')
            if fg and 'background' not in settings:  # a token with its own ground (invalid.*) keeps its pair
                new = fix(fg, grounds, direction)
                if new.lower() != fg.lower():
                    changes[fg] = new
                    settings['foreground'] = new

        for rule in theme['tokenColors']:
            visit(rule.get('settings', {}))
        fg = theme['colors'].get('editor.foreground')
        if fg:
            new = fix(fg, grounds, direction)
            changes.update({fg: new} if new.lower() != fg.lower() else {})
            theme['colors']['editor.foreground'] = new
        theme['name'] = name
        theme['displayName'] = f'SELAH {name.split("-")[1]} (from {base}, docs/scripts/make_code_themes.py)'
        for old, new in changes.items():
            print(f'{name}: {old} -> {new}   {ratio(rgb(old), g):.2f} -> {ratio(rgb(new), g):.2f}:1 on {ground}, '
                  f'{ratio(rgb(new), grounds[1]):.2f}:1 under a highlighted line')
        files[name] = json.dumps(theme, indent=1) + '\n'
    return files


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--check', action='store_true', help='exit 1 if the written themes differ from a fresh build')
    args = ap.parse_args()
    files = build()
    stale = [n for n, text in files.items() if not (OUT / f'{n}.json').is_file()
             or (OUT / f'{n}.json').read_text() != text]
    if args.check:
        for n in stale:
            print(f'{OUT / n}.json is stale: rerun docs/scripts/make_code_themes.py')
        return 1 if stale else 0
    OUT.mkdir(parents=True, exist_ok=True)
    for n, text in files.items():
        (OUT / f'{n}.json').write_text(text)
    return 0


if __name__ == '__main__':
    sys.exit(main())
