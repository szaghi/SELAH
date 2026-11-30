#!/usr/bin/env python3
"""WCAG 2.x text-contrast audit of the built documentation, in the light and in the dark theme (SELAH issue #7, 2.2).

Why: the identity's tokens are checked pair by pair (docs/brand/tokens.json), but a page composes them: a status ink on
its translucent wash over the raised ground of an infographic, svg text over a tinted rect, a caption on a card. Only the
rendered page says what colour lies under each piece of text. This script renders the pages in headless Chromium and
measures every visible text against the background it actually sits on.

What it checks, per page and per theme: every element holding a non-blank text node of its own (HTML elements and svg
<text>/<tspan>), visible (rendered boxes, not visibility:hidden, not opacity 0, not a 1-px screen-reader clip). Its
colour (the fill for svg text) is composited, with the opacity of its ancestors, over its effective background: the
background colours of its ancestors composited from the canvas (white) down, translucent ones blended, plus, for text
in an svg (svg <text>, or HTML in a <foreignObject> such as Mermaid's labels), the fills of the shapes (rect, polygon,
circle, ellipse, path; their bounding boxes) painted before it that contain the text's centre. The WCAG 2.x contrast ratio of the
two must be at least 4.5:1, or 3:1 for large text (font-size >= 24px, or >= 18.66px at weight >= 700). This is the logic
of the infographic mockups' audit (contrast.js of issue #7 step 3.1), with three additions: ancestors' opacity, only
the shapes painted before the text (any shape, and under Mermaid's HTML labels too), and colours it cannot parse
reported as failures rather than skipped.
Not seen: background images and gradients (reported as warnings when under text), text drawn over a sibling element
positioned on top of another (only the DOM ancestors count), the exact outline of a non-rectangular svg shape (its
bounding box stands for it).

The pages: site paths given on the command line (`/guide/`, `guide/concepts`, `verification/index.html`), served from
the built site (docs/.vitepress/dist, under the site's `base`, read from config.mts) by a local http server; the theme is
set through VitePress's own switch (localStorage `vitepress-theme-appearance`). With no page given, the default is a
fixture: a standalone HTML page, written into a scratch directory, that loads the built site's stylesheet
(dist/assets/style.*.css) and exercises every class of the About page, the use cards, the infographic frame and the
gallery, in the DOM shape of a VitePress doc page (`.vp-doc`; html.dark for silver ink). It is not a page of the site:
it is never built, linked or walked.

Usage: python3 docs/scripts/check_contrast.py [PAGE ...] [--all] [--docs DIR] [--scope SELECTOR] [--width PX]
       [--jobs N] [--plant] [--report] [--keep]
       (run `npm run docs:build` first; exit status 1 on a text below its ratio or a page that did not report)
  --all     audit the home page and every page of the sidebar (the sidebar of /guide/ in the built HTML, as
            scripts/check_docs.py --walk reads it), with the totals per theme
  --scope   audit only the text inside the elements matching SELECTOR (e.g. '.vp-doc'); default: the whole body
  --plant   add a #999 paragraph on the page ground to the fixture: the audit must fail (a self-check of the script)
  --report  print every text measured (ratio, colours, where), not only the failures
  --keep    keep the scratch directory (the fixture) and print its path
Environment: CHROME, the headless browser (default: Playwright's chrome-headless-shell 1208 under ~/.cache).
Dependencies: the Python standard library and the browser binary.
"""

from __future__ import annotations

import argparse
import base64
import concurrent.futures
import functools
import http.server
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
from pathlib import Path

DOCS = Path(__file__).resolve().parents[1]
DEFAULT_CHROME = Path.home() / ('.cache/ms-playwright/chromium_headless_shell-1208/chrome-headless-shell-linux64/'
                                'chrome-headless-shell')
THEMES = ('light', 'dark')
FIXTURE_PATH = '/__contrast/fixture.html'
RESULT_ID = '__contrast_result'
WALK_START = '/guide/'  # the first page of the '/' sidebar (scripts/check_docs.py)

# The audit, run in the page once it has loaded and VitePress has hydrated; it writes its JSON, base64-encoded, into a
# hidden element that --dump-dom prints. __SCOPE__ is replaced by the selector (a JSON string).
AUDIT_JS = r"""
(() => {
  const parse = c => {
    if (!c) return null;
    if (c === 'transparent') return {r: 0, g: 0, b: 0, a: 0};
    const m = c.match(/^rgba?\(([^)]+)\)$/); if (!m) return null;
    const p = m[1].split(/[\s,\/]+/).filter(Boolean).map(v => v.endsWith('%') ? parseFloat(v) / 100 : Number(v));
    return {r: p[0], g: p[1], b: p[2], a: p.length > 3 ? p[3] : 1};
  };
  const over = (t, b) => ({r: t.r * t.a + b.r * (1 - t.a), g: t.g * t.a + b.g * (1 - t.a),
                           b: t.b * t.a + b.b * (1 - t.a), a: 1});
  const lin = v => { v /= 255; return v <= 0.04045 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); };
  const lum = c => 0.2126 * lin(c.r) + 0.7152 * lin(c.g) + 0.0722 * lin(c.b);
  const ratio = (a, b) => { const x = lum(a), y = lum(b); return (Math.max(x, y) + 0.05) / (Math.min(x, y) + 0.05); };
  const hex = c => '#' + [c.r, c.g, c.b].map(v => Math.round(v).toString(16).padStart(2, '0')).join('');
  const isSvgChild = e => e instanceof SVGElement && e.tagName.toLowerCase() !== 'svg';
  const where = e => { const out = []; for (let a = e; a && a !== document.body && out.length < 4; a = a.parentElement) {
      const c = (a.getAttribute('class') || '').trim().split(/\s+/).filter(Boolean).slice(0, 2).join('.');
      out.unshift(a.tagName.toLowerCase() + (c ? '.' + c : '')); } return out.join(' > '); };
  const visible = e => {
    if (!e.getClientRects().length) return false;
    const cs = getComputedStyle(e);
    if (cs.visibility !== 'visible') return false;
    const r = e.getBoundingClientRect(); if (r.width <= 1 || r.height <= 1) return false;
    for (let a = e; a && a.nodeType === 1; a = a.parentElement) if (+getComputedStyle(a).opacity === 0) return false;
    return true;
  };
  const failures = [], warnings = [], measured = []; let checked = 0;
  const scope = __SCOPE__;
  const roots = scope ? [...document.querySelectorAll(scope)] : [document.body];
  const seen = new Set();
  for (const root of roots) for (const e of [root, ...root.querySelectorAll('*')]) {
    if (seen.has(e)) continue; seen.add(e);
    if (['SCRIPT', 'STYLE', 'NOSCRIPT', 'TEMPLATE', 'TITLE'].includes(e.tagName)) continue;
    if (![...e.childNodes].some(n => n.nodeType === 3 && n.textContent.trim())) continue;
    if (!visible(e)) continue;
    const cs = getComputedStyle(e);
    const text = e.textContent.trim().replace(/\s+/g, ' ').slice(0, 60);
    const svgText = e instanceof SVGElement;
    const fgRaw = svgText ? cs.fill : (cs.webkitTextFillColor || cs.color);
    if (svgText && fgRaw === 'none') continue;
    let fg = parse(fgRaw);
    // the background: ancestors' colours from the canvas down
    const stack = []; let image = false;
    for (let a = e; a && a.nodeType === 1; a = a.parentElement) {
      if (isSvgChild(a)) continue;
      const s = getComputedStyle(a);
      if (s.backgroundImage && s.backgroundImage !== 'none') image = true;
      const c = parse(s.backgroundColor);
      if (!c) { failures.push({text, where: where(e), reason: 'unparsed background ' + s.backgroundColor}); continue; }
      if (c.a > 0) stack.push(c);
    }
    let bg = {r: 255, g: 255, b: 255, a: 1};
    for (let i = stack.length - 1; i >= 0; i--) bg = over(stack[i], bg);
    const svg = e.closest('svg');
    if (svg) {  // svg text, or HTML in a foreignObject (Mermaid's labels): the shapes painted before it, under its centre
      const r = e.getBoundingClientRect(); const x = r.left + r.width / 2, y = r.top + r.height / 2;
      for (const rc of svg.querySelectorAll('rect, polygon, circle, ellipse, path')) {
        if (rc.closest('defs, marker, clipPath, mask, pattern')) continue;
        if (!(rc.compareDocumentPosition(e) & Node.DOCUMENT_POSITION_FOLLOWING)) continue;
        const b = rc.getBoundingClientRect(); if (!(x >= b.left && x <= b.right && y >= b.top && y <= b.bottom)) continue;
        const rs = getComputedStyle(rc); const f = parse(rs.fill);
        if (!f) { if (rs.fill !== 'none' && rs.fill !== '') warnings.push({text, where: where(e), reason: 'rect fill ' + rs.fill}); continue; }
        f.a *= (+rs.fillOpacity) * (+rs.opacity); if (f.a > 0) bg = over(f, bg);
      }
    }
    if (!fg) { failures.push({text, where: where(e), reason: 'unparsed colour ' + fgRaw}); continue; }
    let op = svgText ? +cs.fillOpacity : 1;
    for (let a = e; a && a.nodeType === 1; a = a.parentElement) op *= +getComputedStyle(a).opacity;
    fg = {...fg, a: fg.a * op};
    if (fg.a === 0) { warnings.push({text, where: where(e), reason: 'transparent text (a clipped background?)'}); continue; }
    if (fg.a < 1) fg = over(fg, bg);
    if (image) warnings.push({text, where: where(e), reason: 'background image under the text: not measured'});
    const rt = ratio(fg, bg), size = parseFloat(cs.fontSize), weight = +cs.fontWeight;
    const large = size >= 24 || (size >= 18.66 && weight >= 700), need = large ? 3 : 4.5;
    checked++;
    measured.push({text, where: where(e), fg: hex(fg), bg: hex(bg), ratio: +rt.toFixed(2), need});
    if (rt < need) failures.push({text, where: where(e), fg: hex(fg), bg: hex(bg), ratio: +rt.toFixed(2), need,
                                  size, weight});
  }
  return {theme: document.documentElement.classList.contains('dark') ? 'dark' : 'light', checked, failures, warnings, measured};
})()
"""

RUNNER_JS = r"""
window.addEventListener('load', () => setTimeout(() => {
  let res;
  try { res = __AUDIT__; } catch (err) { res = {error: String(err)}; }
  const out = document.createElement('div'); out.id = '__RESULT_ID__'; out.hidden = true;
  out.textContent = btoa(unescape(encodeURIComponent(JSON.stringify(res))));
  document.body.appendChild(out);
}, 1500));
"""

FIXTURE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>SELAH contrast fixture</title>
<link rel="stylesheet" href="{css}">
<style>{head_style}</style>
</head>
<body>
<div id="app"><div class="Layout"><div class="VPContent has-sidebar"><div class="VPDoc has-aside"><div class="container">
<div class="content"><div class="content-container"><main class="main"><div class="vp-doc">

<div class="selah-about-hero">
  <img class="selah-about-mark light-only" src="{base}logo.svg" alt="">
  <img class="selah-about-mark dark-only" src="{base}logo-dark.svg" alt="">
  <div class="selah-about-name">SELAH</div>
  <p class="selah-about-tagline">Explicit time integration for HPC, in modern Fortran: verified tableaux, kernels over
  your arrays, a stepper you drive.</p>
</div>

<h1 id="about">About SELAH</h1>
<p class="selah-lead">A lead paragraph: what the page is for, in one sentence.</p>
<p>Body text with <a href="#about">a link</a> and <code>inline_code()</code>.</p>

<div class="selah-uses">
  <div class="selah-use">
    <img class="light-only" src="{base}icons/tableaux.svg" alt=""><img class="dark-only" src="{base}icons/tableaux-dark.svg" alt="">
    <h3>Verified tableaux</h3>
    <p>The Butcher coefficients, checked against the order conditions in exact arithmetic.</p>
    <a href="#about">Tutorial 2: the catalogue →</a>
  </div>
  <div class="selah-use">
    <img class="light-only" src="{base}icons/kernels.svg" alt=""><img class="dark-only" src="{base}icons/kernels-dark.svg" alt="">
    <h3>Kernels over your arrays</h3>
    <p>The update of one block, its halo untouched: pure loops on the host or the device.</p>
    <a href="#about">Tutorial 3: a box →</a>
  </div>
  <div class="selah-use">
    <img class="light-only" src="{base}icons/stepper.svg" alt=""><img class="dark-only" src="{base}icons/stepper-dark.svg" alt="">
    <h3>A stepper you drive</h3>
    <p>begin_stage, end_stage, finish_step: your solver owns the loop.</p>
    <a href="#about">Tutorial 4: the stepper →</a>
  </div>
</div>

<section class="selah-infographic" aria-labelledby="ig-title">
  <div class="ig-head"><span class="ig-tag">The stage contract</span>
    <h2 class="ig-title" id="ig-title">One step, stage by stage</h2>
    <p class="ig-sub">The subtitle in the muted ink, with <span class="mono">mono()</span> and <a href="#about">a link</a>.</p></div>
  <div class="scroll"><svg viewBox="0 0 900 230" role="img" aria-labelledby="ig-desc" style="min-width:640px">
    <desc id="ig-desc">A fixture drawing.</desc>
    <rect x="10" y="10" width="280" height="90" rx="6" style="fill:var(--raised);stroke:var(--mesh)"/>
    <text x="24" y="40">ink on raised</text>
    <text x="24" y="62" class="muted" font-size="12">muted on raised</text>
    <text x="24" y="84" class="mono" font-size="12.5">begin_stage(k, bx, dt, q)</text>
    <rect x="310" y="10" width="280" height="90" rx="6" style="fill:var(--drop-soft);stroke:var(--drop)"/>
    <text x="324" y="40" class="drop">drop text on drop-soft</text>
    <text x="324" y="62" class="mono drop" font-size="11">SELAH STEPPER</text>
    <text x="324" y="84" font-size="12">ink with a <tspan class="mono drop">tspan</tspan></text>
    <rect x="610" y="10" width="280" height="90" rx="6" style="fill:var(--drop-mid)"/>
    <text x="624" y="40">ink on drop-mid</text>
    <text x="624" y="62" class="mono muted" font-size="11.5">muted on drop-mid</text>
    <rect x="10" y="120" width="280" height="90" rx="6" style="fill:var(--ok-soft)"/>
    <text x="24" y="150" class="ok">ok on ok-soft</text>
    <text x="24" y="172" class="muted" font-size="12">muted on ok-soft</text>
    <rect x="310" y="120" width="280" height="90" rx="6" style="fill:var(--warn-soft)"/>
    <text x="324" y="150" class="warn">warn on warn-soft</text>
    <rect x="610" y="120" width="280" height="90" rx="6" style="fill:var(--gap-soft)"/>
    <text x="624" y="150" class="gap">gap on gap-soft</text>
    <text x="624" y="190" class="ok mono" font-size="12">ok</text><text x="664" y="190" class="warn mono" font-size="12">warn</text>
    <text x="724" y="190" class="gap mono" font-size="12">gap</text><text x="784" y="190" class="drop mono" font-size="12">drop</text>
  </svg></div>
  <svg viewBox="0 0 600 40" role="img" aria-label="a direct svg">
    <text x="0" y="16">a direct svg, ink on raised</text><text x="300" y="16" class="muted">muted</text>
    <text x="0" y="34" class="ok">ok</text><text x="60" y="34" class="warn">warn</text>
    <text x="140" y="34" class="gap">gap</text><text x="200" y="34" class="drop">drop</text>
  </svg>
  <div class="legend">
    <span><i class="sw ground"></i>the caller's side</span><span><i class="sw drop"></i>SELAH's side</span>
    <span><i class="sw window"></i>the stage window</span><span><i class="sw ok"></i>verified</span>
    <span><i class="sw warn"></i>partial</span><span><i class="sw gap"></i>missing</span><span><i class="sw"></i>plain</span>
  </div>
  <p>Pills: <span class="pill ok">CPU ✓</span> <span class="pill warn">host only</span>
    <span class="pill gap">no run</span> <span class="pill drop">A30</span></p>
  <p class="sr">A table behind the drawing, for screen readers.</p>
</section>

<h2 id="gallery">Gallery</h2>
<ul class="selah-gallery-cats">
  <li><a href="#accuracy">Accuracy <span>3</span></a></li>
  <li><a href="#properties">Properties <span>5</span></a></li>
</ul>
<h3 id="accuracy">Accuracy</h3>
<p class="selah-lead">Orders of accuracy of every scheme.</p>
<div class="selah-gallery selah-gallery-wide">
<p><a href="#accuracy"><img src="{base}verification/order-conditions.png" alt="Order conditions"><strong>Order conditions</strong><span>Every tableau against its order conditions</span></a></p>
<p><a href="#accuracy"><img src="{base}verification/forms.png" alt="Storage forms"><strong>Storage forms</strong><span>The same stages, fewer registers</span></a></p>
<figure class="selah-cast">
<video class="light-only" muted playsinline preload="none" aria-label="splitting"></video>
<video class="dark-only" muted playsinline preload="none" aria-label="splitting"></video>
<figcaption><a href="#accuracy"><strong>Splitting phase</strong><span>The phase error of the splittings</span></a></figcaption>
</figure>
</div>
<div class="selah-gallery selah-catalog">
<p><a href="#accuracy"><img src="{base}verification/leapfrog-orders.png" alt="Leapfrog"><strong>Leapfrog orders</strong><span>A catalog card</span><em>physics</em></a></p>
</div>
<p class="selah-gallery-more"><a href="#gallery">All the figures →</a></p>
{planted}
</div></main></div></div></div></div></div></div></div>
</body>
</html>
"""

PLANTED = '<p class="__planted" style="color:#999">planted: #999 on the page ground</p>'


def read_base(docs: Path) -> str:
    cfg = docs / '.vitepress' / 'config.mts'
    m = re.search(r"""^\s*base:\s*['"]([^'"]+)['"]""", cfg.read_text(), re.M) if cfg.is_file() else None
    base = m.group(1) if m else '/'
    return base if base.endswith('/') else base + '/'


def page_file(dist: Path, page: str) -> Path | None:
    """The built file of a site path: /guide/ -> guide/index.html, guide/x -> guide/x.html."""
    p = page.split('#')[0].split('?')[0].lstrip('/')
    cands = [p] if p.endswith('.html') else [p + 'index.html'] if p.endswith('/') or not p else [p + '.html', p + '/index.html']
    cands = [c[:-3] + '.html' if c.endswith('.md') else c for c in cands]
    return next((dist / c for c in cands if (dist / c).is_file()), None)


class Handler(http.server.SimpleHTTPRequestHandler):
    """Serves dist under the base and the fixture; injects the theme switch and the audit into the requested page."""

    def __init__(self, *a, dist: Path, base: str, scratch: Path, scope: str, **kw):
        self.dist, self.base, self.scratch, self.scope = dist, base, scratch, scope
        super().__init__(*a, directory=str(dist), **kw)

    def log_message(self, *a):  # quiet
        pass

    def translate_path(self, path):
        path = path.split('?')[0].split('#')[0]
        if path.startswith('/__contrast/'):
            return str(self.scratch / path[len('/__contrast/'):])
        if path.startswith(self.base):
            return str(self.dist / path[len(self.base):])
        return str(self.dist / '__nowhere__')

    def do_GET(self):
        q = self.path.split('?', 1)[1] if '?' in self.path else ''
        theme = re.search(r'(?:^|&)__contrast=(light|dark)', q)
        if not theme:
            return super().do_GET()
        f = Path(self.translate_path(self.path))
        if f.is_dir():
            f = f / 'index.html'
        if not f.is_file():
            self.send_error(404)
            return
        t = theme.group(1)
        switch = (f"<script>try{{localStorage.setItem('vitepress-theme-appearance','{t}')}}catch(e){{}}"
                  f"document.documentElement.classList.toggle('dark',{'true' if t == 'dark' else 'false'})</script>")
        audit = AUDIT_JS.replace('__SCOPE__', json.dumps(self.scope or None))
        runner = RUNNER_JS.replace('__AUDIT__', audit).replace('__RESULT_ID__', RESULT_ID)
        html = f.read_text(encoding='utf-8')
        html = re.sub(r'<head[^>]*>', lambda m: m.group(0) + switch, html, count=1)
        html = html.replace('</body>', f'<script>{runner}</script></body>', 1)
        body = html.encode('utf-8')
        self.send_response(200)
        self.send_header('Content-Type', 'text/html; charset=utf-8')
        self.send_header('Content-Length', str(len(body)))
        self.send_header('Cache-Control', 'no-store')
        self.end_headers()
        self.wfile.write(body)


def audit(chrome: str, url: str, profile: Path, width: int) -> dict:
    cmd = [chrome, '--headless', '--no-sandbox', '--disable-gpu', '--hide-scrollbars', f'--user-data-dir={profile}',
           f'--window-size={width},2000', '--virtual-time-budget=10000', '--dump-dom', url]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180, check=False)
    m = re.search(rf'id="{RESULT_ID}"[^>]*>([A-Za-z0-9+/=]+)<', proc.stdout)
    if not m:
        return {'error': f'no result from the page (exit {proc.returncode}): {proc.stderr.strip()[-400:]}'}
    return json.loads(base64.b64decode(m.group(1)).decode('utf-8'))


def sidebar_pages(dist: Path, base: str) -> list[str]:
    """The home page and every page of the '/' sidebar, as the built site renders it (the sidebar of WALK_START, as
    scripts/check_docs.py --walk reads it): the pages a reader reaches."""
    start = page_file(dist, WALK_START)
    aside = re.search(r'<aside class="VPSidebar.*?</aside>', start.read_text(), re.S) if start else None
    pages = ['/']
    for h in re.findall(r'href="([^"#]+)', aside.group(0) if aside else ''):
        if h.startswith(base):
            p = '/' + h[len(base):].removesuffix('.html')
            if p not in pages:
                pages.append(p)
    return pages


def report(label: str, theme: str, res: dict, show_all: bool) -> tuple[bool, int]:
    """Print one page's result in one theme; return (failed, nodes checked)."""
    if 'error' in res:
        print(f'{label} [{theme}]: ERROR {res["error"]}')
        return True, 0
    bad = res['failures']
    failed = bool(bad)
    status = 'FAIL' if bad else 'ok'
    if res['theme'] != theme:
        status, failed = f'FAIL (the page rendered {res["theme"]})', True
    print(f'{label} [{theme}]: {res["checked"]} text nodes checked, {len(bad)} below their ratio,'
          f' {len(res["warnings"])} warnings: {status}')
    for b in bad:
        if 'reason' in b:
            print(f'  FAIL {b["reason"]}: "{b["text"]}" at {b["where"]}')
        else:
            print(f'  FAIL {b["ratio"]:.2f}:1 < {b["need"]}:1  fg {b["fg"]} on bg {b["bg"]}'
                  f'  {b["size"]:g}px/{b["weight"]}  "{b["text"]}"  at {b["where"]}')
    if show_all:
        for r in res['measured']:
            print(f'  {r["ratio"]:6.2f}:1 (>= {r["need"]})  {r["fg"]} on {r["bg"]}  "{r["text"]}"  at {r["where"]}')
    for w in res['warnings']:
        print(f'  warn {w["reason"]}: "{w["text"]}" at {w["where"]}')
    return failed, res['checked']


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('pages', nargs='*', help='site paths of built pages (default: the fixture)')
    ap.add_argument('--all', action='store_true', help='audit the home page and every page of the sidebar')
    ap.add_argument('--docs', type=Path, default=DOCS)
    ap.add_argument('--scope', default='', help='CSS selector: audit only the text inside it')
    ap.add_argument('--width', type=int, default=1280, help='viewport width, px (default 1280)')
    ap.add_argument('--jobs', type=int, default=4, help='browsers run at once (default 4)')
    ap.add_argument('--plant', action='store_true', help='plant a #999 text in the fixture: the audit must fail')
    ap.add_argument('--report', action='store_true', help='print every text measured, not only the failures')
    ap.add_argument('--keep', action='store_true', help='keep the scratch directory')
    args = ap.parse_args()

    chrome = os.environ.get('CHROME', str(DEFAULT_CHROME))
    if not (shutil.which(chrome) or Path(chrome).is_file()):
        print(f'no browser at {chrome}: set CHROME to a headless Chromium')
        return 1
    dist = args.docs / '.vitepress' / 'dist'
    css = sorted((dist / 'assets').glob('style.*.css')) if dist.is_dir() else []
    if len(css) != 1:
        print(f'no built site (or not one stylesheet) under {dist}/assets: run npm run docs:build first')
        return 1
    base = read_base(args.docs)
    scratch = Path(tempfile.mkdtemp(prefix='selah-contrast-'))
    # the inline <style>s of config.mts's head (the .light-only / .dark-only switch of the theme-aware media)
    cfg = args.docs / '.vitepress' / 'config.mts'
    head_style = ''.join(re.findall(r"\['style',\s*\{\},\s*'([^']*)'\]", cfg.read_text())) if cfg.is_file() else ''
    fixture = FIXTURE.format(css=base + 'assets/' + css[0].name, base=base, head_style=head_style,
                             planted=PLANTED if args.plant else '')
    (scratch / 'fixture.html').write_text(fixture, encoding='utf-8')

    pages = list(args.pages)
    if args.all:
        pages += [p for p in sidebar_pages(dist, base) if p not in pages]
    targets: list[tuple[str, str]] = []  # (label, server path)
    if not pages:
        targets.append(('fixture' + (' (planted)' if args.plant else ''), FIXTURE_PATH))
    for p in pages:
        f = page_file(dist, p)
        if f is None:
            print(f'{p}: no built page')
            return 1
        targets.append((p, base + str(f.relative_to(dist))))

    handler = functools.partial(Handler, dist=dist, base=base, scratch=scratch, scope=args.scope)
    server = http.server.ThreadingHTTPServer(('127.0.0.1', 0), handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    port = server.server_address[1]
    jobs = [(i, label, path, theme) for i, (label, path) in enumerate(targets) for theme in THEMES]
    failed = False
    totals = {t: [0, 0, 0] for t in THEMES}  # pages, nodes checked, pages failed
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
            futures = [pool.submit(audit, chrome, f'http://127.0.0.1:{port}{path}?__contrast={theme}',
                                   scratch / f'profile-{i}-{theme}', args.width) for i, _, path, theme in jobs]
            for (_, label, _, theme), fut in zip(jobs, futures, strict=True):
                bad, checked = report(label, theme, fut.result(), args.report)
                failed |= bad
                totals[theme][0] += 1
                totals[theme][1] += checked
                totals[theme][2] += bad
        if len(targets) > 1:
            for t, (n, c, b) in totals.items():
                print(f'total [{t}]: {n} pages, {c} text nodes checked, {b} pages failing')
    finally:
        server.shutdown()
        if args.keep:
            print(f'scratch kept: {scratch}')
        else:
            shutil.rmtree(scratch, ignore_errors=True)
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
