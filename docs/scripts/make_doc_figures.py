#!/usr/bin/env python3
"""Draw the figures and write the result tables of SELAH's verification documentation from the report data.

Why this script exists: the verification pages show real results of the verification programs (src/tests/selah_vv_*
and the report-capable selah_test_* programs), not sketches. scripts/run_vv.sh runs them with SELAH_VV_DIR set; they
write their data there, and this script turns it into

* figures, docs/public/verification/<name>.png, each with its silver-ink twin <name>-dark.png drawn by the same code
  inside figure_theme.theme("dark") (the harness of the ADAM documentation, copied in docs/scripts/);
* result tables, docs/verification/_tables/<name>.md, included by the case pages (so the numbers on the pages are
  always those of the last report run).

A figure or table whose data is missing is skipped with a message.

Usage: make_doc_figures.py --data DIR [--out DIR] [--tables DIR] [--theme {light,dark,both}] [--only NAME ...]
Needs numpy and matplotlib.
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use('Agg')
sys.path.insert(0, str(Path(__file__).resolve().parent))
from selah_palette import LINES_DARK, LINES_LIGHT, STYLE as STYLE_LIGHT, STYLE_DARK, WASHI  # noqa: E402

mpl.rcParams['figure.facecolor'] = WASHI
mpl.rcParams['savefig.facecolor'] = WASHI
import matplotlib.pyplot as plt  # noqa: E402

from figure_theme import THEMES, theme, themes  # noqa: E402

DPI = 110
STYLE = dict(STYLE_LIGHT)  # swapped for STYLE_DARK while the dark twins are drawn (main)
RK = ['euler', 'ssp-22', 'ssp-33', 'ssp-54', 'ssp-104', 'rk4', 'lsrk-33', 'lsrk-54', 'lsrk-64', 'lsrk-74', 'lsrk-124',
      'lsrk-134', 'lsrk-144', 'heun-euler-21', 'cash-karp-54', 'dopri-54', 'calvo-65', 'feagin-108']
SPLIT = ['strang', 'yoshida-4', 'blanes-moan-s6', 'blanes-moan-s10']
ORDER = {'euler': 1, 'ssp-22': 2, 'ssp-33': 3, 'ssp-54': 4, 'ssp-104': 4, 'rk4': 4, 'lsrk-33': 3, 'lsrk-54': 4,
         'lsrk-64': 4, 'lsrk-74': 4, 'lsrk-124': 4, 'lsrk-134': 4, 'lsrk-144': 4,
         'heun-euler-21': 2, 'cash-karp-54': 5, 'dopri-54': 5, 'calvo-65': 6, 'feagin-108': 10,
         'strang': 2, 'yoshida-4': 4, 'blanes-moan-s6': 4, 'blanes-moan-s10': 6}
FORM_LABEL = {'butcher': 'Butcher', 'butcher-q': 'Butcher, stages on q', 'two-reg': 'two-register',
              'shu-osher-2r': 'two-register', '2n': 'Williamson 2N', 'williamson-2n': 'Williamson 2N',
              'ket': 'Ketcheson', 'ketcheson-2r': 'Ketcheson'}


def analysis_ssp() -> dict:
    """Scheme -> its SSP coefficient C as the tables print it, from notes/analysis-check.txt (#14 1.1): Kraaijevanger's
    radius of the Butcher arrays, for every tableau whatever its storage form; 0 is printed, not a dash."""
    text = (Path(__file__).resolve().parents[2] / 'notes/analysis-check.txt').read_text()
    block = text.split('# SSP coefficient C')[1].split('# checks')[0]
    out = {}
    for line in block.splitlines()[2:]:
        if not line.strip():
            continue
        name, c = line.split()[0], line.split()[4]
        out[name] = '∞' if c == 'unbounded' else ('0' if float(c) == 0 else f'{float(c):.4f}')
    return out


def analysis_linear() -> dict:
    """Scheme -> its linear order as the tables print it, from notes/analysis-check.txt (#14 1.6)."""
    text = (Path(__file__).resolve().parents[2] / 'notes/analysis-check.txt').read_text()
    block = text.split('# Linear order')[1].split('\nevery linear order')[0]
    out = {}
    for line in block.splitlines()[2:]:
        t = line.split()
        if len(t) >= 4:
            out[t[0]] = ' '.join(t[3:5]) if t[3] == '>=' else t[3]
    return out


def analysis_internal() -> list:
    """(scheme, form, amplification, z*, R4P floor, bound) from notes/analysis-check.txt (#14 1.2): the internal
    amplification of every explicit scheme in each form the stepper runs."""
    text = (Path(__file__).resolve().parents[2] / 'notes/analysis-check.txt').read_text()
    block = text.split('# Internal amplification')[1].split('\n\n')[0]
    out = []
    for line in block.splitlines()[2:]:
        t = line.split()
        out.append((t[0], t[1], float(t[2]), t[3] + t[4], float(t[5]), float(t[6])))
    return out


def ffloat(x: str) -> float:
    """A Fortran real: also the ES form without the E of a 3-digit exponent ('5.4+112')."""
    try:
        return float(x)
    except ValueError:
        return float(re.sub(r'(?<=[0-9.])([+-])(\d{3})$', r'E\1\2', x))


def style(s: str) -> tuple[str, str]:
    return STYLE.get(s, ('0.4', '.'))


def fmt(x: float) -> str:
    """A number for a table: 4 significant digits, scientific below 1e-3."""
    if not math.isfinite(x):
        return '—'
    return f'{x:.2e}' if (x != 0 and abs(x) < 1e-3) or abs(x) >= 1e4 else f'{x:.4g}'


def orders(steps: list[int], errs: list[float]) -> list[float]:
    """The observed order of each refinement; nan where an error is exactly 0 (gauss-4 at 64 steps, #19)."""
    return [math.log(errs[i] / errs[i + 1]) / math.log(steps[i + 1] / steps[i]) if errs[i] > 0 and errs[i + 1] > 0
            else math.nan for i in range(len(errs) - 1)]


def pairs(r: list[str], start: int, count: int) -> tuple[list[int], list[float]]:
    """The (steps, error) pairs of a report row, from column `start`."""
    return ([int(r[start + 2 * k]) for k in range(count)], [ffloat(r[start + 1 + 2 * k]) for k in range(count)])


def slope_guide(ax: plt.Axes, steps: list[int], err: float, p: int, label: str = '') -> None:
    """A dotted line of slope -p through (steps[0], err), labelled at its end."""
    x = np.array([steps[0], steps[-1]], dtype=float)
    ax.loglog(x, err * (x / x[0]) ** -p, ':', color='0.45', lw=0.9)
    ax.text(x[-1], err * (x[-1] / x[0]) ** -p * 1.3, label or f'order {p}', fontsize=7, color='0.35', ha='right',
            va='bottom')


def zero_floor(ax: plt.Axes, floor: float, x: float, text: str = 'exactly 0') -> None:
    """Mark the floor at which a log plot draws its zeros."""
    ax.axhline(floor, color='0.55', lw=0.7, ls=':')
    ax.text(x, floor * 1.6, text, fontsize=7, color='0.35', va='bottom')


class Figures:
    def __init__(self, data: Path, out: Path, tables: Path) -> None:
        self.data, self.out, self.tables = data, out, tables
        self.out.mkdir(parents=True, exist_ok=True)
        self.tables.mkdir(parents=True, exist_ok=True)
        self.dark = False

    # ---------------------------------------------------------------------------------------------------------- io
    def has(self, *names: str) -> bool:
        missing = [n for n in names if not (self.data / n).exists()]
        if missing:
            print(f'  skipped: missing {", ".join(missing)}')
            return False
        empty = [n for n in names if not self.rows(n)]  # a header only: e.g. the orders of an R4P build, skipped
        if empty:
            print(f'  skipped: no data in {", ".join(empty)}')
        return not empty

    def load(self, name: str) -> np.ndarray:
        return np.loadtxt(self.data / name, ndmin=2)

    def rows(self, name: str) -> list[list[str]]:
        return [ln.split() for ln in (self.data / name).read_text().splitlines() if ln and not ln.startswith('#')]

    def save(self, fig: plt.Figure, name: str) -> None:
        fig.savefig(self.out / f'{name}.png', dpi=DPI, bbox_inches='tight')
        plt.close(fig)

    def table(self, name: str, header: list[str], body: list[list[str]], note: str = '') -> None:
        if self.dark:
            return  # tables once, in the light pass
        lines = ['<!-- Generated by docs/scripts/make_doc_figures.py from the report data: do not edit. -->', '',
                 '| ' + ' | '.join(header) + ' |', '|' + '---|' * len(header)]
        lines += ['| ' + ' | '.join(r) + ' |' for r in body]
        if note:
            lines += ['', note]
        (self.tables / f'{name}.md').write_text('\n'.join(lines) + '\n')

    # -------------------------------------------------------------------------------------------- A1 conditions
    def order_conditions(self) -> None:
        if not self.has('order-conditions.dat'):
            return
        rows = self.rows('order-conditions.dat')
        names, at_p, above = [], [], []
        body = []
        for r in rows:  # scheme, order, largest residual over the trees up to p, over those of p + 1 (every rooted tree)
            name, p = r[0], int(r[1])
            names.append(name)
            at_p.append(float(r[2]))
            above.append(float(r[3]))
            body.append([f'`{name}`', str(p), fmt(at_p[-1]), fmt(above[-1])])
        fig, ax = plt.subplots(figsize=(9.6, 3.4))
        x = np.arange(len(names))
        ax.bar(x - 0.2, np.maximum(at_p, 1e-34), 0.4, color=[style(n)[0] for n in names], label='conditions up to $p$')
        ab = [a if math.isfinite(a) else np.nan for a in above]
        ax.bar(x + 0.2, ab, 0.4, color='0.7', label='first failing condition, order $p+1$')
        ax.set_yscale('log')
        ax.axhline(64 * 2.22e-16, color='0.3', lw=0.8, ls='--')
        ax.text(len(names) - 0.5, 64 * 2.22e-16 * 2, '64 ε (the bound)', ha='right', fontsize=8, color='0.3')
        ax.set_xticks(x, names, rotation=20, fontsize=8)
        ax.set_ylabel('largest residual')
        ax.legend(fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)
        ax.grid(axis='y', alpha=0.3)
        self.save(fig, 'order-conditions')
        self.table('order-conditions', ['Scheme', 'Order $p$', 'Largest residual, trees up to $p$',
                                        'Largest residual, trees of $p+1$'], body,
                   'Residuals in quadruple precision (R8P with nvfortran). Exact zero shows as 0.')

    # ------------------------------------------------------------------------------------------ A2/A3/A4 orders
    def _convergence(self, groups: dict[str, tuple[list[int], list[float]]], title: str, name: str,
                     xlabel: str = 'steps') -> None:
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        for key, (steps, errs) in groups.items():
            scheme = key.split(' ')[0]
            c, m = style(scheme)
            ax.loglog(steps, errs, m + '-', color=c, mfc='none', ms=5, lw=1.1, label=key)
        ax.set_xlabel(xlabel)
        ax.set_ylabel('error')
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.3, which='both')
        ax.legend(fontsize=7, ncol=2)
        self.save(fig, name)

    def scalar_orders(self) -> None:
        if not self.has('scalar-orders.dat'):
            return
        body = []
        for problem, ptitle in ((1, "$y' = -y$"), (2, "$y' = -y^2$")):
            groups = {}
            for r in self.rows('scalar-orders.dat'):
                if int(r[1]) != problem:
                    continue
                steps = [int(r[2 + 2 * k]) for k in range(5)]
                errs = [ffloat(r[3 + 2 * k]) for k in range(5)]
                groups[r[0]] = (steps, errs)
                body.append([f'`{r[0]}`', ptitle, str(ORDER[r[0]])] + [f'{o:.3f}' for o in orders(steps, errs)])
            self._convergence(groups, f'every scheme on {ptitle}, error at $t = 1$', f'scalar-orders-{problem}')
        self.table('scalar-orders', ['Scheme', 'Problem', 'Declared', 'Observed, 1st halving', '2nd', '3rd', '4th'],
                   body, 'Four halvings from 8 steps (from 2 for orders 5 and 6); the schemes of order 7 and more are '
                   'not run: their order is below the R8P rounding of their coefficients (`selah_test_schemes`).')

    def stepper_orders(self) -> None:
        if not self.has('stepper-orders.dat'):
            return
        groups, body = {}, []
        for r in self.rows('stepper-orders.dat'):
            steps = [int(r[2 + 2 * k]) for k in range(4)]
            errs = [ffloat(r[3 + 2 * k]) for k in range(4)]
            if r[1] == 'butcher':
                groups[r[0]] = (steps, errs)
            body.append([f'`{r[0]}`', FORM_LABEL.get(r[1], r[1]), str(ORDER[r[0]])] +
                        [f'{o:.3f}' for o in orders(steps, errs)] + [fmt(errs[-1])])
        self._convergence(groups, 'through the stepper (Butcher form): periodic advection, $t = 0.25$', 'stepper-orders')
        self.table('stepper-orders', ['Scheme', 'Form', 'Declared', 'Observed, 1st halving', '2nd', '3rd',
                                      'Finest error'], body)

    def splitting_orders(self) -> None:
        if not self.has('splitting-orders.dat'):
            return
        groups, body = {}, []
        for r in self.rows('splitting-orders.dat'):
            name, first, problem = r[0], int(r[1]), int(r[2])
            steps = [int(r[3 + 2 * k]) for k in range(4)]
            errs = [ffloat(r[4 + 2 * k]) for k in range(4)]
            if first == 1 and problem == 2:
                groups[name] = (steps, errs)
            body.append([f'`{name}`', 'oscillator' if problem == 1 else 'pendulum', str(first), str(ORDER[name])] +
                        [f'{o:.3f}' for o in orders(steps, errs)] + [fmt(errs[-1])])
        self._convergence(groups, 'splittings on the pendulum, error at $t = 1$', 'splitting-orders', 'steps per unit time')
        self.table('splitting-orders', ['Scheme', 'Problem', 'First partition', 'Declared', 'Observed, 1st halving',
                                        '2nd', '3rd', 'Finest error'], body)

    # ---------------------------------------------------------------------------------------------- A5 stability
    def stability(self) -> None:
        if not self.has('stability-summary.dat'):
            return
        rows = self.rows('stability-summary.dat')
        fig, axs2 = plt.subplots(2, 2, figsize=(11, 9))
        axs = axs2.ravel()
        panels = (('SSP schemes', ['euler', 'ssp-22', 'ssp-33', 'ssp-54', 'ssp-104']),
                  ('rk4 and the 2N schemes', ['rk4', 'lsrk-33', 'lsrk-54']),
                  ('the optimised 2N schemes', ['lsrk-64', 'lsrk-74', 'lsrk-124', 'lsrk-134', 'lsrk-144']),
                  ('the embedded pairs', ['heun-euler-21', 'cash-karp-54', 'dopri-54', 'calvo-65', 'feagin-108']))
        for ax, (title, names) in zip(axs, panels):
            for n in names:
                if not self.has(f'stability-{n}.dat'):
                    continue
                d = self.load(f'stability-{n}.dat')
                x = d[:241, 0]
                y = d[::241, 1]
                z = d[:, 2].reshape(241, 241)
                c, _ = style(n)
                ax.contour(x, y, z, levels=[1.0], colors=[c], linewidths=1.3)
                ax.plot([], [], color=c, label=n)
            ax.axhline(0, color='0.5', lw=0.6)
            ax.axvline(0, color='0.5', lw=0.6)
            ax.set_aspect('equal')
            ax.set_xlabel('Re $z$')
            ax.set_ylabel('Im $z$')
            ax.set_title(title + ': $|R(z)| = 1$', fontsize=10)
            ax.legend(fontsize=8, loc='upper left')
            ax.grid(alpha=0.25)
        axs[0].set_xlim(-16, 2)
        axs[0].set_ylim(-11, 11)
        axs[1].set_xlim(-5.5, 1.5)
        axs[1].set_ylim(-4, 4)
        axs[2].set_xlim(-20, 2)
        axs[2].set_ylim(-12, 12)
        axs[3].set_xlim(-5.5, 1.5)
        axs[3].set_ylim(-4, 4)
        self.save(fig, 'stability')
        body = []
        ssp, lin = analysis_ssp(), analysis_linear()
        for r in rows:
            body.append([f'`{r[0]}`', r[1], r[2], lin[r[0]], f'{ffloat(r[3]):.6f}', f'{ffloat(r[4]):.6f}',
                         ssp[r[0]], f'{-ffloat(r[3]) / int(r[1]):.4f}'])
        self.table('stability', ['Scheme', 'Stages', 'Order', 'Linear order', 'Real-axis limit',
                                 'Imaginary-axis limit', 'SSP coefficient $C$', 'Real limit / stages'], body)

    # --------------------------------------------------------------------------------------- P8 controller stability
    def controller(self) -> None:
        text = (Path(__file__).resolve().parents[2] / 'notes/analysis-check.txt').read_text()
        block = text.split('# Controller stability')[1].split('\nnot modelled')[0].splitlines()[2:]
        rows = [ln.split() for ln in block]
        names = ['elementary', 'pi', 'h211b', 'pi42']
        rho = np.array([[float(x) for x in r[5:9]] for r in rows])
        fig, ax = plt.subplots(figsize=(5.2, 0.19 * len(rows) + 1.2))
        im = ax.imshow(rho, aspect='auto', cmap='RdBu_r', vmin=0.5, vmax=1.5)
        ax.set_xticks(range(4), names, fontsize=8)
        ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=7)
        for i in range(len(rows)):
            for j in range(4):
                ax.text(j, i, f'{rho[i, j]:.2f}', ha='center', va='center', fontsize=6,
                        color='white' if abs(rho[i, j] - 1) > 0.3 else STYLE['ink'] if 'ink' in STYLE else 'black')
        fig.colorbar(im, ax=ax, label='spectral radius (< 1: stable)', shrink=0.6)
        ax.set_title('Controllers at the real-axis stability boundary', fontsize=10)
        self.save(fig, 'controller-stability')
        body = [[f'`{r[0]}`', f'{float(r[1]):.4f}', r[4]] +
                [(f'**{x}**' if float(x) > 1.02 else x) for x in r[5:9]] for r in rows]
        self.table('controller', ['Pair', '$z^*$', '$k$', '`elementary`', '`pi`', '`h211b`', '`pi42`'], body,
                   'Bold: unstable (spectral radius above 1.02). Within 0.02 of 1: marginal.')

    # ------------------------------------------------------------------------------------------ A1 error constants
    def error_constants(self) -> None:
        text = (Path(__file__).resolve().parents[2] / 'notes/analysis-check.txt').read_text()
        block = text.split('# Error constants')[1].split('\n\n')[0].splitlines()[2:]
        body = [[f'`{t[0]}`', t[1], t[2], t[3], t[4], t[5], t[6], t[7]] for t in (ln.split() for ln in block)]
        self.table('error-constants', ['Scheme', 'Kind', 'Stages', 'Order $p$', '$A^{(p+1)}$', r'$\max|\tau|$',
                                       '$A^{(p+2)}$', 'Index $s\,(A^{(p+1)})^{1/p}$'], body)
        block = text.split('# Pairs (')[1].split('\n\n')[0].splitlines()[2:]
        body = [[f'`{t[0]}`', t[1], t[2], t[3], t[4], t[5], t[6]] for t in (ln.split() for ln in block)]
        self.table('pairs', ['Pair', '$p$', r'$\hat p$', r'$\hat A^{(\hat p+1)}$', '$B$', '$C$', '$E$'], body)

    # ------------------------------------------------------------------------------------ A5 internal amplification
    def internal(self) -> None:
        rows = analysis_internal()
        stages = {r[0]: int(r[1]) for r in self.rows('stability-summary.dat')} if self.has('stability-summary.dat') \
            else {}
        fig, ax = plt.subplots(figsize=(8, 4.2))
        for form, mark in (('butcher', 'o'), ('shu-osher', 's'), ('williamson-2n', '^')):
            pts = [(stages.get(r[0], 0), r[2]) for r in rows if r[1] == form and r[0] in stages]
            if pts:
                ax.scatter(*zip(*pts), marker=mark, label=form, s=22)
        top, seen = [], set()
        for r in sorted(rows, key=lambda r: -r[2]):
            if r[0] in stages and r[0] not in seen:
                seen.add(r[0])
                top.append(r)
        for k, r in enumerate(top[:5]):  # one label per scheme, alternately left and right of the marker
            ax.annotate(r[0], (stages[r[0]], r[2]), fontsize=7, xytext=(6, -10) if k % 2 else (-50, 4),
                        textcoords='offset points')
        ax.set_yscale('log')
        ax.set_xlabel('stages')
        ax.set_ylabel(r'$\max_{z \in S_0,\,w} |\theta_w(z)|$')
        ax.set_title('Internal amplification of the explicit schemes', fontsize=10)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8, loc='lower right')
        self.save(fig, 'internal-amplification')
        body = [[f'`{r[0]}`', r[1], f'{r[2]:.4g}', f'${r[3]}$'.replace('i$', 'i$'), f'{r[4]:.1e}', f'{r[5]:.4g}']
                for r in rows]
        self.table('internal', ['Scheme', 'Form', 'Internal amplification', '$z^*$', 'R4P floor per step',
                                'Bound $B(z^*)$'], body)

    # --------------------------------------------------------------------------------------------------- P1 TVD
    def ssp_tvd(self) -> None:
        if not self.has('ssp-tvd-sweep.dat', 'ssp-tvd-summary.dat'):
            return
        data = defaultdict(list)
        for r in self.rows('ssp-tvd-sweep.dat'):
            data[r[0]].append((ffloat(r[1]), ffloat(r[2])))
        fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
        for ax, names, xl in ((axs[0], ['euler', 'ssp-22', 'ssp-33', 'ssp-54', 'ssp-104'], r'$\nu / C$'),
                              (axs[1], ['rk4', 'lsrk-33', 'lsrk-54'], r'$\nu$ (forward-Euler limit 1)')):
            for n in names:
                pts = np.array(data[n])
                c, m = style(n)
                ax.semilogy(pts[:, 0], np.maximum(pts[:, 1], 1e-17), m + '-', color=c, mfc='none', ms=4, lw=1.0,
                            label=n)
            ax.axvline(1.0, color='0.3', lw=0.8, ls='--')
            ax.set_xlabel(xl)
            ax.set_ylabel('largest one-step TV growth / TV$_0$')
            ax.set_ylim(1e-17, 2)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=8)
        axs[0].set_title('SSP schemes: TVD up to $\\nu = C$ (the dashed line), as proven', fontsize=10)
        axs[1].set_title('not SSP: no guarantee', fontsize=10)
        self.save(fig, 'ssp-tvd')
        body = []
        for r in self.rows('ssp-tvd-summary.dat'):
            c, t = ffloat(r[1]), ffloat(r[2])
            body.append([f'`{r[0]}`', f'{c:.4f}' if c > 0 else '— (not SSP)', f'{t:.3f}',
                         f'{t / c:.3f}' if c > 0 else '—'])
        self.table('ssp-tvd', ['Scheme', 'SSP coefficient $C$', 'TV first grows at $\\nu$', 'that $\\nu / C$'], body,
                   'Sweep step 0.05 C (0.05 for the schemes that are not SSP): a threshold is the first swept '
                   '$\\nu$ at which the total variation grew by more than 1000 ε.')

    # ------------------------------------------------------------------------------- P1 TVD with downwinding (#16)
    def downwind_tv(self) -> None:
        if not self.has('downwind-tv.dat'):
            return
        data = defaultdict(list)
        nu = {}
        for r in self.rows('downwind-tv.dat'):
            data[(r[0], r[2])].append((int(r[3]), ffloat(r[4])))
            if r[2] == 'Ftilde-onset':
                nu[r[0]] = ffloat(r[1])
        names = sorted({k[0] for k in data})
        fig, axs = plt.subplots(1, len(names), figsize=(4.0 * len(names), 3.6), sharey=True)
        for ax, n in zip(np.atleast_1d(axs), names, strict=True):
            for key, lab, ls in (('Ftilde', r'$\tilde F$ on its stages, $\nu = C$', '-'),
                                 ('Ftilde-onset', rf'$\tilde F$, $\nu = {nu.get(n, 0):.2f}\,C$ (onset)', '--'),
                                 ('F', r'$F$ on every stage, $\nu = C$', ':')):
                if (n, key) not in data:
                    continue
                pts = np.array(data[(n, key)])
                ax.plot(pts[:, 0], pts[:, 1], ls, lw=1.2, label=lab)
            ax.set_yscale('symlog', linthresh=1e-14)
            ax.set_xscale('log')
            ax.axhline(0.0, color='0.3', lw=0.6)
            ax.set_xlabel('step')
            ax.set_title(n, fontsize=10)
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7, loc='lower left')
        np.atleast_1d(axs)[0].set_ylabel('one step: (TV$_n$ - TV$_{n-1}$) / TV$_0$')
        self.save(fig, 'downwind-tv')

    # ------------------------------------------------------------------------------------------ P3 energy
    def splitting_energy(self) -> None:
        names = ['strang', 'yoshida-4', 'blanes-moan-s6', 'rk4', 'ssp-54']
        if not self.has(*[f'splitting-energy-{n}.dat' for n in names]):
            return
        fig, ax = plt.subplots(figsize=(7.2, 3.8))
        body = []
        for n in names:
            d = self.load(f'splitting-energy-{n}.dat')
            c, m = style(n)
            ax.semilogy(d[:, 0], np.maximum(d[:, 1], 1e-18), '-', color=c, lw=0.9, label=n)
            k = len(d) // 10
            first, last = d[:k, 1].max(), d[-k:, 1].max()
            body.append([f'`{n}`', 'splitting' if n in SPLIT else 'Runge–Kutta', fmt(first), fmt(last),
                         f'{last / first:.2f}'])
        ax.set_xlabel('$t$ (1000 periods, $\\Delta t = 0.1$)')
        ax.set_ylabel('largest $|H - H_0|$ per window')
        ax.set_title('harmonic oscillator: energy error', fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8, ncol=2)
        self.save(fig, 'splitting-energy')
        self.table('splitting-energy', ['Scheme', 'Kind', 'Max $|H-H_0|$, first tenth', 'Last tenth', 'Ratio'], body,
                   'Every step counted: the figure and the table plot the largest error in each of 400 windows of '
                   'the run (point samples would alias the fast oscillation of a splitting\'s energy error).')

    # ------------------------------------------------------------------------------------------- A9/P6 leapfrog
    LF_STYLE = {'leapfrog': 'ssp-22', 'RA': 'rk4', 'RAW-1/2': 'ssp-54', 'leapfrog-raw': 'lsrk-54'}
    LF_QUANT = {1: 'amplitude drift', 2: 'phase', 3: 'global', 4: 'amplitude at $t = 1$'}
    LF_PROB = {1: 'oscillation', 2: 'advection', 3: 'damped oscillation'}
    LF_DECL = {('leapfrog', 1, 2): 2, ('leapfrog', 2, 3): 2, ('leapfrog', 3, 3): 2, ('RA', 1, 1): 1, ('RA', 1, 2): 2,
               ('RA', 1, 4): 1, ('RA', 2, 3): 1, ('RAW-1/2', 1, 1): 3, ('RAW-1/2', 1, 2): 2, ('RAW-1/2', 1, 4): 2,
               ('RAW-1/2', 2, 3): 2, ('leapfrog-raw', 1, 2): 2}

    def leapfrog(self) -> None:
        if not self.has('leapfrog-orders.dat', 'leapfrog-modes.dat'):
            return
        body = []
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
        for r in self.rows('leapfrog-orders.dat'):
            name, prob, quant = r[0], int(r[1]), int(r[2])
            steps = [int(r[3 + 2 * k]) for k in range(5)]
            errs = [ffloat(r[4 + 2 * k]) for k in range(5)]
            decl = self.LF_DECL.get((name, prob, quant))
            body.append([f'`{name}`', self.LF_PROB[prob], self.LF_QUANT[quant], str(decl) if decl else '—'] +
                        [f'{o:.3f}' for o in orders(steps, errs)] + [fmt(errs[-1])])
            c, m = style(self.LF_STYLE[name])
            if prob == 1 and quant in (1, 2):
                ax = axs[0]
                ls = '-' if quant == 1 else '--'
                ax.loglog(steps, errs, m + ls, color=c, mfc='none', ms=5, lw=1.1, label=f'{name}, {self.LF_QUANT[quant]}')
            elif prob == 2:
                axs[1].loglog(steps, errs, m + '-', color=c, mfc='none', ms=5, lw=1.1, label=name)
        axs[0].set_title("oscillation $y' = iy$: amplitude drift (solid), phase error (dashed)", fontsize=10)
        axs[0].set_xlabel('steps per unit time')
        axs[1].set_title('advection, 32 cells, centred differences: time error at $t = 0.5$', fontsize=10)
        axs[1].set_xlabel('steps')
        for ax in axs:
            ax.set_ylabel('error')
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=7)
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        self.save(fig, 'leapfrog-orders')
        self.table('leapfrog-orders', ['Filter', 'Problem', 'Error', 'Declared', 'Observed, 1st halving', '2nd', '3rd',
                                       '4th', 'Finest error'], body,
                   'RA: $\\nu = 0.2$, $\\alpha = 1$; RAW-1/2: $\\nu = 0.2$, $\\alpha = 1/2$; `leapfrog-raw`: $\\nu = 0.2$, '
                   '$\\alpha = 0.53$ (amplitude first order with a small constant: no order declared). A declared order '
                   'passes within 0.15 on the finest halving.')
        # the amplification factors against omega dt
        fig, ax = plt.subplots(figsize=(6.6, 4.2))
        rows = self.rows('leapfrog-modes.dat')
        for name in self.LF_STYLE:
            x = [float(r[1]) for r in rows if r[0] == name]
            ap = [float(r[2]) for r in rows if r[0] == name]
            ac = [float(r[3]) for r in rows if r[0] == name]
            c, _ = style(self.LF_STYLE[name])
            ax.plot(x, ap, '-', color=c, lw=1.3, label=f'{name}, physical')
            ax.plot(x, ac, ':', color=c, lw=1.3, label=f'{name}, computational')
        ax.axhline(1, color='0.3', lw=0.8)
        ax.set_ylim(0.75, 1.2)
        ax.set_xlabel(r'$\omega\,\Delta t$')
        ax.set_ylabel('$|A|$')
        ax.set_title("amplification factors on $y' = i\\omega y$ (Williams 2009, eq. (11))", fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, ncol=2)
        self.save(fig, 'leapfrog-modes')

    # --------------------------------------------------------------------------------------- P4 telescoping
    def telescoping(self) -> None:
        if not self.has('telescoping.dat'):
            return
        worst = defaultdict(lambda: [0.0, 0.0])
        for r in self.rows('telescoping.dat'):
            k = (r[0], r[1])
            worst[k][0] = max(worst[k][0], ffloat(r[3]))
            worst[k][1] = max(worst[k][1], ffloat(r[4]))
        keys = list(worst)
        fig, ax = plt.subplots(figsize=(8.5, 3.4))
        x = np.arange(len(keys))
        ax.bar(x - 0.2, [max(worst[k][0], 1e-18) for k in keys], 0.4, color=[style(k[0])[0] for k in keys],
               label='weights stage_weight(k)')
        ax.bar(x + 0.2, [max(worst[k][1], 1e-18) for k in keys], 0.4, color='0.7', label='uniform weights 1/s')
        ax.set_yscale('log')
        ax.set_xticks(x, [f'{k[0]}\n{FORM_LABEL.get(k[1], k[1])}' for k in keys], fontsize=6.5, rotation=60)
        ax.set_ylabel('$|\\Delta m + \\Delta t \\sum_k w_k F_k|$')
        ax.legend(fontsize=8)
        ax.grid(axis='y', alpha=0.3)
        self.save(fig, 'telescoping')
        self.table('telescoping', ['Scheme', 'Form', 'Defect with stage_weight', 'Defect with uniform weights'],
                   [[f'`{k[0]}`', FORM_LABEL.get(k[1], k[1]), fmt(worst[k][0]), fmt(worst[k][1])] for k in keys],
                   'Largest over 4 steps of inflow/outflow advection. The weights of euler, ssp-22 and ssp-104 '
                   '(Ketcheson\'s $b_k = 1/10$) are uniform: for them the two columns agree, as they must.')

    # --------------------------------------------------------------------------------------------- C2 forms
    def forms(self) -> None:
        if not self.has('forms.dat'):
            return
        data = defaultdict(list)
        for r in self.rows('forms.dat'):
            data[(r[0], r[1])].append((int(r[2]), ffloat(r[3])))
        fig, ax = plt.subplots(figsize=(6.4, 3.6))
        body = []
        for (s, f), pts in data.items():
            p = np.array(pts)
            c, m = style(s)
            ax.semilogy(p[:, 0], np.maximum(p[:, 1], 1e-18), m + '-', color=c, mfc='none', ms=3, lw=0.9,
                        label=f'{s}, {FORM_LABEL.get(f, f)}')
            body.append([f'`{s}`', FORM_LABEL.get(f, f), fmt(p[:, 1].max())])
        ax.axhline(1000 * 2.22e-16, color='0.3', lw=0.8, ls='--')
        ax.set_xlabel('step')
        ax.set_ylabel('max $|q_{form} - q_{Butcher}|$ / max $|q|$')
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
        self.save(fig, 'forms')
        self.table('forms', ['Scheme', 'Form', 'Largest relative difference from the Butcher form, 40 steps'], body,
                   'Bound asserted: 1000 ε (the dashed line). A zero difference shows as 0.')

    # ----------------------------------------------------------------------------------- A6 additive splitting
    def line_colour(self, i: int) -> str:
        """The i-th categorical data colour of the current theme (selah_palette.LINES_*)."""
        return (LINES_DARK if self.dark else LINES_LIGHT)[i]

    def additive_orders(self) -> None:
        if not self.has('additive-orders.dat'):
            return
        rows = self.rows('additive-orders.dat')
        fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.0), gridspec_kw={'width_ratios': [1.15, 1.0, 0.9]})
        sty = {'lie': style('euler')}
        # (a) every composition, both flows exact
        for r in rows:
            if r[0] != 'exact':
                continue
            steps, errs = pairs(r, 4, 5)
            keep = [k for k, e in enumerate(errs) if e > 1e-13]  # blanes-moan-s10 reaches round-off at 32 steps
            c, m = sty.get(r[1], style(r[1]))
            ls = '-' if r[2] == 'flow' else '--'
            axs[0].loglog([steps[k] for k in keep], [errs[k] for k in keep], m + ls, color=c, mfc='none', ms=5,
                          lw=1.1, label=f'{r[1]}, {r[2]} first')
        axs[0].set_title('exact sub-flows: $u\' = Au + Bu$, $t = 1$', fontsize=10)
        axs[0].legend(fontsize=6.5, ncol=2, loc='upper center', bbox_to_anchor=(0.5, -0.16), frameon=False)
        # (b) lie and strang: exact field flow, the stepper as the field step, both terms time-dependent
        kinds = {'exact': ('exact field flow', '-', 'o'), 'rk4': ('field step rk4', '--', 's'),
                 'ssp-54': ('field step ssp-54', ':', 'D'), 'rk4-timed': ('rk4, both terms time-dependent', '-.', '^')}
        default_first = {'lie': 'field', 'strang': 'flow'}  # the stepper runs' order of the operators
        for r in rows:
            if r[0] not in kinds or default_first.get(r[1]) != r[2]:
                continue
            steps, errs = pairs(r, 4, 5)
            label, ls, m = kinds[r[0]]
            c = sty.get(r[1], style(r[1]))[0]
            axs[1].loglog(steps, errs, m + ls, color=c, mfc='none', ms=4.5, lw=1.0, label=f'{r[1]}, {label}')
        exact = {r[1]: pairs(r, 4, 5) for r in rows if r[0] == 'exact' and default_first.get(r[1]) == r[2]}
        timed = {r[1]: pairs(r, 4, 5) for r in rows if r[0] == 'rk4-timed'}
        slope_guide(axs[1], exact['lie'][0], math.sqrt(exact['lie'][1][0] * timed['lie'][1][0]), 1)
        slope_guide(axs[1], exact['strang'][0], exact['strang'][1][0] / 3, 2)
        axs[1].set_title('lie and strang with the caller\'s flow', fontsize=10)
        axs[1].legend(fontsize=6.5, ncol=2, loc='upper center', bbox_to_anchor=(0.5, -0.16), frameon=False)
        for ax in axs[:2]:
            ax.set_xlabel('steps')
            ax.set_ylabel('error at $t = 1$')
            ax.grid(alpha=0.3, which='both')
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        # (c) the stiff flow: the observed order of every halving against the stiffness k u0 dt of its coarser step
        groups = defaultdict(list)
        for r in rows:
            if r[0] == 'stiff':
                steps, errs = pairs(r, 4, 5)
                groups[(r[1], r[2])] += [(ffloat(r[3]) / n, o) for n, o in zip(steps, orders(steps, errs),
                                                                                strict=False)]
        for (name, first), pts in sorted(groups.items()):
            pts.sort()
            c, m = sty.get(name, style(name))
            axs[2].semilogx([p[0] for p in pts], [p[1] for p in pts], m, color=c, mfc='none' if first == 'flow' else c,
                            ms=4.5, label=f'{name}, {first} first')
        for p in (1, 2):
            axs[2].axhspan(p - 0.15, p + 0.15, color='0.85', lw=0, zorder=0)
        axs[2].set_ylim(0.5, 2.5)
        axs[2].set_yticks([1, 2])
        axs[2].set_xlabel('$k u_0 \\Delta t$ (the coarser step of each halving)')
        axs[2].set_ylabel('observed order')
        axs[2].set_title("stiff flow $-k u^2$ (exact), field $u$ (rk4)", fontsize=10)
        axs[2].grid(alpha=0.3)
        axs[2].legend(fontsize=7, loc='center right')
        fig.subplots_adjust(wspace=0.3)
        self.save(fig, 'additive-orders')

    # ------------------------------------------------------------------------------------ A7 particle sub-flows
    def particle_kepler(self) -> None:
        if not self.has('particle-kepler-orders.dat', 'particle-kepler-energy.dat'):
            return
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.0))
        for r in self.rows('particle-kepler-orders.dat'):
            steps, errs = pairs(r, 1, 4)
            c, m = style(r[0])
            axs[0].loglog(steps, errs, m + '-', color=c, mfc='none', ms=5, lw=1.1, label=f'{r[0]} ({ORDER[r[0]]})')
        axs[0].set_xlabel('steps per orbit')
        axs[0].set_ylabel('position error after one orbit')
        axs[0].set_title('Kepler orbit, $e = 0.5$: the declared orders', fontsize=10)
        axs[0].xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        energy = defaultdict(list)
        for r in self.rows('particle-kepler-energy.dat'):
            energy[r[0]].append((int(r[1]), ffloat(r[2])))
        for name, pts in energy.items():
            c, m = style(name)
            axs[1].semilogy([p[0] for p in pts], [p[1] for p in pts], m + '-', color=c, mfc='none', ms=3,
                            markevery=5, lw=1.1, label=name)
        axs[1].set_xlabel('orbit (256 steps each)')
        axs[1].set_ylabel('largest $|E - E_0|$ over the orbit\'s steps')
        axs[1].set_title('50 orbits: the energy error does not grow', fontsize=10)
        axs[0].grid(alpha=0.3, which='both')
        axs[1].grid(alpha=0.3)
        axs[0].legend(fontsize=7.5)
        axs[1].legend(fontsize=7.5, loc='center right')
        self.save(fig, 'particle-kepler')

    # ------------------------------------------------------------------------------------------- A8 pushers
    PUSHER_LABEL = {'boris-relativistic': 'relativistic Boris', 'vay': 'Vay', 'higuera-cary': 'Higuera–Cary'}

    def pushers(self) -> None:
        if not self.has('pushers-gyration.dat', 'pushers-steps.dat'):
            return
        fig, axs = plt.subplots(1, 3, figsize=(14, 3.9))
        g = self.load('pushers-gyration.dat')
        x = np.linspace(0, g[-1, 0], 400)
        axs[0].plot(x, x, ':', color='0.45', lw=1.0, label='exact rotation $\\omega\\Delta t$')
        axs[0].plot(x, 2 * np.arctan(x / 2), '-', color=self.line_colour(0), lw=1.2,
                    label='$2\\arctan(\\omega\\Delta t/2)$ (Boris 1970)')
        axs[0].plot(g[::3, 0], g[::3, 1], 'o', color=self.line_colour(0), mfc='none', ms=4.5, label='Boris, one push')
        axs[0].set_xlabel('$\\omega\\Delta t$')
        axs[0].set_ylabel('turning angle per step')
        axs[0].set_title('gyration phase: Boris in a pure $B$', fontsize=10)
        axs[0].legend(fontsize=7.5, loc='upper left')
        steps = defaultdict(list)
        for r in self.rows('pushers-steps.dat'):
            steps[(r[0], r[1])].append((int(r[2]), ffloat(r[3])))
        floor = 1e-19
        colour = {'boris-relativistic': self.line_colour(3), 'vay': self.line_colour(2),
                  'higuera-cary': self.line_colour(1)}
        marker = {'boris-relativistic': 'o', 'vay': 's', 'higuera-cary': '^'}
        for ax, case, title in ((axs[1], 'force-free', 'force-free, $\\gamma_0 = 10$, $qB\\Delta t/m = 0.1$'),
                                (axs[2], 'drift', '$E\\times B$ drift from $u_E$, $E/cB = 0.5$, '
                                                  '$qB\\Delta t/m = 1$')):
            for name in self.PUSHER_LABEL:
                pts = np.array(steps[(case, name)])
                ax.semilogy(pts[:, 0], np.maximum(pts[:, 1], floor), marker[name] + '-', color=colour[name],
                            mfc='none', ms=3.5, lw=1.0, markevery=3, label=self.PUSHER_LABEL[name])
            zero_floor(ax, floor, 1)
            ax.axhline(64 * 2.22e-16, color='0.3', lw=0.8, ls='--')
            ax.text(pts[-1, 0], 64 * 2.22e-16 * 1.6, '64 ε', ha='right', fontsize=7, color='0.3')
            ax.set_ylim(floor / 10, 1)
            ax.set_xlabel('step')
            ax.set_ylabel('$|u^n - u^0| / |u^0|$')
            ax.set_title(title, fontsize=10)
            ax.legend(fontsize=7.5, loc='center right')
        for ax in axs:
            ax.grid(alpha=0.3)
        fig.subplots_adjust(wspace=0.3)
        self.save(fig, 'pushers')

    # ------------------------------------------------------------------------------------ C8 companion states
    def companion_orders(self) -> None:
        if not self.has('companion-orders.dat'):
            return
        runs = defaultdict(list)
        for r in self.rows('companion-orders.dat'):
            runs[(r[0], r[1])].append((int(r[2]), ffloat(r[3]), ffloat(r[4]), ffloat(r[5])))
        diff = max(p[3] for pts in runs.values() for p in pts)
        fig, ax = plt.subplots(figsize=(7.4, 4.4))
        for (name, form), pts in runs.items():
            c, m = style(name)
            p = np.array(pts)
            label = name if form == 'butcher' else f'{name}, {FORM_LABEL.get(form, form)}'
            ax.loglog(p[:, 0], p[:, 1], '-' if form == 'butcher' else '--', color=c, lw=1.1, label=label)
            ax.loglog(p[:, 0], p[:, 2], m, color=c, mfc='none', ms=6 if form == 'butcher' else 9)
        ax.plot([], [], 'o', color='0.4', mfc='none', label='one state (markers)')
        ax.set_xlabel('steps')
        ax.set_ylabel('error at $t = 1$')
        what = 'exactly 0' if diff == 0 else fmt(diff)
        ax.set_title(f'field + companion (lines) and one state (markers): largest difference {what}', fontsize=9.5)
        ax.grid(alpha=0.3, which='both')
        ax.legend(fontsize=7, ncol=2, loc='lower left')
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        self.save(fig, 'companion-orders')

    # ------------------------------------------------------------------------------------- C9 stage currents
    def stage_currents(self) -> None:
        if not self.has('stage-currents.dat'):
            return
        runs = defaultdict(list)
        for r in self.rows('stage-currents.dat'):
            step, k, ns = int(r[2]), int(r[3]), int(r[4])
            runs[(r[0], r[1])].append((step if k == 0 else step - 1 + (k - 1) / ns, ffloat(r[5])))
        floor = 1e-19
        fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.0), sharey=True)
        for ax, current, title in ((axs[0], 'stage', 'stage currents (lookahead, stage_current)'),
                                   (axs[1], 'direct', 'direct deposit: each stage\'s own current $\\cos x\\,v$')):
            for name in RK:
                if not runs[(name, current)]:  # a scheme without stage currents (a zero a(k+1,k) or b_s)
                    continue
                pts = np.array(sorted(runs[(name, current)]))
                c, m = style(name)
                ax.semilogy(pts[:, 0], np.maximum(pts[:, 1], floor), m + ('-' if current == 'direct' else ''),
                            color=c, mfc='none', ms=3.5, lw=0.9, label=name)
            ax.axhline(64 * 2.22e-16, color='0.3', lw=0.8, ls='--')
            ax.text(10, 64 * 2.22e-16 * 1.6, '64 ε (the bound)', ha='right', fontsize=7, color='0.3')
            zero_floor(ax, floor, 0.1)
            ax.set_xlabel('step (stage states between the steps)')
            ax.set_title(title, fontsize=10)
            ax.grid(alpha=0.3)
        axs[0].set_ylim(floor / 10, 1)
        axs[0].set_ylabel('$|D + \\sin x - (D + \\sin x)^0|$')
        axs[1].legend(fontsize=7, ncol=2, loc='lower right')
        self.save(fig, 'stage-currents')

    # ---------------------------------------------------------------------------------------- P5 exact decay
    def decay(self) -> None:
        if not self.has('decay-stability.dat', 'decay-orders.dat'):
            return
        runs = defaultdict(list)
        for r in self.rows('decay-stability.dat'):
            runs[(r[0], r[1])].append((int(r[2]), ffloat(r[3])))
        fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.2))
        for (name, how), pts in runs.items():
            c, m = style(name)
            p = np.array(pts)
            axs[0].semilogy(p[:, 0], p[:, 1], m + ('-' if how == 'exact' else '--'), color=c, mfc='none', ms=3.5,
                            markevery=4, lw=1.0, label=name if how == 'exact' else None)
        axs[0].plot([], [], '-', color='0.4', label='decay= (exact)')
        axs[0].plot([], [], '--', color='0.4', label='$-\\lambda\\psi$ in the residual')
        axs[0].set_xlabel('step')
        axs[0].set_ylabel('max$(|u|, |\\psi|)$')
        axs[0].set_title('coupled pair at $\\lambda\\Delta t = 50$: bounded with decay=, explicit blows up',
                         fontsize=9.5)
        axs[0].set_ylim(1e-12, 1e180)
        axs[0].set_yticks([10.0 ** e for e in range(0, 181, 30)])
        axs[0].text(20, 0.02, 'decay=: every scheme with $c_i \\geq 0$, max $\\leq 1$', ha='right', va='top', fontsize=7.5, color='0.3')
        axs[0].legend(fontsize=7, ncol=2, loc='upper left')
        for r in self.rows('decay-orders.dat'):
            steps, errs = pairs(r, 1, 4)
            c, m = style(r[0])
            axs[1].loglog(steps, errs, m + '-', color=c, mfc='none', ms=5, lw=1.1, label=r[0])
        first = {r[0]: pairs(r, 1, 4) for r in self.rows('decay-orders.dat')}
        slope_guide(axs[1], first['euler'][0], first['euler'][1][0] * 2.5, 1)
        slope_guide(axs[1], first['rk4'][0], first['rk4'][1][0] / 3, 2)
        axs[1].set_xlabel('steps')
        axs[1].set_ylabel('error at $t = 1$')
        axs[1].set_title('order, $\\lambda = 2$: $\\min(p, 2)$ for every scheme', fontsize=10)
        axs[1].legend(fontsize=7, ncol=2, loc='lower left')
        axs[1].xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        for ax in axs:
            ax.grid(alpha=0.3, which='both')
        fig.subplots_adjust(wspace=0.25)
        self.save(fig, 'decay')


    # ------------------------------------------------------------------- the stability regions by family (pages)
    # The groups of the Runge–Kutta schemes as the home page's picker makes them (util.ts groupOf), from the facts:
    # SSP when the scheme has an SSP coefficient, low storage with the Williamson 2N form, an embedded pair with a
    # second set of weights, high order from order 7, classical otherwise.
    FAMILY_TITLE = {'rk-ssp': 'strong-stability preserving', 'rk-low': 'low storage (Williamson 2N)',
                    'rk-classical': 'classical, fixed step', 'rk-high': 'high order, fixed step',
                    'rk-embedded': 'embedded pairs'}

    def stability_families(self) -> None:
        if not self.has('stability-summary.dat'):
            return
        import json
        facts = json.loads((Path(__file__).resolve().parents[1] / '.vitepress/theme/infographics/facts.json').read_text())

        def group(s: dict) -> str:
            if s.get('ssp', 0) > 0:
                return 'rk-ssp'
            if 'williamson-2n' in s['registers']:
                return 'rk-low'
            if s.get('embedded', 0) > 0:
                return 'rk-embedded'
            return 'rk-high' if s['order'] >= 7 else 'rk-classical'
        groups: dict[str, list[str]] = {}
        for s in facts['schemes']:
            if s['family'] == 'rk':
                groups.setdefault(group(s), []).append(s['name'])
        coef = {r[0]: [ffloat(v) for v in r[6:]] for r in self.rows('stability-summary.dat')}
        order = {r[0]: int(r[2]) for r in self.rows('stability-summary.dat')}
        real = {r[0]: ffloat(r[3]) for r in self.rows('stability-summary.dat')}
        styles = ['-', '--', '-.', ':']

        def panel(ax: plt.Axes, names: list[str], title: str) -> None:
            names = sorted((n for n in names if n in coef), key=lambda n: (order[n], n))
            reach = max(abs(real[n]) for n in names)
            x = np.linspace(-1.25 * reach - 0.5, 3.0, 701)
            y = np.linspace(-1.25 * reach - 0.5, 1.25 * reach + 0.5, 701)
            zz = x[None, :] + 1j * y[:, None]
            colours = LINES_DARK if self.dark else LINES_LIGHT
            ymax, xmax = 1.0, 0.5
            for i, n in enumerate(names):
                a = np.abs(np.polyval(coef[n][::-1], zz))
                inside = a <= 1.0
                if inside.any():   # the window: the stable set's extent (its islands right of the axis included)
                    ymax = max(ymax, np.abs(y[inside.any(axis=1)]).max())
                    xmax = max(xmax, x[inside.any(axis=0)].max())
                col, ls = colours[i % len(colours)], styles[(i // len(colours)) % len(styles)]
                ax.contour(x, y, a, levels=[1.0], colors=[col], linewidths=1.2, linestyles=[ls])
                ax.plot([], [], ls, color=col, label=f'{n} ({order[n]})')
            ax.axhline(0, color='0.5', lw=0.6)
            ax.axvline(0, color='0.5', lw=0.6)
            ax.set_xlim(-1.1 * reach - 0.3, xmax + 0.4)
            ax.set_ylim(-1.1 * ymax, 1.1 * ymax)
            ax.set_aspect('equal')
            ax.set_xlabel('Re $z$')
            ax.set_ylabel('Im $z$')
            ax.set_title(title, fontsize=10)
            ax.grid(alpha=0.25)
            ax.legend(fontsize=7, loc='upper left', bbox_to_anchor=(1.01, 1.0), framealpha=0.85,
                      title='scheme (order)', title_fontsize=7)
        for key, title in self.FAMILY_TITLE.items():
            names = groups.get(key, [])
            if key == 'rk-embedded':   # three panels by order, each readable
                parts = (('order up to 5', lambda o: o <= 5), ('orders 6 and 7', lambda o: o in (6, 7)),
                         ('order 8 and up', lambda o: o >= 8))
                fig, axs = plt.subplots(3, 1, figsize=(7.5, 15))
                for ax, (sub, keep) in zip(axs, parts):
                    panel(ax, [n for n in names if keep(order.get(n, 0))], f'Runge–Kutta, {title}, {sub}: $|R(z)| = 1$')
            else:
                fig, ax = plt.subplots(figsize=(7.5, 5))
                panel(ax, names, f'Runge–Kutta, {title}: $|R(z)| = 1$')
            self.save(fig, f'stability-{key}')

    # -------------------------------------------------------------------------------------- A10 Magnus schemes
    MG_SYSTEM = {1: 'rotation, turning axis', 2: 'driven two-level system'}
    MG_ORDER = {'cf4-2': 4, 'cf4-3opt': 4, 'cf4-4': 4, 'cf6-5': 6, 'cf6-5b': 6, 'cf6-5opt': 6, 'cf8-11': 8,
                'adam-cfm4': 2}
    MG_MARK = 'os^vD<>*'

    def magnus(self) -> None:
        if not self.has('magnus-orders.dat'):
            return
        rows = self.rows('magnus-orders.dat')
        names = list(dict.fromkeys(r[0] for r in rows))
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
        body = []
        for r in rows:
            name, prob = r[0], int(r[1])
            steps, errs = pairs(r, 2, 6)
            i = names.index(name)
            ls = {2: '--', 4: '-', 6: '-.', 8: ':'}[self.MG_ORDER.get(name, 4)]   # the line style: the order
            colours = LINES_DARK if self.dark else LINES_LIGHT
            axs[prob - 1].loglog(steps, errs, self.MG_MARK[i % len(self.MG_MARK)] + ls, color=colours[i % len(colours)],
                                 mfc='none', ms=5, lw=1.1, label=name)
            obs = orders(steps, errs)
            body.append([f'`{name}`', self.MG_SYSTEM[prob], str(self.MG_ORDER.get(name, '—'))] +
                        [f'{o:.2f}' if e > 1e-13 else '—' for o, e in zip(obs, errs[1:])] + [fmt(errs[-1])])
        for prob, ax in ((1, axs[0]), (2, axs[1])):
            ax.set_title(f'{self.MG_SYSTEM[prob]}: the largest error over $t \\in [0, 4]$', fontsize=10)
            ax.set_xlabel('steps')
            ax.set_ylabel('error')
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=7, ncol=2)
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        self.save(fig, 'magnus-orders')
        self.table('magnus-orders', ['Scheme', 'System', 'Declared', '8→16', '16→32', '32→64', '64→128', '128→256',
                                     'Error at 256 steps'], body,
                   'The observed order of each halving; — where the finer error is below 1e-13 (round-off). '
                   "`adam-cfm4`: ADAM's CFM-4, each exponential a forward-Euler step (dashed); order 4 solid, 6 "
                   'dash-dotted, 8 dotted. The bound: within 0.15 of the declared order at 32→64 (order 4) and 16→32 '
                   '(orders 6 and 8), the finer error above 1e-13 (`selah_vv_magnus`).')

    # -------------------------------------------------------------------------------------- A11 DIRK schemes
    def dirk_orders(self) -> None:
        if not self.has('dirk-orders.dat'):
            return
        rows = self.rows('dirk-orders.dat')
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
        colours = LINES_DARK if self.dark else LINES_LIGHT
        body = []
        for i, r in enumerate(rows):
            name, p = r[0], int(r[1])
            steps = [int(r[2 + 3 * k]) for k in range(6)]
            en = [ffloat(r[3 + 3 * k]) for k in range(6)]
            ef = [ffloat(r[4 + 3 * k]) for k in range(6)]
            ls = {1: ':', 2: '--', 3: '-.', 4: '-', 5: '-'}[p]
            for ax, e in ((axs[0], en), (axs[1], ef)):
                ax.loglog(steps, e, 'os^vD<>*'[i % 8] + ls, color=colours[i % len(colours)], mfc='none', ms=4, lw=1.0,
                          label=f'{name} ({p})')
            on, of = orders(steps, en), orders(steps, ef)
            last = max(k for k in range(5) if en[k + 1] > 1e-12)  # the programs' rule, both modes
            lastf = max(k for k in range(5) if ef[k + 1] > 1e-12)
            body.append([f'`{name}`', str(p), f'{on[last]:.2f}', fmt(en[-1]), f'{of[lastf]:.2f}', fmt(ef[-1])])
        for ax, title in ((axs[0], 'newton_solver (iterations=0)'), (axs[1], 'fixed-point stages (iterations=p)')):
            ax.set_title(f'{title}: error at $t = 1$', fontsize=10)
            ax.set_xlabel('steps')
            ax.set_ylabel('largest error')
            ax.grid(alpha=0.3, which='both')
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        axs[1].legend(fontsize=7, loc='upper left', bbox_to_anchor=(1.01, 1.0), title='scheme (order)', title_fontsize=7)
        self.save(fig, 'dirk-orders')
        self.table('dirk-orders', ['Scheme', 'Order', 'Newton: observed', 'Newton: error at 256', 'Fixed-point: observed',
                                   'Fixed-point: error at 256'], body,
                   "The observed order of the last halving whose finer error is above 1e-12, in both modes (Newton's "
                   "tolerance is 1e-15); y' = -(y^2 - g^2)/5 + g' on [0, 1] (`selah_vv_dirk`).")

    def rkc(self) -> None:
        """A13: the RKC schemes' observed orders on the 1-D heat equation and their largest stable step, bisected on
        the 3-D one, against beta(s) (R8P report data)."""
        if not self.has('rkc-orders.dat', 'rkc-stability.dat'):
            return
        colours = LINES_DARK if self.dark else LINES_LIGHT
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
        body = []
        for i, r in enumerate(self.rows('rkc-orders.dat')):
            name, p, s = r[0], int(r[1]), int(r[2])
            steps = [int(r[3 + 2 * k]) for k in range(6)]
            err = [ffloat(r[4 + 2 * k]) for k in range(6)]
            axs[0].loglog(steps, err, 'os^vD<'[i % 6] + ('--' if p == 1 else '-'), color=colours[i % len(colours)],
                          mfc='none', ms=4, lw=1.0, label=f'{name}')
            obs = orders(steps, err)
            body.append([f'`{name}`', str(p), str(s), str(steps[0]), fmt(err[0]), fmt(err[-1]), f'{obs[-1]:.3f}'])
        axs[0].set_title('error at $t = 0.05$, from the first stable step', fontsize=10)
        axs[0].set_xlabel('steps')
        axs[0].set_ylabel('largest error')
        axs[0].grid(alpha=0.3, which='both')
        axs[0].legend(fontsize=7)
        rows = self.rows('rkc-stability.dat')
        sb = []
        for k, (kind, gain) in enumerate(((1, 1.936), (2, 0.653))):
            pts = [r for r in rows if r[0].startswith(f'rkc{kind}-')]
            ss = np.arange(2, 17)
            axs[1].plot(ss, gain * ss**2, ':', color=colours[k], lw=1.0, label=f'RKC{kind}: ${gain}\\,s^2$')
            axs[1].plot([int(r[1]) for r in pts], [ffloat(r[4]) * ffloat(r[3]) for r in pts], 'os'[k],
                        color=colours[k], mfc='none', ms=6, label=f'RKC{kind}: bisected $\\Delta t\\,\\lambda_{{max}}$')
            sb += [[f'`{r[0]}`', r[1], f'{ffloat(r[2]):.4f}', f'{ffloat(r[5]):.6f}'] for r in pts]
        axs[1].set_title('largest stable step on the 3-D heat equation', fontsize=10)
        axs[1].set_xlabel('stages $s$')
        axs[1].set_ylabel(r'$\beta(s)$')
        axs[1].grid(alpha=0.3)
        axs[1].legend(fontsize=7)
        self.save(fig, 'rkc')
        self.table('rkc-orders', ['Scheme', 'Order', 'Stages', 'First steps', 'Error there', 'Error at 32x',
                                  'Observed (last halving)'], body,
                   'u_t = u_xx + 2 on 63 cells to t = 0.05 against the exact solution of the semi-discrete system '
                   '(`selah_vv_rkc`).')
        self.table('rkc-stability', ['Scheme', 'Stages', 'beta(s)', 'Bisected dt lambda_max / beta'], sb,
                   'The largest dt keeping the highest mode of the 3-D heat equation (16^3 cells) below twice its '
                   'amplitude over 100 steps (`selah_vv_rkc`).')

    def firk(self) -> None:
        """A14: the fully implicit schemes with the caller's solve: orders on two non-stiff problems, and radau-iia-3
        and radau-iia-4 (#19) on van der Pol (eps = 1e-6), differential and algebraic variables (R8P report data)."""
        if not self.has('firk-orders.dat', 'firk-stiff.dat'):
            return
        colours = LINES_DARK if self.dark else LINES_LIGHT
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
        body = []
        for r in self.rows('firk-orders.dat'):
            name, prob, p = r[0], r[1], int(r[2])
            steps = [int(r[3 + 2 * k]) for k in range(6)]
            err = [ffloat(r[4 + 2 * k]) for k in range(6)]
            label = "y' = y cos t" if prob == 'cos' else "y' = -y^3"
            obs = orders(steps, err)
            floor = 1e-13 if name.endswith('-4') else 1e-12  # the four-stage schemes: one halving further (#19)
            last = next((o for s, e, o in zip(steps[1:][::-1], err[1:][::-1], obs[::-1]) if e > floor), obs[-1])
            body.append([f'`{name}`', label, str(p), fmt(err[0]), fmt(err[-1]), f'{last:.2f}'])
            if prob == 'cube':  # the family the colour, two stages dashed, three solid, four dotted
                fam = {'gauss': 0, 'radau': 3, 'lobat': 1}[name[:5]]
                line = {'2': '--', '3': '-', '4': ':'}[name[-1]]
                axs[0].loglog(steps, err, {0: 'o', 3: '^', 1: 's'}[fam] + line, color=colours[fam],
                              mfc='none', ms=4, lw=1.0, label=f'{name} (order {p})')
        axs[0].set_title("$y' = -y^3$ on $[0, 1]$: error at $t = 1$", fontsize=10)
        axs[0].set_xlabel('steps')
        axs[0].set_ylabel('error')
        axs[0].grid(alpha=0.3, which='both')
        axs[0].legend(fontsize=7)
        rows = self.rows('firk-stiff.dat')
        vdp = [r for r in rows if r[0] == 'vdp']
        vdp4 = [r for r in rows if r[0] == 'vdp-4']  # radau-iia-4 (#19, 1.2)
        steps = [int(r[1]) for r in vdp]
        for k, (col, lab) in enumerate(((2, 'differential $y_1$'), (3, 'algebraic $y_2$'))):
            axs[1].loglog(steps, [ffloat(r[col]) for r in vdp], 'os'[k] + '-', color=colours[k], mfc='none', ms=5,
                          lw=1.0, label=f'radau-iia-3, {lab}')
            if vdp4:
                axs[1].loglog([int(r[1]) for r in vdp4], [ffloat(r[col]) for r in vdp4], 'os'[k] + ':',
                              color=colours[k], mfc='none', ms=5, lw=1.0, label=f'radau-iia-4, {lab}')
        slope_guide(axs[1], steps, ffloat(vdp[0][2]), 5, 'order 5')
        slope_guide(axs[1], steps, ffloat(vdp[0][3]), 3, 'order 3')
        axs[1].set_title(r'van der Pol, $\varepsilon = 10^{-6}$, Radau IIA, against 20480 steps', fontsize=10)
        axs[1].set_xlabel('steps on $[0, 1/2]$')
        axs[1].set_ylabel('error at $t = 1/2$')
        axs[1].grid(alpha=0.3, which='both')
        axs[1].legend(fontsize=7)
        for ax in axs:  # the step counts as the ticks, no minor labels
            ticks = [2, 4, 8, 16, 32, 64]
            ax.set_xticks(ticks)
            ax.set_xticklabels([str(t) for t in ticks])
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        self.save(fig, 'firk')
        self.table('firk-orders', ['Scheme', 'Problem', 'Order', 'Error at 2 steps', 'Error at 64 steps',
                                   'Observed (last halving above 1e-12; four stages 1e-13)'], body,
                   'The caller solves the coupled stages by simplified Newton through the iteration window '
                   '(`selah_vv_firk`).')
        sb = [['van der Pol, radau-iia-3', r[1], fmt(ffloat(r[2])), fmt(ffloat(r[3]))] for r in vdp]
        sb += [['van der Pol, radau-iia-4', r[1], fmt(ffloat(r[2])), fmt(ffloat(r[3]))] for r in vdp4]
        for key, name in (('robertson', 'radau-iia-3'), ('robertson-4', 'radau-iia-4')):
            sb += [[f'Robertson to t = 40, {name}', r[1], f'{fmt(ffloat(r[2]))} (relative, against the reference)',
                    f'{fmt(ffloat(r[3]))} (mass)'] for r in rows if r[0] == key]
        self.table('firk-stiff', ['Case', 'Steps', 'Error, y1', 'Error, y2'], sb,
                   'Stiff problems with the caller\'s Newton (`selah_vv_firk`, R8P).')

    def imex_orders(self) -> None:
        """A12: the observed orders of the IMEX pairs in both modes, and Kaps' problem at eps = 1e-6 (R8P report data)."""
        if not self.has('imex-orders.dat'):
            return
        rows = self.rows('imex-orders.dat')
        kaps = {r[0]: r for r in self.rows('imex-kaps.dat')} if self.has('imex-kaps.dat') else {}
        fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))
        colours = LINES_DARK if self.dark else LINES_LIGHT
        body, kbody = [], []
        for i, r in enumerate(rows):
            name, p = r[0], int(r[1])
            steps = [int(r[2 + 3 * k]) for k in range(6)]
            en = [ffloat(r[3 + 3 * k]) for k in range(6)]
            ef = [ffloat(r[4 + 3 * k]) for k in range(6)]
            ls = {1: ':', 2: '--', 3: '-.', 4: '-', 5: '-'}[p]
            mk = 'os^vD<>*'[i % 8]
            for ax, e in ((axs[0], en), (axs[1], ef)):
                ax.loglog(steps, e, mk + ls, color=colours[i % len(colours)], mfc='none', ms=4, lw=1.0,
                          label=f'{name} ({p})')
            on, of = orders(steps, en), orders(steps, ef)
            last = max(k for k in range(5) if en[k + 1] > 1e-12)  # the programs' rule, both modes
            lastf = max(k for k in range(5) if ef[k + 1] > 1e-12)
            body.append([f'`{name}`', str(p), f'{on[last]:.2f}', fmt(en[-1]), f'{of[lastf]:.2f}', fmt(ef[-1])])
            if name in kaps:
                k = kaps[name]
                e2 = [ffloat(k[3 + 3 * j]) for j in range(6)]
                e1 = [ffloat(k[4 + 3 * j]) for j in range(6)]
                axs[2].loglog(steps, e2, mk + '-', color=colours[i % len(colours)], mfc='none', ms=4, lw=1.0)
                axs[2].loglog(steps, e1, mk + ':', color=colours[i % len(colours)], mfc='none', ms=4, lw=0.8)
                kbody.append([f'`{name}`', str(p), f'{orders(steps, e2)[2]:.2f}', fmt(e2[3]),
                              f'{orders(steps, e1)[2]:.2f}', fmt(e1[3])])
        for ax, title in ((axs[0], 'newton_solver (iterations=0)'), (axs[1], 'fixed-point stages (iterations=p)'),
                          (axs[2], "Kaps, eps = 1e-6: y2 (solid), y1 (dotted)")):
            ax.set_title(title, fontsize=10)
            ax.set_xlabel('steps')
            ax.set_ylabel('largest error at the end')
            ax.grid(alpha=0.3, which='both')
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        axs[1].legend(fontsize=7, loc='lower left', title='pair (order)', title_fontsize=7, ncol=2)
        self.save(fig, 'imex-orders')
        self.table('imex-orders', ['Pair', 'Order', 'Newton: observed', 'Newton: error at 256', 'Fixed-point: observed',
                                   'Fixed-point: error at 256'], body,
                   "The observed order of the last halving whose finer error is above 1e-12, in both modes; "
                   "y' = [-(y^2 - g^2)/5 + 3g'/4] + [-(y^3 - g^3)/45 + g'/4] on [0, 1] "
                   "(`selah_vv_imex`).")
        if kbody:
            self.table('imex-kaps', ['Pair', 'Order', 'y2 (differential): observed', 'y2: error at 64',
                                     'y1 (algebraic): observed', 'y1: error at 64'], kbody,
                       "Kaps' problem at eps = 1e-6, t in [0, 1], the observed order from 32 to 64 steps (finer, the "
                       "fourth-order pairs reach the floor of Newton's tolerance), each implicit stage solved by "
                       "newton_solver (`selah_vv_imex`).")

    def imex_pde(self) -> None:
        """A12: the IMEX pairs on advection-diffusion and on a stiff relaxation (eps = 1e-6 and 1e-12)."""
        if not self.has('imex-pde.dat'):
            return
        rows = self.rows('imex-pde.dat')
        fig, axs = plt.subplots(1, 2, figsize=(12, 4.4))
        colours = LINES_DARK if self.dark else LINES_LIGHT
        body = []
        for i, r in enumerate(rows):
            name, p = r[0], int(r[1])
            steps = [int(r[2 + 4 * k]) for k in range(4)]
            ead = [ffloat(r[3 + 4 * k]) for k in range(4)]
            er6 = [ffloat(r[4 + 4 * k]) for k in range(4)]
            er12 = [ffloat(r[5 + 4 * k]) for k in range(4)]
            col, mk = colours[i % len(colours)], 'os^vD<>*'[i % 8]
            axs[0].loglog(steps, ead, mk + '-', color=col, mfc='none', ms=4, lw=1.0, label=f'{name} ({p})')
            row = [f'`{name}`', str(p), f'{orders(steps, ead)[-1] if ead[-1] > 1e-10 else orders(steps, ead)[0]:.2f}',
                   fmt(ead[-1])]
            if max(er6) > 0:
                axs[1].loglog(steps, er6, mk + '--', color=col, mfc='none', ms=4, lw=0.8)
                axs[1].loglog(steps, er12, mk + '-', color=col, mfc='none', ms=4, lw=1.0, label=f'{name} ({p})')
                row += [f'{orders(steps, er6)[-1]:.2f}', f'{orders(steps, er12)[-1]:.2f}', fmt(er12[-1])]
            else:
                row += ['-', '-', '-']
            body.append(row)
        for ax, title in ((axs[0], 'advection-diffusion, diffusion number 819 .. 102'),
                          (axs[1], 'relaxation: eps = 1e-12 (solid), 1e-6 (dashed)')):
            ax.set_title(title, fontsize=10)
            ax.set_xlabel('steps')
            ax.set_ylabel('largest error, relative')
            ax.grid(alpha=0.3, which='both')
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        axs[0].legend(fontsize=7, loc='lower left', ncol=2, title='pair (order)', title_fontsize=7)
        axs[1].legend(fontsize=7, loc='lower left', title='pair (order)', title_fontsize=7)
        self.save(fig, 'imex-pde')
        self.table('imex-pde', ['Pair', 'Order', 'Advection-diffusion: observed', 'error at 256',
                                'Relaxation eps = 1e-6: observed', 'eps = 1e-12: observed', 'error at 256'], body,
                   "Against the semi-discrete exact solutions; the observed order of the last halving (of the first, "
                   "where the finer error is below 1e-10, the solves' floor); the relaxation for the pairs whose explicit "
                   "tableau is stable on the imaginary axis (`selah_vv_imex`).")

    def stability_dirk(self) -> None:
        if not self.has('dirk-tableaux.dat'):
            return
        lines = [ln.split() for ln in (self.data / 'dirk-tableaux.dat').read_text().splitlines()
                 if ln and not ln.startswith('#')]
        tabs, i = [], 0
        while i < len(lines):
            name, s = lines[i][0], int(lines[i][1])
            a = np.array([[ffloat(v) for v in lines[i + 1 + k]] for k in range(s)])
            b = np.array([ffloat(v) for v in lines[i + 1 + s]])
            tabs.append((name, a, b))
            i += s + 2
        x = np.linspace(-6.0, 26.0, 641)
        y = np.linspace(-20.0, 20.0, 641)
        zz = x[None, :] + 1j * y[:, None]

        def rfun(a: np.ndarray, b: np.ndarray) -> np.ndarray:
            st = []
            for r in range(len(b)):   # forward substitution of (I - z A) Y = 1, A lower triangular
                acc = np.ones_like(zz)
                for c in range(r):
                    acc = acc + zz * a[r, c] * st[c]
                st.append(acc / (1.0 - zz * a[r, r]))
            return 1.0 + zz * sum(b[r] * st[r] for r in range(len(b)))
        colours = LINES_DARK if self.dark else LINES_LIGHT
        styles = ['-', '--', '-.', ':']
        fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
        for k, (name, a, b) in enumerate(tabs):
            stiff = np.allclose(a[-1], b) or any(np.allclose(a[r], b) and not b[r + 1:].any() for r in range(len(b)))
            ax = axs[0] if stiff else axs[1]
            col, ls = colours[k % len(colours)], styles[(k // len(colours)) % len(styles)]
            ax.contour(x, y, np.abs(rfun(a, b)), levels=[1.0], colors=[col], linewidths=1.1, linestyles=[ls])
            ax.plot([], [], ls, color=col, label=name)
        for ax, title in ((axs[0], 'stiffly accurate'), (axs[1], 'not stiffly accurate')):
            ax.axhline(0, color='0.5', lw=0.6)
            ax.axvline(0, color='0.5', lw=0.6)
            ax.set_aspect('equal')
            ax.set_xlabel('Re $z$')
            ax.set_ylabel('Im $z$')
            ax.set_title(f'DIRK, {title}: $|R(z)| = 1$ (unstable inside, right of the axis)', fontsize=9)
            ax.grid(alpha=0.25)
            ax.legend(fontsize=7, loc='upper left', bbox_to_anchor=(1.01, 1.0), framealpha=0.85)
        self.save(fig, 'stability-dirk')

    def order_reduction(self) -> None:
        if not self.has('dirk-pr.dat'):
            return
        rows = self.rows('dirk-pr.dat')
        groups = {'stage order 1': [], 'stage order 2 (ESDIRK)': [], 'weak stage order 2 to 5': []}
        for r in rows:
            name = r[0]
            key = 'weak stage order 2 to 5' if name.startswith('wso-') else (
                'stage order 2 (ESDIRK)' if int(r[2]) >= 2 else 'stage order 1')
            groups[key].append(r)
        fig, axs = plt.subplots(1, 3, figsize=(15, 4.6), sharey=True)
        colours = LINES_DARK if self.dark else LINES_LIGHT
        body = []
        for ax, (title, rs) in zip(axs, groups.items()):
            for i, r in enumerate(rs):
                steps = [int(r[3 + 3 * k]) for k in range(5)]
                err = [ffloat(r[4 + 3 * k]) for k in range(5)]
                pred = [ffloat(r[5 + 3 * k]) for k in range(5)]
                col = colours[i % len(colours)]
                ax.loglog(steps, err, 'os^vD<>*p'[i % 9] + '-', color=col, mfc='none', ms=5, lw=1.0,
                          label=f'{r[0]} ({r[1]})')
                ax.loglog(steps, pred, '.', color=col, ms=3)
                keep = [k for k in range(4) if err[k + 1] > 1e-12]
                last = keep[-1] if keep else 0
                slope = np.log(err[last] / err[last + 1]) / np.log(2.0)
                dev = max(abs(e / p - 1.0) for e, p in zip(err, pred) if p > 1e-12)
                body.append([f'`{r[0]}`', r[1], r[2], f'{slope:.2f}', fmt(err[-1]), f'{dev:.1e}'])
            ax.set_title(f'{title}', fontsize=10)
            ax.set_xlabel('steps ($|\\lambda\\Delta t|$ from 2000 to 125)')
            ax.grid(alpha=0.3, which='both')
            ax.legend(fontsize=7, title='scheme (order)', title_fontsize=7)
            ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        axs[0].set_ylabel('error at $t = 1$')
        self.save(fig, 'order-reduction')
        self.table('order-reduction', ['Scheme', 'Order', 'Stage order', 'Observed order', 'Error at 80 steps',
                                       'Largest relative difference from the 100-digit prediction'], body,
                   'Prothero–Robinson, lambda = -1e4, g = sin(t + 1/2), t in [0, 1], 5 to 80 steps, each stage solved by '
                   'newton_solver; the observed order of the last halving whose finer error is above 1e-12; the '
                   'prediction is notes/dirk-imex-check.py with the published tableaux (`selah_vv_dirk`).')


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--data', type=Path, required=True)
    ap.add_argument('--out', type=Path, default=Path('docs/public/verification'))
    ap.add_argument('--tables', type=Path, default=Path('docs/verification/_tables'))
    ap.add_argument('--theme', choices=THEMES, default='both')
    ap.add_argument('--only', nargs='*')
    args = ap.parse_args()
    f = Figures(args.data, args.out, args.tables)
    # the order of every Runge-Kutta scheme the A1 report lists (its declared order, as selah_test_schemes prints it):
    # the schemes added after ORDER was typed (issue #11) take theirs from the data, not from a list to keep in step
    if (args.data / 'order-conditions.dat').exists():
        for r in f.rows('order-conditions.dat'):
            ORDER.setdefault(r[0], int(r[1]))
    jobs = {
        'order-conditions': f.order_conditions,
        'scalar-orders': f.scalar_orders,
        'stepper-orders': f.stepper_orders,
        'splitting-orders': f.splitting_orders,
        'stability': f.stability,
        'internal': f.internal,
        'error-constants': f.error_constants,
        'controller': f.controller,
        'ssp-tvd': f.ssp_tvd,
        'downwind-tv': f.downwind_tv,
        'splitting-energy': f.splitting_energy,
        'telescoping': f.telescoping,
        'forms': f.forms,
        'leapfrog': f.leapfrog,
        'additive-orders': f.additive_orders,
        'particle-kepler': f.particle_kepler,
        'pushers': f.pushers,
        'companion-orders': f.companion_orders,
        'stage-currents': f.stage_currents,
        'decay': f.decay,
        'magnus': f.magnus,
        'stability-families': f.stability_families,
        'dirk-orders': f.dirk_orders,
        'stability-dirk': f.stability_dirk,
        'order-reduction': f.order_reduction,
        'imex-orders': f.imex_orders,
        'rkc': f.rkc,
        'firk': f.firk,
        'imex-pde': f.imex_pde,
    }
    for th in themes(args.theme):
        f.dark = th == 'dark'
        STYLE.clear()
        STYLE.update(STYLE_DARK if f.dark else STYLE_LIGHT)
        with theme(th):
            for name, job in jobs.items():
                if args.only and name not in args.only:
                    continue
                print(f'{name} ({th})')
                job()
    return 0


if __name__ == '__main__':
    sys.exit(main())
