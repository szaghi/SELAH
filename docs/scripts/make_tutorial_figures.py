#!/usr/bin/env python3
"""Draw the figures of SELAH's tutorial (docs/tutorial/NN-*.md) from what its programs printed.

Why this script exists: a chapter whose result is a curve shows it as a figure, and the figure must be what the
chapter's own program computed. The programs print their data (scripts/docs_examples.sh keeps each run's standard
output in docs/examples/output/<id>.txt, the file the page includes as "Running it"), and this script parses those
files: the figure and the printed numbers cannot drift apart.

Writes, into --out (default docs/public/tutorial), each figure with its silver-ink twin <name>-dark.png, drawn by the
same code inside figure_theme.theme("dark") (the docs theme shows the twin in the dark theme):

    t11-limiters.png   the lowest density of every step's stage states, the limiter's step f_k dt against f_k dt / 2
    t12-additive.png   the error of lie and strang against the step: advection (the stepper) and an exact cooling
    t13-particles.png  the Gauss residual per step: the direct deposit of q v against the stage currents' bound
    t14-decay.png      the energy of a pulse entering an absorbing layer: psi's decay exact (decay=) or explicit
    t15-leapfrog.png   the computational mode per step, leapfrog against leapfrog-raw, from a start without start-up

Usage, from the repository root, after `bash scripts/docs_examples.sh`:

    ~/.venvs/astro/bin/python docs/scripts/make_tutorial_figures.py [--outputs docs/examples/output]
        [--out docs/public/tutorial] [--theme {light,dark,both}] [--only NAME ...]

NAME is a figure's name without .png (t11-limiters, ...). The output is deterministic: no software version
in the PNGs' metadata, so a rerun on one machine writes the same bytes. Needs numpy and matplotlib.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use('Agg')
sys.path.insert(0, str(Path(__file__).resolve().parent))
import selah_palette as P  # noqa: E402

mpl.rcParams['figure.facecolor'] = P.WASHI
mpl.rcParams['savefig.facecolor'] = P.WASHI
mpl.rcParams['font.size'] = 9
mpl.rcParams['legend.fontsize'] = 8
import matplotlib.pyplot as plt  # noqa: E402

from figure_theme import THEMES, theme, themes  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DPI = 110
META = {'Software': None}  # no matplotlib version in the PNG: the bytes depend on the drawing only


def save(fig: plt.Figure, out: Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f'{name}.png', dpi=DPI, bbox_inches='tight', metadata=META)
    plt.close(fig)


class Tutorial:
    def __init__(self, outputs: Path, out: Path) -> None:
        self.outputs, self.out = outputs, out
        self.dark = False

    def colour(self, light: str, dark: str) -> str:
        return dark if self.dark else light

    def t11_limiters(self) -> None:
        """limiters.txt: the floor RHO_MIN and the table 'step, lowest density at tau_k = f_k dt, at f_k dt / 2'."""
        text = (self.outputs / 'limiters.txt').read_text()
        rows = np.array([[float(x) for x in ln.split()] for ln in text.splitlines()
                         if re.fullmatch(r'\s*\d+\s+\S+\s+\S+\s*', ln)])
        floor = float(re.search(r'RHO_MIN =\s*(\S+)', text)[1])
        step, exact, half = rows[:, 0], rows[:, 1], rows[:, 2]
        fig, ax = plt.subplots(figsize=(7.2, 3.2))
        ax.axhspan(min(half.min(), 0.) * 1.15, 0., color='0.85', lw=0, zorder=0)
        ax.axhline(0., color='0.3', lw=0.8)
        ax.axhline(floor, color='0.4', lw=0.8, ls='--')
        ax.text(1.01, floor, r'floor $\rho_{min}$', transform=ax.get_yaxis_transform(), va='center', ha='left',
                fontsize=8, color='0.3')
        ax.text(0.015, 0.55, 'negative density', transform=ax.transAxes, va='center', ha='left', fontsize=8,
                color='0.3')
        ax.plot(step, exact, '-o', color=self.colour(P.BLUE, P.BLUE_D), ms=4, lw=1.2,
                label=r'limiter at $\tau_k = f_k\,\Delta t$ (the step of stage $k$)')
        ax.plot(step, half, '--s', color=self.colour(P.UMBER, P.UMBER_D), ms=4, lw=1.2,
                label=r'limiter at $\tau_k = f_k\,\Delta t / 2$')
        ax.set_xlabel('step (ssp-54, Butcher form, Courant number 1)')
        ax.set_ylabel('lowest density of the\nstep\'s stage states')
        ax.set_xticks(step)
        ax.set_xlim(0.5, step[-1] + 0.5)
        ax.set_ylim(min(half.min(), 0.) * 1.15, max(exact.max(), half.max()) * 1.25)
        ax.grid(alpha=0.3)
        ax.legend(loc='lower right', frameon=False)
        save(fig, self.out, 't11-limiters')

    def t12_additive(self) -> None:
        """additive.txt: the table 'steps, dt, error of lie, error of strang'."""
        text = (self.outputs / 'additive.txt').read_text()
        rows = np.array([[float(x) for x in ln.split()] for ln in text.splitlines()
                         if re.fullmatch(r'\s*\d+(\s+\S+){3}\s*', ln)])
        dt, lie, strang = rows[:, 1], rows[:, 2], rows[:, 3]
        cl, cs = self.colour(P.BLUE, P.BLUE_D), self.colour(P.UMBER, P.UMBER_D)
        fig, ax = plt.subplots(figsize=(6.0, 3.6))
        ax.loglog(dt, lie, '-o', color=cl, ms=4, lw=1.2, label='lie')
        ax.loglog(dt, strang, '-s', color=cs, ms=4, lw=1.2, label='strang')
        # slope guides through the finest point of each curve, shifted down by a factor 2
        ax.loglog(dt, lie[-1] / 2 * (dt / dt[-1]), ':', color='0.45', lw=1.0)
        ax.loglog(dt, strang[-1] / 2 * (dt / dt[-1]) ** 2, ':', color='0.45', lw=1.0)
        ax.text(dt[1], lie[-1] / 2 * dt[1] / dt[-1] / 1.6, 'slope 1', fontsize=8, color='0.3', ha='center',
                va='top')
        ax.text(dt[1], strang[-1] / 2 * (dt[1] / dt[-1]) ** 2 / 1.6, 'slope 2', fontsize=8, color='0.3',
                ha='center', va='top')
        ax.set_xlabel(r'step $\Delta t$ (advection with ssp-54, exact cooling, $t = 0.25$)')
        ax.set_ylabel('largest error against\nthe reference')
        t_end = round(dt[0] * rows[0, 0], 2)  # the printed dt has 3 digits: the final time from the step counts
        ax.set_xticks(dt, [f'1/{round(n / t_end)}' for n in rows[:, 0]])
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        ax.grid(alpha=0.3)
        ax.legend(loc='lower right', frameon=False)
        save(fig, self.out, 't12-additive')

    def t13_particles(self) -> None:
        """particles.txt: per step, the stage currents' flags (|G| < 1e-12) and the direct deposit's largest |G|."""
        text = (self.outputs / 'particles.txt').read_text()
        tol = float(re.search(r'< (\S+) at stages', text)[1])
        rows = [ln.split() for ln in text.splitlines() if re.fullmatch(r'\s*\d+(\s+[TF])+\s+\S+\s*', ln)]
        step = np.array([int(r[0]) for r in rows])
        direct = np.array([float(r[-1]) for r in rows])
        held = all(all(f == 'T' for f in r[1:-1]) for r in rows)
        cd, cs = self.colour(P.UMBER, P.UMBER_D), self.colour(P.BLUE, P.BLUE_D)
        fig, ax = plt.subplots(figsize=(6.4, 3.4))
        ax.semilogy(step, direct, '-s', color=cd, ms=4, lw=1.2,
                    label='direct deposit of $q\\,v$: largest residual of the step')
        ax.axhline(tol, color=cs, lw=1.4, ls='--',
                   label=f'stage currents: below {tol:.0e} at every stage and step' if held else 'stage currents')
        ax.axhspan(1e-16, tol, color=cs, alpha=0.12, lw=0)
        ax.set_ylim(1e-16, direct.max() * 10)
        ax.set_xticks(step)
        scheme = text.splitlines()[1].split(',')[0]
        ax.set_xlabel(f'step ({scheme}, the particles a companion of the field)')
        ax.set_ylabel('Gauss residual,\nlargest over the cells')
        ax.grid(alpha=0.3)
        ax.legend(loc='center right', frameon=False)
        save(fig, self.out, 't13-particles')

    def t14_decay(self) -> None:
        """decay_layer.txt: the energy table (decay= and explicit) and the explicit run step by step until it stops."""
        lines = (self.outputs / 'decay_layer.txt').read_text().splitlines()
        dt = float(re.search(r', dt\s+(\S+)$', lines[1])[1])
        table = [ln.split() for ln in lines if re.fullmatch(r'\s*\d\.\d+\s+\S+\s+\S+\s*', ln)]
        t = np.array([float(r[0]) for r in table])
        exact = np.array([float(r[1]) for r in table])
        i = next(k for k, ln in enumerate(lines) if ln.startswith('explicit, step by step'))
        steps = []
        for ln in lines[i + 1:]:
            if not re.fullmatch(r'(\s+\S+E[+-]\d+)+\s*', ln):
                break
            steps += [float(x) for x in ln.split()]
        explicit = np.array([1.0] + steps)
        ce, cx = self.colour(P.BLUE, P.BLUE_D), self.colour(P.UMBER, P.UMBER_D)
        fig, ax = plt.subplots(figsize=(6.4, 3.4))
        ax.semilogy(t, exact, '-o', color=ce, ms=4, lw=1.2, label=r'$\psi$ with decay= (exact decay)')
        ax.semilogy(np.arange(len(explicit)) * dt, explicit, '-s', color=cx, ms=4, lw=1.2,
                    label=r'$\psi$ explicit, $-\lambda\psi$ in its residual (stopped once past $10^6$)')
        ax.axhline(1.0, color='0.5', lw=0.8, ls=':')
        ax.set_xlabel(r'$t$ (the centre of the pulse enters the layer, $x > 3/4$, at $t = 0.375$)')
        ax.set_ylabel('energy / energy at t = 0')
        ax.set_xlim(-0.02, t[-1] + 0.02)
        ax.grid(alpha=0.3)
        ax.legend(loc='center right', frameon=False)
        save(fig, self.out, 't14-decay')

    def t15_leapfrog(self) -> None:
        """leapfrog.txt: the computational mode per step, history = q at the start, leapfrog and leapfrog-raw."""
        text = (self.outputs / 'leapfrog.txt').read_text()
        rows = np.array([[float(x) for x in ln.split()] for ln in text.splitlines()
                         if re.fullmatch(r'\s*\d+\s+\S+E[-+]\d+\s+\S+E[-+]\d+\s*', ln)])
        step, plain, raw = rows[:, 0], rows[:, 1], rows[:, 2]
        cp, cr = self.colour(P.UMBER, P.UMBER_D), self.colour(P.BLUE, P.BLUE_D)
        fig, ax = plt.subplots(figsize=(6.4, 3.4))
        ax.semilogy(step, plain, '-D', color=cp, ms=3.5, lw=1.2, label='leapfrog (no filter)')
        ax.semilogy(step, raw, '-o', color=cr, ms=3.5, lw=1.2, label=r'leapfrog-raw ($\nu = 0.2$, $\alpha = 0.53$)')
        ax.semilogy(step, raw[0] * 0.8 ** (step - step[0]), ':', color='0.45', lw=1.0,
                    label=r"$(1 - \nu)^n$: the filter's damping per step")
        ax.set_xlabel('step (Courant number 0.4; the history set to q, no start-up)')
        ax.set_ylabel('computational mode,\nlargest over the cells')
        ax.grid(alpha=0.3)
        ax.legend(loc='lower left', frameon=False)
        save(fig, self.out, 't15-leapfrog')

    def cb_second_order(self) -> None:
        """second-order-kepler.txt and second-order-wave.txt: the error against the force evaluations, each scheme."""
        def table(name: str) -> list[list[str]]:
            return [ln.split() for ln in (self.outputs / name).read_text().splitlines()[2:] if ln.strip()]
        fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.8))
        cols = [self.colour(P.BLUE, P.BLUE_D), self.colour(P.UMBER, P.UMBER_D), self.colour(P.GREEN, P.GREEN_D),
                self.colour(P.PLUM, P.PLUM_D)]
        kepler: dict[str, list[tuple[float, float]]] = {}
        for r in table('second-order-kepler.txt'):
            if r[4] == 'below':     # rkn-1210: below the round-off of the test, not plotted
                continue
            kepler.setdefault(r[0], []).append((float(r[5]), float(r[4])))
        for i, (name, pts) in enumerate(kepler.items()):
            ev, er = zip(*pts)
            ls = '--' if name.startswith('butcher') else '-'
            axs[0].loglog(ev, er, 'o' + ls, color=cols[i % len(cols)], ms=4, lw=1.2,
                          label=name + (' (first-order form)' if name.startswith('butcher') else ''))
        axs[0].set_title("Kepler's orbit, e = 1/2: the error after a period", fontsize=10)
        wave: dict[str, list[tuple[float, float]]] = {}
        for r in table('second-order-wave.txt'):
            label = ' '.join(r[:-3])
            if r[-1] in ('unstable',) or r[-2] == 'below':
                continue
            wave.setdefault(label, []).append((float(r[-2]), float(r[-1])))
        for i, (name, pts) in enumerate(wave.items()):
            ev, er = zip(*pts)
            axs[1].loglog(ev, er, 'o' + ('--' if 'first' in name else '-'), color=cols[i % len(cols)], ms=4, lw=1.2,
                          label=name)
        axs[1].set_title('the wave equation, 64 cells: the largest error to t = 1', fontsize=10)
        for ax in axs:
            ax.set_xlabel('force evaluations')
            ax.set_ylabel('error')
            ax.grid(alpha=0.3, which='both')
            ax.legend(frameon=False, fontsize=8)
        save(fig, self.out, 'cb-second-order')


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--outputs', type=Path, default=ROOT / 'docs/examples/output')
    ap.add_argument('--out', type=Path, default=ROOT / 'docs/public/tutorial')
    ap.add_argument('--theme', choices=THEMES, default='both')
    ap.add_argument('--only', nargs='*')
    args = ap.parse_args()
    tut = Tutorial(args.outputs, args.out)
    jobs = {'t11-limiters': tut.t11_limiters, 't12-additive': tut.t12_additive, 't13-particles': tut.t13_particles,
            't14-decay': tut.t14_decay, 't15-leapfrog': tut.t15_leapfrog,
            'cb-second-order': tut.cb_second_order}
    for th in themes(args.theme):
        tut.dark = th == 'dark'
        with theme(th):
            for name, job in jobs.items():
                if args.only and name not in args.only:
                    continue
                print(f'{name} ({th})')
                job()
    return 0


if __name__ == '__main__':
    sys.exit(main())
