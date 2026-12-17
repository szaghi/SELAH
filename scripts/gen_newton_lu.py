#!/usr/bin/env python3
"""Write the exact-width section of src/lib/selah_kernel_newton_lu.INC: the elimination unrolled by the preprocessor.

In the exact-width instances of the Newton kernels (NW_EXACT defined, NW_W the block width) every pivot column and every
back-substitution row of the per-cell Gaussian elimination is a preprocessor include with a constant index, so that
every index of the private block is a constant and the block stays in registers (#12 2.4's form). This script writes
that section for widths up to --width: the columns 1 .. width-1 (selah_kernel_newton_lu_col.INC) and the rows width .. 1
(selah_kernel_newton_lu_row.INC; the last row of a width is its division alone). It also keeps the include's header
saying which width the section reaches and how it was written.

Usage (from the repository root):

    python3 scripts/gen_newton_lu.py [--width 14] [--check]

--check writes nothing and exits 1 when the file differs from what the script would write. The width must match the
largest exact instance of selah_newton.F90 (update_block_*_w<N>); a larger width only adds unused branches.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

INC = Path(__file__).resolve().parent.parent / 'src/lib/selah_kernel_newton_lu.INC'
START = '#ifdef NW_EXACT\n'
END = '#else\n   !$acc loop seq\n   do l=1, NL_N - 1'
NOTE = '   ! The NW_EXACT section is written by scripts/gen_newton_lu.py --width {w}: edit the script, not the section.\n'


def section(width: int) -> str:
    """The NW_EXACT branch, from its #ifdef to the line before its #else."""
    out = ['#ifdef NW_EXACT']
    for col in range(1, width):
        out += [f'#if NW_W > {col}', f'#define NL_L {col}', '#include "selah_kernel_newton_lu_col.INC"', '#undef NL_L',
                '#endif']
    for row in range(width, 0, -1):
        out += [f'#if NW_W == {row}', f'   NL_D({row}) = NL_D({row}) / NL_M({row},{row})']
        if row < width:
            out += [f'#elif NW_W > {row}', f'#define NL_R {row}', '#include "selah_kernel_newton_lu_row.INC"',
                    '#undef NL_R']
        out += ['#endif']
    return '\n'.join(out) + '\n'


def rewrite(text: str, width: int) -> str:
    """The include with its exact-width section, its width in the header and the note on how it is written."""
    a = text.index(START)
    b = text.index(END)
    head = re.sub(r'\(NW_EXACT, NW_W <= \d+\)', f'(NW_EXACT, NW_W <= {width})', text[:a])
    head = re.sub(r'   ! The NW_EXACT section is written by scripts/gen_newton_lu\.py[^\n]*\n', '', head)
    return head + NOTE.format(w=width) + section(width) + text[b:]


def main() -> int:
    """Write the section, or with --check compare it."""
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--width', type=int, default=14, help='the largest exact width (default 14)')
    ap.add_argument('--check', action='store_true', help='compare only; exit 1 on a difference')
    args = ap.parse_args()
    if args.width < 1:
        ap.error('--width must be at least 1')
    text = INC.read_text()
    new = rewrite(text, args.width)
    if args.check:
        if new != text:
            print(f'gen_newton_lu: {INC.name} differs from --width {args.width}')
            return 1
        print(f'gen_newton_lu: {INC.name} is --width {args.width}')
        return 0
    INC.write_text(new)
    print(f'gen_newton_lu: {INC.name} written, --width {args.width}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
