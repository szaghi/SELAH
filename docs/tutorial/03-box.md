---
title: 3. A field and a box
---

# 3. A field and a box

**Goal:** allocate a block-structured field with ghost cells in either layout, build the box a kernel loops over, and
check that a kernel writes the box and nothing else.

A block-structured solver stores a field as a pool of blocks. Each block has interior cells and a frame of ghost cells,
and each cell has `NV` components. SELAH's kernels take such an array in one of two layouts, and a **box**: the range
of cells they loop over. They write those cells, and nothing else.

## The field

<<< @/examples/snippets/box-field.F90{fortran}

Ghost cells sit on the cell indices, `1-NGC : N+NGC`; components and blocks start at 1. The pool (`NB = 4` blocks) may
be larger than the active set.

## The box

<<< @/examples/snippets/box-box.F90{fortran}

`box_interior(layout, nv, ni, nj, nk, ngc, blocks)` builds the box of the interior cells of the first `blocks` blocks,
every component:
- `lb` holds the array's lower bounds, which the kernels need to address it;
- `lo:hi` is the loop range.

## What a kernel writes

<<< @/examples/snippets/box-axpy.F90{fortran}

`selah_axpy(bx, a, x, y)` writes `y = y + a x` in the cells of the box. The program fills `y` with a sentinel first,
then counts the values that changed.

<<< @/examples/snippets/box-partition.F90{fortran}

`box_components(bx, v1, v2)` narrows a box to the components `v1..v2`: a partition of a splitting scheme, or the
passive scalars of a solver.

## The two layouts

<<< @/examples/snippets/box-vlast.F90{fortran}

- `LAYOUT_V_FIRST` is `(v,i,j,k,b)`, components innermost: the CPU layout.
- `LAYOUT_V_LAST` is `(b,i,j,k,v)`, blocks innermost: ADAM's device layout, where consecutive device threads read
  consecutive blocks.
- `component_dim(bx)` says which dimension holds the components.

## Running it

<<< @/examples/output/box.txt{text}

The kernel updated exactly the 144 interior values of the 3 active blocks. The ghost cells and the fourth block of the
pool kept the sentinel bit for bit, and so did component 1 when the box was narrowed to component 2. This is the
first clause of SELAH's stage contract: **a kernel never writes a ghost cell**. Ghost cells belong to the caller (see
[Concepts](/guide/concepts)).

![The box: the interior cells of 3 active blocks of a pool of 4, with their ghost cells](/guide/conv-box.png)

*This program's box in a plane of constant `k`: 4 × 3 interior cells per block, 2 ghost cells, the first 3 blocks of a
pool of 4. From [Concepts](/guide/concepts#the-box).*

## What you learned

- A field is a rank-5 array: components, three cell indices with their ghost cells, blocks.
- The box: `lb`, the array's lower bounds; `lo:hi`, the loop range; `box_interior` and `box_components` build it.
- The two layouts, `LAYOUT_V_FIRST` and `LAYOUT_V_LAST`, and `component_dim`.
- A kernel writes the cells of the box and nothing else: no ghost cell, no inactive block, no other component.

Reference: [Concepts](/guide/concepts), [Kernels](/reference/kernels).

## Try this

- **Activate the fourth block.** In the box region, pass `4_I4P` blocks to `box_interior`: `hi` ends in 4, 192 cells
  are updated, the partition updates 96, and `ghosts and block 4 untouched` prints `F`: block 4 is in the box now.
- **One ghost cell.** Set `NGC=1`: `lb` becomes `1 0 0 0 1`, the array shrinks from 2688 values to 960, and the kernel
  still updates exactly 144.
- **The other component.** Narrow the box to component 1 (`box_components(bx, 1_I4P, 1_I4P)`): 72 cells are updated,
  and the component-1 check prints 0, since component 1 is the one written.

## Pitfalls

- **Dummies without the field's bounds.** A field with ghost cells must reach the kernels with its own lower bounds.
  An assumed-shape dummy without bounds silently renumbers it from 1, and the interior is then off by `NGC`, with no
  error. Fix: declare the dummy with the bounds, as every SELAH dummy does: `q(bx%lb(1):, ..., bx%lb(5):)`.
- **An output that aliases an input.** `selah_axpy(bx, a, y, y)` is undefined: the kernels are written for distinct
  arrays, and nothing checks it ([Kernels](/reference/kernels#operations)). Fix: pass distinct arrays.
- **A stale box.** A box is passed at every call and never stored. The kernels never touch the blocks past
  `blocks_number`, so a block activated by a regrid keeps its values until the box includes it (the first exercise
  shows the box decides). Fix: rebuild the box whenever the active blocks change.

<details><summary>The whole program</summary>

<<< @/examples/snippets/box.F90{fortran}

</details>

Next: [4. The stepper](./04-stepper).
