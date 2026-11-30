---
title: 7. Masks
---

# 7. Masks

**Goal:** freeze the solid cells of a field with a mask passed to every stepper call, and know what the stage state
holds in those cells.

Immersed-boundary solvers keep solid cells in the field, and the integrator must leave them alone. Every kernel, and
every stepper call, takes an optional **mask**: an array with the field's bounds and one or more components. A cell is
active where the mask is negative, as with ADAM's level-set distance $\phi$, which is negative in the fluid.

## The mask

<<< @/examples/snippets/masks-mask.F90{fortran}

## The step

<<< @/examples/snippets/masks-step.F90{fortran}

- Pass the same mask to all four calls. `begin_step` copies $q^n$ only where it is active, and `finish_step` updates
  only there.
- With several mask components, `mask_comp=` picks one; the default is the last (ADAM's "all solids" summary).
- The residual can be computed everywhere: whatever it holds in solid cells, the masked update ignores.
- The program runs `ssp-33` in its two-register form, whose stage state is `q` itself: that is why it fills the ghost
  cells of `q` and evaluates the residual on `q`.

## Running it

<<< @/examples/snippets/masks-result.F90{fortran}

<<< @/examples/output/masks.txt{text}

Block 3 kept every value bit for bit.

## What you learned

- A mask has the field's bounds; a cell is active where the mask is negative.
- `mask_comp` picks the component of a mask with several; the default is the last.
- The same mask goes to all four stepper calls.
- The residual may be computed everywhere: the masked update ignores the solid cells.

Reference: [Concepts: masks](/guide/concepts#masks), [Stepper: masks](/reference/stepper#masks).

## Try this

- **Half a block.** Make only the first 8 cells of block 3 solid, `mask(:,1:8,:,:,3) = 1._R_P`: block 3 prints 8 of
  16 cells changed.
- **Two mask components.** Allocate the mask with 2 components and make block 3 solid in the second only,
  `mask(2,:,:,:,3) = 1._R_P`. Block 3 stays frozen: the default component is the last. Add `mask_comp=1` to the four
  calls and all 16 cells of block 3 change.
- **The Butcher form.** Initialise with `FORM_BUTCHER`, take `u` as in chapter 5 (`q` when `stage_state_is_q(k)`,
  else `stage_state()`), and fill the ghosts and evaluate the residual on `u`. Block 3 still prints 0 of 16.

## Pitfalls

- **A call without the mask.** Which call does the work depends on the form, so a mask missing from one of them
  updates the solid cells in some forms. In this program's two-register form, dropping the mask from `end_stage`
  changes all 16 cells of block 3. Fix: pass the same `mask` (and `mask_comp`) to all four calls.
- **The sign convention.** A cell is active where the mask is **negative**; zero is solid. With `mask = 0._R_P`
  every block prints 0 of 16 cells changed. Fix: negative in the fluid; map a 0/1 flag to −1/+1.
- **Stale masked cells of a Butcher stage state.** The Butcher form builds the stage state in a register, and leaves
  its masked cells as they were. A residual whose stencil reaches into a solid block reads those stale values: in the
  Butcher variant of the third exercise, the first cell of block 4 ends at −0.9987 with `masked_q=.true.`, and at a
  value that depends on the register's earlier content without it (−2.08E-03 in our run). Fix: `initialize(..., masked_q=.true.)`, and the masked cells of every stage state hold
  $q^n$ ([Stepper: masks](/reference/stepper#masks)).

<details><summary>The whole program</summary>

<<< @/examples/snippets/masks.F90{fortran}

</details>

Next: [8. The flux register](./08-flux-register).
