---
title: 5. Low-storage forms
---

# 5. Low-storage forms

**Goal:** run a scheme with two registers instead of the $s+1$ of its Butcher form, get the same solution to
round-off, and write the one branch the step loop needs for it.

The Butcher form of an $s$-stage scheme keeps $s+1$ field-sized registers. On a GPU, memory is the scarce resource,
and several schemes can be run with two:

| Form | Schemes | Registers | The update, at the end of stage k |
|---|---|---|---|
| `FORM_SHU_OSHER_2R` | `euler`, `ssp-22`, `ssp-33` | 2 | $q = a_k q^n + b_k q + \Delta t\, c_k R$ |
| `FORM_WILLIAMSON_2N` | `lsrk-33`, `lsrk-54` | 2 | $\Delta Q = A_k \Delta Q + \Delta t R$; $q = q + B_k \Delta Q$ |
| `FORM_KETCHESON_2R` | `ssp-104` | 2 | Ketcheson's recipe: Euler steps of $\Delta t/6$, a combination at stage 5 |

## The step loop

In these forms the stage state is `q` itself, advanced in place at every `end_stage`. The caller asks which array holds
the stage state with `stage_state_is_q(k)`:

<<< @/examples/snippets/low_storage-step.F90{fortran}

The program runs the advection of chapter 4 to $t = 0.25$ in 16 steps, once in the Butcher form and once in a
low-storage form of the same scheme, and prints the largest difference between the two solutions.

## Which form, then?

On a GPU, take the low-storage form when the scheme has one: less memory and fewer field passes per step
([Performance](/reference/performance)). Keep the Butcher form when you need the step residual `dq` (chapter 10), which
only it can compute, or a scheme that has no other form (`ssp-54`, `rk4`).

![The stability regions of the low-storage Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-low.png)

*Where the Williamson 2N schemes are stable: the longer ones (`lsrk-124` to `lsrk-144`) trade stages for a region that reaches far along the real or the imaginary axis, in the same two registers.*

## Running it

<<< @/examples/output/low_storage.txt{text}

Each scheme gives the same solution in both forms, to round-off (the forms add the same terms in a different order),
with a third of the registers or less.

![The relative difference between each low-storage form and its Butcher form, step by step](/verification/forms.png)

*Every low-storage form against the Butcher form of the same scheme, 40 steps, from
[C2](/verification/contracts/forms): the relative difference stays at round-off, under the bound (dashed).*

## What you learned

- The two-register forms: Shu–Osher (`euler`, `ssp-22`, `ssp-33`; `ssp-43` in three, with its error accumulator),
  Williamson 2N (`lsrk-33` to `lsrk-144`), Ketcheson (`ssp-104`), linear-SSP (`lssp-<s>`); an IMEX pair of depth 2 or
  3 runs in four or six (`FORM_IMEX_LOW_STORAGE`). The others run in the Butcher form only.
- In those forms the stage state is `q`, advanced in place at `end_stage`; `stage_state_is_q(k)` tells the loop which
  array to read.
- The same step loop serves every form.
- The forms agree to round-off, not bit for bit.

Reference: [Schemes: storage](/reference/schemes#storage), [Stepper: forms](/reference/stepper#forms).

## Try this

- **Other schemes.** Run `ssp-22`, `lsrk-33` and `ssp-104` (the `schemes` array; the forms stay in that order): the
  registers are 3 against 2, 4 against 2 and 11 against 2, and the differences 1.11E-15, 6.66E-16 and 4.66E-15.
- **More steps.** Set `NSTEPS=64`: the differences grow with the number of steps, to 5.22E-15, 1.67E-15 and 1.29E-14,
  and stay at round-off.

## Pitfalls

- **`stage_state()` in a low-storage form.** It is always null there: the state is `q`. Replace the branch by
  `u => st%stage_state()` and the program dies with a segmentation fault at the first stage of the low-storage run. Fix: ask
  `stage_state_is_q(k)` and take `q` when it is true.
- **A form the scheme does not have.** Ask for `ssp-33` in `FORM_WILLIAMSON_2N` and `initialize` stops:
  `ERROR STOP selah stepper: scheme "ssp-33" has no form "williamson-2n"`. Fix: pick the form from the table above, or
  test `registers_needed(scheme, form) > 0` (chapter 2).
- **A bitwise comparison across forms.** The low-storage forms add the same terms as the Butcher form in a different
  order, so a golden file written in one form does not match the other bit for bit. Fix: compare across forms with a
  tolerance; C2 uses $1000\,\varepsilon \max|q|$.

<details><summary>The whole program</summary>

<<< @/examples/snippets/low_storage.F90{fortran}

</details>

Next: [6. Splittings](./06-splittings).
