---
title: 2. The catalogue
---

# 2. The catalogue

**Goal:** list SELAH's schemes and read, for each, its order, its SSP coefficient, the storage forms it runs in and
their register counts, and its coefficients.

SELAH ships a fixed catalogue: 115 explicit Runge–Kutta schemes, 53 diagonally implicit ones, 27 IMEX pairs, four
splittings, the two leapfrog schemes (`leapfrog` and `leapfrog-raw`) and `lie`, which only the additive splitting of a
field step with your own flow takes. Each comes with its coefficients, its order, its SSP coefficient and the storage
forms it can run in. This chapter prints the Runge–Kutta schemes, explicit, diagonally implicit and IMEX, and the
splittings; the leapfrog is in [Schemes](/reference/schemes#leapfrog), `lie` in
[Composition](/reference/composition).

## The Runge–Kutta schemes

<<< @/examples/snippets/catalogue-rk.F90{fortran}

- `RK_SCHEMES` lists the names. They are fixed-length strings padded with blanks, so `trim` them before passing them
  on.
- `registers_needed(scheme, form)` is the number of field-sized buffers a form needs, or −1 when the scheme has no
  such form. The Butcher form of an explicit scheme needs $s+1$: the stage state and one residual per stage.

![The stability regions of the classical fixed-step Runge–Kutta schemes, from their own polynomials](/verification/stability-rk-classical.png)

*The classical schemes: the explicit schemes of $s = p$ stages share one polynomial, the Taylor polynomial of the exponential, so `runge-2` and `heun-2` have one region, `rk4`, `ralston-4`, `shanks-4` and `jiang-shu-4` another; `butcher-6` (7 stages, order 6) reaches 2.86 on the real axis and has no interval on the imaginary one. The other families' regions: [Schemes](/cookbook/schemes).*

## A tableau

<<< @/examples/snippets/catalogue-tableau.F90{fortran}

The tableau of chapter 1, printed: the abscissae `c`, the matrix `a`, the weights `b`.

## Between coefficient forms

<<< @/examples/snippets/catalogue-convert.F90{fortran}

The implicit schemes are not in `RK_SCHEMES`: the diagonally implicit ones are listed by `DIRK_SCHEMES`, each with a
nonzero diagonal somewhere in $A$ (`is_explicit` false) and $s + 2$ registers in the Butcher form, one more than an
explicit scheme for the explicit part $E_i$
([Stiff terms](/cookbook/stiff#a-dirk-step)):

<<< @/examples/snippets/catalogue-dirk.F90{fortran}

The IMEX pairs, `IMEX_SCHEMES`, carry two tableaux in one `butcher_tableau`: the explicit one in `a`, `b`, `c`, the
implicit one in `a_im`, `b_im`, `c_im` (`is_additive` true), and $2s + 2$ registers in the Butcher form; those of
low-storage depth 2 or 3 (`imex_low_storage_depth`, the stages before each whose derivatives it needs, plus one) run
in $2r$ registers in `FORM_IMEX_LOW_STORAGE` ($-1$: no such form) ([IMEX pairs](/cookbook/imex)):

<<< @/examples/snippets/catalogue-imex.F90{fortran}

- `butcher_from_shu_osher_2r` converts the two-register coefficients back to a Butcher tableau. The difference is
  exactly zero: the conversion uses the summation order of ADAM's code.
- `is_explicit(bt)` says whether the tableau is strictly lower triangular.

## The splittings

<<< @/examples/snippets/catalogue-split.F90{fortran}

- `SPLITTING_SCHEMES` lists the names, blank-padded like `RK_SCHEMES`.
- `splitting(name)` returns the flows of a composition: which partition each flow advances (`partition`) and by what
  fraction of the step (`coefficient`). Both partitions add up to one whole step.

## Running it

<<< @/examples/output/catalogue.txt{text}

Read the table by rows. `ssp-104` needs 11 registers in Butcher form but 2 in Ketcheson's form. `rk4` and the 2N
schemes have no SSP coefficient: 0 means "not SSP" (or "not computed", for a tableau you build yourself). The last
table, `FIRK_SCHEMES`, holds the fully implicit schemes: `is_fully_implicit(bt)` is true and their `a(1,2)` is not
zero; every stage couples every other, so they have no Butcher form and run in `FORM_FULLY_IMPLICIT`, with $3s$
registers ([Stepper: fully implicit stages](/reference/stepper#fully-implicit-stages)).

![The order conditions of every Runge–Kutta scheme of the catalogue](/verification/order-conditions.png)

*The `order` column, checked: the largest residual of the order conditions up to the declared order (coloured), and of
the first conditions of the next order (grey), for every Runge–Kutta scheme of the catalogue. From
[A1](/verification/accuracy/order-conditions).*

## What you learned

- The catalogue: the explicit Runge–Kutta schemes, the diagonally implicit ones, the IMEX pairs and the splittings,
  by name (`RK_SCHEMES`, `DIRK_SCHEMES`, `IMEX_SCHEMES`, `SPLITTING_SCHEMES`, the `SCHEME_*` constants).
- A scheme's storage forms and their register counts: `registers_needed`, −1 for a form the scheme does not have.
- The SSP coefficient, and what its 0 means.
- The conversions between coefficient forms, exact to the bit.

Reference: [Schemes](/reference/schemes), [API: L0](/api/#l0-coefficients).

## Try this

- **Stability bounds.** In the Runge–Kutta loop, print `real_axis_bound(bt)` and `imag_axis_bound(bt)` as two more
  columns (`2F9.4` at the end of the format). euler and ssp-22 print 0 on the imaginary axis: no step is stable for a
  pure oscillation. lsrk-144 has the largest real-axis bound, 18.5215 (ssp-104 13.9170).
- **Strang from the other side.** In the splittings region, take `splitting(SCHEME_STRANG, first=2)` and print each
  flow's `partition(k)` and `coefficient(k)`: (2, 0.5), (1, 1), (2, 0.5), the same composition started on partition 2.
- **Kutta's rk4.** After the conversion, print `butcher(SCHEME_RK4)` with the loop of the tableau region, its format
  `3F7.3` replaced by `*(F7.3)` for 4 stages: `c` is 0, ½, ½, 1 and `b` is 1/6, 1/3, 1/3, 1/6.

## Pitfalls

- **An unknown name.** `butcher` and `splitting` of a name not in the catalogue return a tableau of 0 stages and a
  composition of 0 flows, without an error: `butcher('ssp54')` has `stages` = 0, and chapter 1's program with that name runs
  steps that change nothing (the error stays at 8.647E-01, observed orders 0). Fix: use the `SCHEME_*` constants, or
  check `stages > 0`.
- **A form the scheme does not have.** `registers_needed` returns −1, and a stepper initialised with that pair stops
  the program: `ERROR STOP selah stepper: scheme "ssp-33" has no form "williamson-2n"`. Fix: choose the form from the
  table above, or test `registers_needed(scheme, form) > 0` first.
- **The SSP coefficient is a lower bound.** `ssp_coefficient` is computed from the Shu–Osher coefficients SELAH
  stores. A different Shu–Osher representation of the same scheme can give a larger value, so a tableau you build
  yourself can print less than its published coefficient. For the catalogue the values match the published optimal
  ones ([P2](/verification/properties/ssp-coefficients)).

<details><summary>The whole program</summary>

<<< @/examples/snippets/catalogue.F90{fortran}

</details>

Next: [3. A field and a box](./03-box).
