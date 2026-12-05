---
title: Splittings
---

# Build a custom splitting

[[toc]]

A splitting advances $u' = F_1(u) + F_2(u)$ by sub-flows of each part over fractions of the step. SELAH's catalogue
holds four symmetric compositions ([Schemes](/reference/schemes#splitting-schemes)); the stepper runs them by name with
`FORM_SPLITTING` ([Tutorial 6](/tutorial/06-splittings)). A composition the catalogue lacks is a
`splitting_composition` you build and drive yourself.

## A composition of your own

`palindrome(first, half, order)` builds a symmetric composition from its half sequence, up to and including the middle
flow; the flows alternate partitions from `first`. Suzuki's fivefold Strang composition,
$S(p h)\,S(p h)\,S((1-4p) h)\,S(p h)\,S(p h)$ with $p = 1/(4 - 4^{1/3})$, merges into 11 flows, against `strang` and
`blanes-moan-s6`:

<<< @/examples/snippets/cookbook_splittings-own.F90{fortran}

Drive any composition with its arrays: flow $m$ advances partition `sc%partition(m)` over `sc%coefficient(m)` of the
step. On the oscillator each flow is exact (the residual of each part does not depend on its own variables):

<<< @/examples/snippets/cookbook_splittings-flows.F90{fortran}

<<< @/examples/output/splittings-own.txt{text}

- The fractions of each partition sum to 1, the consistency of any composition.
- The Suzuki composition reaches order 4 with 11 flows; `blanes-moan-s6`, 13 flows, has an error 23 times smaller at
  the same steps.
- Each flow above is exact because neither part's residual depends on its own variables. The stepper's splitting
  form rests on the same assumption (its flows are forward-Euler steps of one partition), and takes the catalogue's
  names only.

![The observed orders of the four splittings on the pendulum, against the steps](/verification/splitting-orders.png)

*What a composition must reach: the four of the catalogue at their orders on the pendulum ([A4](/verification/accuracy/splittings)).*

## Additive splittings: which run backward

`additive_splitting` composes the stepper's field step with a flow of your own (cooling, a relaxation, a particle
step): [Composition](/reference/composition#additive-splitting-the-field-step-and-your-flow),
[Tutorial 12](/tutorial/12-additive). Every composition of order 3 or more runs a substep backward in time, which an
irreversible operator cannot do:

<<< @/examples/snippets/cookbook_splittings-additive.F90{fortran}

<<< @/examples/output/splittings-additive.txt{text}

- `backward()` is true for `yoshida-4` and both Blanes–Moan schemes: their negative fractions are backward substeps.
- `substep_time(m)` is the start of substep $m$ in each operator's own clock, the sum of the same operator's fractions
  before it: a backward substep moves that clock back.
- `substep_operator(m)` is `OPERATOR_FIELD` (a step of the stepper) or `OPERATOR_FLOW` (yours). The palindromes start
  with the flow by default (`first=`), so that `strang` runs the field step once.

Without `reversible=.true.`, `initialize` refuses a composition with a backward substep:

<<< @/examples/snippets/cookbook_splittings-refused.F90{fortran}

<<< @/examples/output/splittings-refused.txt{text}

Use `lie` or `strang` with an upwind or limited field step, cooling, diffusion or any other irreversible operator.
