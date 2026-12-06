---
title: An absorbing layer
---

# Add an absorbing layer

An absorbing layer (a perfectly matched layer's auxiliary fields, a sponge) carries a field $\psi' = g - \lambda\psi$
whose decay rate $\lambda$ is large inside the layer and 0 outside. Advance $\psi$ as a companion of the field stepper
and pass `decay=lambda`: the stepper integrates the decay exactly, and $\lambda\Delta t$ no longer limits the step.
[Tutorial 14](/tutorial/14-decay) is the long form, with the explicit run that blows up; the method:
[Stepper](/reference/stepper#a-decay-integrated-exactly).

The recipe on a 1-D pulse, $u_t + u_x = -\psi$, periodic, with the layer in $x > 3/4$ where $\psi' = \sigma u -
\lambda\psi$, $\lambda\Delta t = 50$ and $\sigma = \kappa(x)\lambda$ graded from 0 at the layer's edge:

<<< @/examples/snippets/cookbook_absorbing_layer-setup.F90{fortran}

<<< @/examples/snippets/cookbook_absorbing_layer-step.F90{fortran}

<<< @/examples/output/absorbing-layer.txt{text}

The pulse keeps its energy until it reaches the layer (its centre at $t = 0.375$), then loses 99 % of it by
$t = 0.75$; the step is $\lambda\Delta t = 50$ inside the layer throughout.

1. **A companion.** `sp%initialize_companion(st, ...)` gives $\psi$ the field's scheme and form; drive it through the
   same calls in the same stage window. `decay=` needs the Butcher form and an explicit scheme.
2. **The rate.** `lam` has $\psi$'s shape: $\lambda$ in the layer, 0 elsewhere, where the step is bitwise the
   explicit one.
3. **`decay=lam`** at every `begin_stage` of $\psi$ and at its `finish_step` (`end_stage` takes none).
4. **The source alone.** $\psi$'s residual is $g = \sigma u$; the stepper applies $-\lambda\psi$.

The explicit stages of the decay would need `dt` below `real_axis_bound() / maxval(lam)`, the second line of the
output: twenty times smaller here. The step is still the coupled system's: the source $\sigma u$ is stiff too, and
inside a stiff layer the coupled field–$\psi$ system has a smaller stable step than either part alone, so take `dt`
from the coupled limit ([Stepper](/reference/stepper#a-decay-integrated-exactly)).

`box_dim(bx, 1)` is the dimension of the box's rank-5 view that holds the field's dimension 1 (2 for a scalar field):
`bx%lo` and `bx%hi` of it are the interior's range, the loop of the residual.
