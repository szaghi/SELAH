---
title: Particles
---

# Couple PIC particles to a field solver

[[toc]]

Particles in a particle-in-cell solver advance one of two ways: in the field's Runge–Kutta stage loop, as a companion
of the field stepper, or with a two-level pusher staggered with the fields. [Tutorial 13](/tutorial/13-particles) builds
a 1-D plasma both ways; this page is the choice. The properties of each: [Particles](/reference/particles).

## In the field's stage loop

The particles are a second stepper, `sp%initialize_companion(st, ...)`, driven through the same calls in the same stage
window; their residual is the Lorentz force gathered at the stage positions. Two questions decide whether a scheme
can carry them: does it give charge-conserving stage currents, and up to which $\omega\Delta t$ is a gyration (or any
oscillation of the coupled system) stable?

<<< @/examples/snippets/cookbook_particles-route.F90{fortran}

<<< @/examples/output/particles-route.txt{text}

- `stage_current_admissible()` is true where every $a_{k+1,k}$ and $b_s$ is non-zero, the `stage currents` column above: 73 of
  the 106 explicit schemes, not `dopri-54` or `calvo-65` ($b_s = 0$). There `lookahead` and `stage_current` (or
  `stage_current_in_place`, which overwrites the deposit with $J_k$ and needs no scratch field) keep
  Gauss's law at every stage (Tutorial 13 shows the calls); a DIRK or an IMEX pair takes neither.
- `euler` and `ssp-22` have no imaginary-axis interval: their gyration grows at any step. Take `dt` below
  `imag_axis_bound() / omega_max` of the fastest mode, the cyclotron and the plasma frequencies included.
- The coupled step is the field's scheme: its order, and a gyration energy that decays by $|R(i\omega\Delta t)|^2$ per
  step ([Particles](/reference/particles#with-the-field-s-scheme)).

## With a two-level pusher

The positions live at $t^n$, the velocities (or the momenta $u = \gamma v$) at $t^{n-1/2}$. Per step: gather $E$ and
$B$ at $x^n$, one `selah_push` call, deposit the current of the move $x^n \to x^{n+1}$, advance the field
([Tutorial 13](/tutorial/13-particles), the Boris step). The pusher is one argument; compare them on one gyration in a
uniform $B$ (32 steps of one exact period) and on the $E\times B$ drift ($v_E = 0.5\,c$, $qB\Delta t/m = 1$, 100 steps,
started at $v_E$, a force-free equilibrium):

<<< @/examples/snippets/cookbook_particles-pushers.F90{fortran}

<<< @/examples/output/particles-pushers.txt{text}

- Every pusher keeps $|u|$ in a pure magnetic field to round-off.
- Boris, the relativistic Boris and Vay lag the gyration by the same angle, $32\,(2\pi/32 - 2\arctan(\pi/32)) = 2.007
  \cdot 10^{-2}$ rad, the lag of a turn of $2\arctan(\omega\Delta t/2)$ per step instead of $\omega\Delta t$.
  Higuera–Cary's lag is smaller on this case.
- The relativistic Boris does not keep the force-free state: $u$ moves off $u_E$ and the particle drifts at the
  wrong mean speed. Vay and Higuera–Cary keep it to round-off; the non-relativistic Boris keeps its own ($E\times B$
  exact).
- So: `PUSHER_BORIS` below relativistic speeds; `PUSHER_HIGUERA_CARY` for relativistic particles (volume-preserving,
  force-free state kept); `PUSHER_VAY` where volume preservation does not matter; `PUSHER_BORIS_RELATIVISTIC` to
  reproduce a code that uses it.

The relativistic pushers take `c=` (here 1); a Gaussian-units caller passes $B/c$. `LAYOUT_V_LAST` takes the
particles as `p(np, ncomp)` and the fields as `(np, 3)`. On a GPU it is the layout to use: the A30 pushes $2^{22}$
particles 1.63 times faster in `LAYOUT_V_LAST` than in `LAYOUT_V_FIRST`
([Particles](/reference/particles#two-level-pushers)).
