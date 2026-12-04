---
title: Events
---

# Events

An event is a zero of a function of the solution: an impact, a threshold crossed, a time defined by the state.
`event_locator` finds the zeros inside a step, at the scheme's accuracy, on the step's dense output: the step is not
shortened, and the step-size control does not see it.

<<< @/examples/snippets/cookbook_events-loop.F90{fortran}

<<< @/examples/output/events.txt{text}

- **Your functions.** The locator holds no field. You evaluate each event function, a reduction over your boxes and
  ranks if it needs one, at the end of each step (`step(t, dt, g)`) and at each trial point it hands out. Inside a
  step it asks for `next_theta()`; you evaluate the functions on `dense_output(theta, ...)` or `hermite_output` and
  pass them to `update(g)`, until `locating()` is false.
- **Directions and terminal events.** `initialize(n, direction, terminal, tol)`: `direction` +1 for a rising zero
  only, -1 for a falling one, 0 for both; a terminal event ends the step there (`is_terminal()`): restart from
  `dense_output(event_theta(), ...)` at `event_time()` and call `start(g)`. After a non-terminal event,
  `resume()` looks for the next zero in the rest of the step: two zeros in one step are both found, in order.
- **The iteration.** It is the Illinois variant of the false position (Dowell & Jarratt 1971) on the event whose
  secant crosses zero earliest, as Shampine, Gladwell and Brankin (1991) locate events. A trial point within `tol` of
  an end goes `tol` inside it, so the zero ends bracketed within `tol` (a fraction of the step). At `tol` = 1e-10,
  `selah_test_events` locates each zero of $\cos t$ in at most 5 trial points.
- **Its accuracy.** A located time is a zero of the dense output: its error is the interpolant's, divided by the
  function's slope. The 20 zeros of $\cos t$ at `dopri-54` with a step of 0.1 are within $3\cdot10^{-8}$, and a
  bouncing ball's impacts within $10^{-10}$ (the extension reproduces the parabola).
