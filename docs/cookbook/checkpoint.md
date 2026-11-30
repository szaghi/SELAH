---
title: A leapfrog checkpoint
---

# Checkpoint and restart a leapfrog run

The leapfrog is a two-step method: its state is $q$ **and** the history the stepper keeps, the filtered $U^{n-1}$.
A checkpoint saves both; a restart writes both back and declares the history valid for the step. The run then
continues bitwise. [Tutorial 15](/tutorial/15-leapfrog) is the long form (the start-up, the computational mode, a
change of step); the rules: [Stepper](/reference/stepper#leapfrog).

The recipe on a forced 1-D advection, $q_t = -q_x + 0.1\cos 2\pi t$, `leapfrog-raw`: 20 steps, a checkpoint file, a new
stepper restarted from it, 20 more steps, against 40 steps uninterrupted.

<<< @/examples/snippets/cookbook_checkpoint-checkpoint.F90{fortran}

<<< @/examples/snippets/cookbook_checkpoint-restart.F90{fortran}

<<< @/examples/snippets/cookbook_checkpoint-step.F90{fortran}

<<< @/examples/output/checkpoint.txt{text}

- **Save after `finish_step`.** `history_view(h)` gives the history at the field's rank and bounds (`history()` is the
  rank-5 pointer). Save it with `q`, as they are: `q` is the singly filtered $U^n$, the history the doubly filtered
  $U^{n-1}$.
- **Save `dt` and `t`.** `resume_history(dt)` declares the history valid for steps of `dt`; a leapfrog step of another
  `dt` stops the program. The residual's time comes from your clock plus `stage_time(k) * dt`: 0 for a leapfrog stage,
  0 and 1 for the start-up's two stages.
- **Restart into a new stepper.** `initialize`, write the history through `history_view(h)`, then `resume_history(dt)`:
  `stages()` is 1 at once, no start-up.
- **Without the history** the restart is a start-up from $q$ alone: a different run, the last line of the output.
- **A new `dt`** (a CFL limit, a regrid that does not prolong the history): `restart_history()` and a start-up.
