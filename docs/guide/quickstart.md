---
title: Quick start
icon: stepper
---

# Quick start

One program, compiled against the library: SELAH's stepper drives a periodic 1-D advection with SSP(5,4), and the
caller fills the ghost cells and writes the residual. It is the program of [Tutorial 4](/tutorial/04-stepper).

## Build the library

```bash
git clone https://github.com/szaghi/SELAH && cd SELAH
fobis fetch                          # PENF, FUNDAL and GIDEON into src/third_party/
fobis build --mode static-gnu        # lib/gnu/static/libselah.a and its modules in lib/gnu/static/mod/
fobis build --mode static-gideon-gnu # lib/gnu/static-gideon/libgideon.a: the program's space operator
```

The residual's stencil is GIDEON's centred first derivative, so the program links GIDEON's library too. Other
compilers, single precision, the installer and fpm: [Installation](./installation).

## The program

The setup describes the field and gives the stepper its scheme, its storage form and the field's bounds:

<<< @/examples/snippets/stepper-setup.F90{fortran}

- `box_interior` describes the field: layout, components, cells per block, ghost cells, active blocks.
- `initialize` takes the scheme, the storage form and the field's bounds, and allocates the registers.

One step:

<<< @/examples/snippets/stepper-step.F90{fortran}

- Between `begin_stage(k)` and `end_stage(k)` the stage is yours: the ghost cells of the stage state, and its residual
  in `rhs_register()`.
- `finish_step` writes $q^{n+1}$ into `q`.

<details><summary>The whole program</summary>

<<< @/examples/snippets/stepper.F90{fortran}

</details>

## Compile and run

From the repository root:

```bash
gfortran -cpp -DFUNDAL_NO_MPI -I lib/gnu/static/mod -I lib/gnu/static-gideon/mod -I src/third_party/FUNDAL/src/lib \
         docs/examples/src/stepper.F90 lib/gnu/static/libselah.a lib/gnu/static-gideon/libgideon.a -o stepper
./stepper
```

<<< @/examples/output/stepper.txt{text}

The error falls by 16 each time the steps double: fourth order, as SSP(5,4) promises.

## Where next

| To | Read |
|---|---|
| learn SELAH one piece at a time, from a tableau by hand to a production driver on a GPU | [Tutorial](/tutorial/) |
| find every type, procedure and constant, by feature | [Reference](/reference/) |
| solve one task: choose a scheme, save storage, reflux an AMR mesh | [Cookbook](/cookbook/) |
| see the model: the box, the stage contract, the storage forms, who owns what | [Concepts](./concepts) |
| see how SELAH is checked | [Verification](/verification/) |
