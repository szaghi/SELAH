---
title: AM2 EM particle pushers
icon: kernels
---

# AM2 EM particle pushers

| ID | Group | Type | Backends | Figure | Program |
|---|---|---|---|---|---|
| AM2 | AMOS Oracles | P | CPU (gfortran, nvfortran, ifx, LFortran); GPU (RTX 4070, OpenACC) | yes | `selah_vv_amos` |

## Case and scope

Verifies SELAH's four two-level staggered electromagnetic particle pushers (`selah_push`: `PUSHER_BORIS`,
`PUSHER_BORIS_RELATIVISTIC`, `PUSHER_VAY`, `PUSHER_HIGUERA_CARY`) on device-capable `FUNDAL` particle buffers against
`AMOS` cold-plasma PIC oracles (`amos_pic_cold`):

1. **3-D obliquely rotated Lagrangian Whistler macro-particle trajectories:** 8 particles initialized across distinct 3-D
   phases $\mathbf{x}_{p,0}$ with staggered initial velocity $\mathbf{v}_p(-\Delta t/2)$ from
   `amos_pic_whistler_particle`, advanced through the spatially and temporally varying 3-D electromagnetic wave fields
   $(\mathbf{E}(\mathbf{x}_p^n, t^n), \mathbf{B}(\mathbf{x}_p^n, t^n))$ of `amos_pic_whistler_state` along the oblique
   triad $(\alpha_{\text{rot}} = \pi/4,\, \beta_{\text{rot}} = \arccos(1/\sqrt{3}))$.
2. **Cold-plasma quiet-start dispersion cross-checks:** machine-precision dispersion-relation verification of
   electrostatic counter-streaming two-stream (`amos_pic_two_stream_gamma`) and electromagnetic Weibel filamentation
   (`amos_pic_weibel_gamma`) growth rates ($\lvert\mathcal{D}\rvert \le 10^{-14}$ in `R8P`, $\le 10^{-5}$ in `R4P`).
3. **Relativistic force-free $\mathbf{E}\times\mathbf{B}$ drift invariance ($\gamma_0 = 12$):** balanced crossed fields
   $\mathbf{E} = -\mathbf{v}_0 \times \mathbf{B}_0$ ($\mathbf{B}_0 = (0, 0.3, 0.95)$, $u_0 = \sqrt{143}$) integrated to
   $T = 6.4$ over $N_t \in \{16, 32, 64, 128\}$, contrasting `PUSHER_BORIS_RELATIVISTIC`'s spurious $O(\Delta t^2)$
   Lorentz-force residual against the exact round-off invariance of `PUSHER_VAY` and `PUSHER_HIGUERA_CARY`.

## Setup

| Item | Value |
|---|---|
| Whistler parameters | $\omega_{ce} = 8$, $\omega_{pe} = 3$, $\text{amp} = 0.12$, $q/m = -1$, oblique $\mathbf{k} = (2\pi, 2\pi, 2\pi)$, $T_f = 0.60$ |
| Refinement sequence | $N_t \in \{24, 48, 96, 192\}$ ($\Delta t \in [3.125\times 10^{-3},\, 2.5\times 10^{-2}]$); non-relativistic limit $c = 10^7$ (`R8P`), $500$ (`R4P`) |
| Relativistic $\mathbf{E}\times\mathbf{B}$ | $\gamma_0 = 12$, $c = 1$, $T = 6.4$, $N_t \in \{16, 32, 64, 128\}$ ($\Delta t \in \{0.4, 0.2, 0.1, 0.05\}$) |
| Asserted bounds | $\lvert\hat{p}_x - 2\rvert \le 0.05$ and $\lvert\hat{p}_v - 2\rvert \le 0.05$ on 3-D Whistler orbits; $\lVert\mathbf{u}(T) - \mathbf{u}_0\rVert_2/\lVert\mathbf{u}_0\rVert_2 \le 2.5\times 10^{-14}$ for Vay and Higuera–Cary |

## Program

```bash
./exe/selah_vv_amos
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_amos
```

## Results

![Second-order 3-D oblique Whistler particle convergence and relativistic force-free ExB momentum drift](/verification/amos-pic-pushers.png)

*Left: 3-D Lagrangian macro-particle position ($\mathbf{x}_p$) and velocity ($\mathbf{v}_p$) $L_2$ errors on the oblique cold-plasma Whistler wave across all four pushers ($\hat{p} = 2.00$). Right: relative momentum drift at $\gamma_0 = 12$ in balanced $\mathbf{E} = -\mathbf{v}\times\mathbf{B}$ fields, comparing Relativistic Boris's $O(\Delta t^2)$ spurious acceleration against Vay and Higuera–Cary at IEEE-754 round-off.*

<!--@include: ../_tables/amos-pic-pushers.md-->

## Findings

- Single-call `selah_push` advances staggered momentum $\mathbf{u}^{n-1/2} \to \mathbf{u}^{n+1/2}$ and position
  $\mathbf{x}^n \to \mathbf{x}^{n+1}$ at textbook second order ($\hat{p}_x = 2.01 \pm 0.00$, $\hat{p}_v = 2.00 \pm 0.00$,
  $R_{\text{asym}} = 1.002$) in full 3-D rotated time-varying Whistler fields, with all three relativistic pushers
  matching non-relativistic Boris to 11 digits in the $c \gg \lvert\mathbf{v}\rvert$ limit.
- At $\gamma_0 = 12$ in a force-free crossed electromagnetic field ($\mathbf{E} + \mathbf{v}\times\mathbf{B} = \mathbf{0}$),
  `PUSHER_BORIS_RELATIVISTIC` evaluates $\gamma$ at the half-accelerated state $\mathbf{u}^- + \tfrac{q\Delta t}{2m}\mathbf{E}$
  before the magnetic rotation, inducing a spurious $O(\Delta t^2)$ transverse drift (`1.18e-06` at $\Delta t = 0.05$),
  whereas `PUSHER_VAY` (`7.25e-20`) and volume-preserving `PUSHER_HIGUERA_CARY` (`1.86e-17`) preserve $\mathbf{u}_0$ to
  machine precision at every step size.
