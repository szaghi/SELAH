---
title: Accuracy
icon: order-conditions
---

# Accuracy

Does every scheme have the order it declares, in every way SELAH can run it? And where is it stable?

| Case | Type | What it verifies |
|---|---|---|
| [A1 Order conditions](./order-conditions) | physics | the coefficients satisfy the order conditions of their declared order, and fail one of the next |
| [A2 Orders on scalar ODEs](./scalar-orders) | physics | the observed order on a linear and a nonlinear ODE |
| [A3 Orders through the stepper](./stepper-orders) | physics | the observed order of every scheme in every storage form, driven by the stepper |
| [A4 Splittings](./splittings) | physics | the observed order of the four compositions, both partition orders, two Hamiltonian problems |
| [A5 Linear stability](./stability) | physics | the stability regions from the library's own tableaux, against closed forms and the SSP disc |
| [A6 Additive splitting](./additive-splitting) | physics | the field step composed with the caller's flow: orders with exact sub-flows, through the stepper, with time-dependent terms and a stiff flow |
| [A7 Particle sub-flows](./particle-flows) | physics | kick and drift as the splitting form: KDK's discrete solution, Kepler orders and energy, gas and sinks coupled |
| [A8 Particle pushers](./pushers) | physics | Boris, relativistic Boris, Vay, Higuera–Cary: defining equations, angle, speed, drift, force-free, volume |
| [A9 Leapfrog](./leapfrog) | physics | the leapfrog and its filters through the stepper: amplitude and phase orders, advection, the amplification factors, the stability bound |
| [A10 Magnus schemes](./magnus) | physics | the commutator-free Magnus schemes with the dense action: orders on two non-commuting systems, the norm to rounding, ADAM's CFM-4 at order 2 |
| [A11 DIRK schemes](./dirk) | physics | the diagonally implicit Runge–Kutta schemes through the stepper: the stage contract, the step against R(λΔt) up to λΔt = −10⁶, the recovered derivative, the observed orders with a Newton solve and with fixed-point stages |
| [A13 Runge–Kutta–Chebyshev](./rkc) | physics | the RKC schemes on diffusion through the stepper: observed orders 1 and 2, the largest stable step bisected on the 3-D heat equation against $\beta(s)$, the cost against `lsrk-144` |
| [A14 Fully implicit Runge–Kutta](./firk) | physics | Gauss, Radau IIA and Lobatto IIIC through the iteration window with the caller's Newton: their orders, Radau IIA on van der Pol ($\varepsilon = 10^{-6}$) and Robertson |
| [A12 IMEX pairs](./imex) | physics | the IMEX (additive) Runge–Kutta pairs through the stepper: the stage contract, the step against R(z_E, z_I), each tableau alone, the observed orders with a Newton solve and with fixed-point stages, the embedded estimates, Kaps' problem against Kennedy and Carpenter's Table 15, Van der Pol from ε = 1 to 10⁻⁶ |
