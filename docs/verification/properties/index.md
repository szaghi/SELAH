---
title: Properties
icon: ssp
---

# Properties

The properties a solver relies on beyond accuracy: strong stability, the size of the SSP step, the long-time behaviour
of a Hamiltonian, conservation through a flux register.

| Case | Type | What it verifies |
|---|---|---|
| [P1 Strong stability (TVD)](./ssp-tvd) | physics | every SSP scheme keeps a TVD operator TVD up to $\nu = C$ |
| [P2 SSP coefficients](./ssp-coefficients) | physics | the coefficients computed from the Shu–Osher forms match the published ones |
| [P3 Splitting energy](./splitting-energy) | physics | the energy error of a splitting stays bounded over 1000 periods; a Runge–Kutta scheme's drifts |
| [P4 Conservation](./conservation) | physics | the stage fluxes weighted by `stage_weight` telescope to the mass change, in every form |
| [P5 Exact decay](./decay) | physics | a linear decay integrated exactly (`decay=`): frozen source exact at any step, equilibria, stability, order 2 |
| [P6 Leapfrog filter](./leapfrog) | physics | the RAW filter damps the computational mode by its analytic factor, conserves the three-level mean at $\alpha = 1/2$, leaves a linear sequence alone |
| [P7 Order reduction](./order-reduction) | physics | every DIRK on a stiff Prothero–Robinson problem: the library's errors equal the 100-digit predictions; stage order 1 gives order 1, stage order 2 about 2, weak stage order restores the order |
| [P8 Controller stability](./controller-stability) | physics | every pair with every controller at the stability boundary: the step settles where the linearised map's spectral radius is below 1 and oscillates where it is above, 130 of 130 |
