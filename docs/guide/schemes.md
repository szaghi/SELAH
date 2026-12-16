---
title: Schemes
---

# Schemes

Every time integrator SELAH has, by family. Each family's line says what it is for; its members are named as
`stepper%initialize` takes them (or the stepper object that runs them), and the family's title opens its section of
the [schemes reference](/reference/schemes), where the coefficients, their sources, the storage forms and the
stability bounds are. To pick by what your problem needs (an order, SSP, a register budget, the wave and decay time
steps), use the [scheme picker](/#pick-a-scheme) on the home page.

- **[Explicit Runge–Kutta](/reference/schemes#runge–kutta-schemes)**: one step from the current state, through its
  stages; the Butcher form for every scheme, a low-storage form where one exists.
  - *Strong-stability preserving*: `euler`, `ssp-22`, `ssp-33`, `ssp-53`, `ssp-63`, `ssp-54`, `ssp-104` (two registers
    in Ketcheson's form), Ketcheson's families `ssprk-32`, `ssprk-42`, `ssprk-52`, `ssprk-62`, `ssprk-72`, `ssprk-82`,
    `ssprk-92`, `ssprk-102`, `ssprk-112`, `ssprk-122`, `ssprk-132`, `ssprk-142`, `ssprk-152`, `ssprk-162` and
    `ssprk-93`, `ssprk-163` (two registers whatever the stages), `ssp-43` with an embedded estimate, and the [linear-SSP
    family](/reference/schemes#the-linear-ssp-family) `lssp-<s>`, `lssp-<s>-1` (their order holds on linear problems
    only): the stage is a convex combination of forward-Euler steps.
  - *SSP of order 5, with a downwind residual*: Ruuth & Spiteri's `ssp-downwind-75`, `ssp-downwind-85`,
    `ssp-downwind-95`, whose stages with a negative weight evaluate $\tilde F$, your derivative with the upwinding
    reversed ([Schemes: downwind](/reference/schemes#downwind-ssp)).
  - *Low storage*: `lsrk-33`, `lsrk-54`, `lsrk-64`, `lsrk-74`, `lsrk-124`, `lsrk-134`, `lsrk-144`, two registers
    whatever the stage count (Williamson 2N); the longer ones trade stages for a wider stability region. The pairs of
    Kennedy, Carpenter and Lewis, `kcl-32-2r`, `kcl-43-2r`, `kcl-54-2r` and `kcl-43-3r`, `kcl-54-3r`, adapt their
    step in four or five registers. Ketcheson's minimum-storage (3S*) schemes, `ketcheson-43-3s`, `pkd-53-3s`, `pkd-94-3s`, `pkd-105-3s`
    and the pairs `rdpk-32-3s`, `rdpk-43-3s`, `rdpk-54-3s`, take three registers, four with an estimate.
  - *Classical, fixed step*: `rk4`, `runge-2`, `ralston-2`, `heun-2`, `heun-3`, `kutta-3`, `ralston-4`, `shanks-4`,
    `butcher-6`, `jiang-shu-4`, and Wang & Spiteri's `wang-spiteri-21`, `wang-spiteri-32`, `wang-spiteri-33`, `wang-spiteri-53` (built for WENO's
    linear stability).
  - *High order, fixed step*: `shanks-7`, `shanks-7b`, `shanks-8`, `cooper-verner-8`, `tmy-7s`, `stepanov-10`,
    `zhang-10`, from the original papers, their order conditions checked in extended precision.
  - *Embedded pairs, for an adaptive step*: `heun-euler-21`, `bs-32`, `fehlberg-34`, `merson-43`, `zonneveld-43`,
    `fehlberg-45`, `cash-karp-54`, `dopri-54`, `higham-hall-54`, `higham-hall-54s` (stable step-size control),
    `tsitouras-54`, `stepanov-54`, `pp-54a`, `pp-54b`, `calvo-65`, `dopri-65`, `tsit-pap-64`, `verner-65a`,
    `verner-65r`, `tsit-pap-75`, `verner-76e`, `verner-76r`, `sharp-smart-76`, `fehlberg-78`, `verner-78a`,
    `tsit-pap-86`, `dopri-87`, `verner-87e`, `verner-87r`, `enright-ver-87`, `fehlberg-89`, `verner-89`,
    `tsitouras-98`, `verner-98e`, `verner-98r`, `sharp-98`, `feagin-108`; `dopri-853` and `bs-54` carry a second
    error estimate.
  - *Extrapolation and deferred correction, as tableaux*: Euler extrapolation `euler-ex-3`, `euler-ex-4`, `euler-ex-5`,
    `euler-ex-6` and Gragg's midpoint extrapolation `midpoint-ex-4`, `midpoint-ex-6`, `midpoint-ex-8`, pairs whose
    estimate is the extrapolant of the lower chains, and integral deferred correction `idc-3`, `idc-4`
    ([Schemes: extrapolation](/reference/schemes#extrapolation)).
- **[Splitting](/reference/schemes#splitting-schemes)**: for an operator that splits in two parts, each sub-flow in
  turn.
  - *Palindromic compositions, through the stepper*: `strang`, `yoshida-4`, `blanes-moan-s6`, `blanes-moan-s10`.
  - *Additive splitting with a flow of your own*: `lie` and the four above ([Composition](/reference/composition)).
- **[Leapfrog](/reference/schemes#leapfrog)**: one residual per step on three time levels.
  - `leapfrog`, and `leapfrog-raw` with the Robert–Asselin–Williams filter that damps its computational mode.
- **[Explicit multistep](/reference/schemes#linear-multistep-schemes)**: one residual per step, the earlier ones kept
  as history.
  - *Adams–Bashforth*: `ab-<k>`, from one step up to `AB_MAX_STEPS`.
  - *SSP linear multistep*: `lmm-ssp-32`, `lmm-ssp-43`, `lmm-ssp-53`, and the variable-step `lmm-ssp-vss-22`,
    `lmm-ssp-vss-32`, `lmm-ssp-vss-33`, `lmm-ssp-vss-43`, `lmm-ssp-vss-53`.
  - *SSP multistep-multistage*: `msrk-ssp-223`, `msrk-ssp-323`, `msrk-ssp-458`, a few stages on a few steps.
- **[Implicit multistep](/reference/schemes#the-implicit-multistep-schemes)**: fixed-point stages, or a solver of
  your own through `stage_gamma` ([Stiff terms](/cookbook/stiff)).
  - *Adams–Moulton*: `am-<k>` (`am-0` backward Euler, `am-1` the trapezoid rule); *Adams–Bashforth–Moulton*
    predictor-correctors `abm-<k>`.
  - *Backward differentiation*: `bdf-<k>`, for stiff problems.
  - *[IMEX multistep](/reference/schemes#imex-multistep)* (Ascher, Ruuth & Wetton): `sbdf-1`, `sbdf-2`, `sbdf-3`, `sbdf-4`,
    `cnab`, `mcnab`, `cnlf`, a stiff term implicit and the rest explicit, on the levels of the history.
  - *[Nordsieck form](/reference/schemes#the-nordsieck-form)*: `nordsieck_stepper` runs the Adams methods and the
    BDF at a step and an order that change between steps.
- **[Diagonally implicit Runge–Kutta](/reference/schemes#diagonally-implicit-runge–kutta-schemes)**: one step, each
  stage an implicit equation you solve (with `newton_solver` or your own) or SELAH's fixed-point stages
  ([Stiff terms](/cookbook/stiff#a-dirk-step)).
  - *L-stable, stiffly accurate*: `backward-euler`, `alexander-2`, `alexander-3`, `kc-sdirk-3`; `tr-bdf2` (the
    trapezoidal rule then BDF2, with a third-order estimate).
  - *With an embedded estimate*: `hw-sdirk-43`, `kc-sdirk-43`, and the ESDIRKs of Kennedy and Carpenter's additive
    pairs, `kc-esdirk-3`, `kc-esdirk-4`, `kc-esdirk-5`, `kc-esdirk-437`, `kc-esdirk-548` (stage order 2).
  - *Fifth order*: `kc-sdirk-5`.
  - *Weak stage order, no order reduction on stiff problems*: `wso-432`, `wso-433`, `wso-643`, `wso-744`, `wso-1254`,
    `wso-1255` ([Order reduction](/verification/properties/order-reduction)).
  - *A-stable*: `gauss-1` (the implicit midpoint rule), `trapezoid` (Crank–Nicolson as an ESDIRK), `crouzeix-3`, `norsett-sdirk-34` (fourth order on three stages).
  - *SSP, implicit* (Ketcheson, Macdonald & Gottlieb): order 2, A-stable, `sspirk-22`, `sspirk-32`, `sspirk-42`,
    `sspirk-52`, `sspirk-62`, `sspirk-72`, `sspirk-82`, `sspirk-92`, `sspirk-102`, `sspirk-112`, `sspirk-122`,
    `sspirk-132`, `sspirk-142`, `sspirk-152`, `sspirk-162`; order 3, `sspirk-23`, `sspirk-33`, `sspirk-43`, `sspirk-53`,
    `sspirk-63`, `sspirk-73`, `sspirk-83`, `sspirk-93`, `sspirk-103`, `sspirk-113`, `sspirk-123`, `sspirk-133`,
    `sspirk-143`, `sspirk-153`, `sspirk-163` (not A-stable).
- **[Fully implicit Runge–Kutta](/reference/schemes#fully-implicit-runge–kutta-schemes)**: the $s$ stages one coupled
  system; their tableaux (#17), run by the stepper's iteration window, solved by you or by SELAH per cell.
  - *Gauss*: `gauss-2`, `gauss-3`, `gauss-4` (orders 4, 6 and 8, A-stable, symplectic).
  - *Radau IIA*: `radau-iia-2`, `radau-iia-3`, `radau-iia-4` (orders 3, 5 and 7, L-stable, stiffly accurate).
  - *Lobatto IIIC*: `lobatto-iiic-2`, `lobatto-iiic-3`, `lobatto-iiic-4` (orders 2, 4 and 6, L-stable, stiffly
    accurate). The four-stage members (#19) run with your solver; SELAH's per-cell solve covers up to three stages.
- **[IMEX pairs](/reference/schemes#imex-schemes)**: $y' = R^{\mathrm E} + R^{\mathrm I}$, a non-stiff term explicit and
  a stiff one implicit on the same stages; the implicit part solved as a DIRK's ([IMEX pairs](/cookbook/imex)).
  - *Ascher, Ruuth and Spiteri*: `ars-111` (forward–backward Euler), `ars-121`, `ars-122`, `ars-222`, `ars-232`,
    `ars-233`, `ars-343`, `ars-443`.
  - *Kennedy and Carpenter, with an embedded estimate*: `kc-ark-3`, `kc-ark-4`, `kc-ark-5`; their successors
    `kc-ark-437`, `kc-ark-548`.
  - *Pareschi and Russo, the explicit part SSP*: `pr-ssp2-222`, `pr-ssp2-322`, `pr-ssp2-332`, `pr-ssp3-332`, `pr-ssp3-433`.
  - *Cavaglieri and Bewley, built for the low-storage form*: `cb-2`, `cb-3a`, `cb-3b`, `cb-3c`, `cb-3d`, `cb-3e`, `cb-3f`,
    `cb-4`; `cn-rkw3`.
- **[Second-order systems](/reference/schemes#the-nystrom-form)** $y'' = f(t, y)$ ([Second-order systems](/cookbook/second-order)).
  - *Runge–Kutta–Nyström*: `rkn-4`, and the embedded pairs `rkn-64` and `rkn-1210`.
  - *Störmer and Cowell*: `stormer-<k>` (explicit; `stormer-1` is Verlet's) and `cowell-<k>` (implicit; `cowell-2` is Numerov's).
- **[Commutator-free Magnus](/reference/schemes#commutator-free-magnus-schemes)** for $y' = A(t)\,y$, a product of
  exponentials ([Magnus schemes](/cookbook/magnus)).
  - *Every exponential forward*: `cf4-2`, `cf4-3opt`, `cf4-4`, for any problem, dissipative ones included.
  - *Higher order, with an exponential that steps backwards*: `cf6-5`, `cf6-5b`, `cf6-5opt`, `cf8-11`, for reversible
    problems.

## Which family

| Your problem | Family | Where to start |
|---|---|---|
| a hyperbolic conservation law, shocks, a limiter, positivity | the SSP Runge–Kutta schemes | [A stage limited admissibly](/cookbook/limiters), [Schemes](/cookbook/schemes) |
| a smooth problem at a fixed step, memory tight | the low-storage Runge–Kutta schemes | [Low-storage forms](/tutorial/05-low-storage) |
| a step that follows the error | an embedded pair | [An adaptive step](/cookbook/adaptive-step) |
| an operator that splits in two exact sub-flows, long-time energy | a splitting | [Splittings](/cookbook/splittings) |
| one residual per step, waves | the leapfrog, or an explicit multistep scheme | [The leapfrog](/tutorial/15-leapfrog) |
| stiff terms | the implicit multistep schemes, BDF, the Nordsieck form; the diagonally implicit Runge–Kutta schemes | [Stiff terms](/cookbook/stiff) |
| a stiff term beside a non-stiff one (diffusion or a relaxation beside transport) | an IMEX pair | [IMEX pairs](/cookbook/imex) |
| $y'' = f(t, y)$ without the velocity in the force | Runge–Kutta–Nyström, Störmer and Cowell | [Second-order systems](/cookbook/second-order) |
| $y' = A(t)\,y$, a norm or a probability to keep | commutator-free Magnus | [Magnus schemes](/cookbook/magnus) |

Every scheme is verified: its order conditions, its observed order, its stability region and, where it claims one, its
SSP coefficient ([Verification](/verification/)).
