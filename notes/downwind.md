# Downwind-biased SSP schemes (#14, step 4.2: a design)

## Why downwinding

An explicit Runge–Kutta scheme with nonnegative Shu–Osher coefficients keeps every convex property of forward Euler
(TVD, positivity, a maximum principle) for $\Delta t \le C\,\Delta t_{FE}$, but such schemes stop at order 4. A
negative coefficient $\beta_{ik}$ multiplies $\Delta t\,F(u^{(k)})$ by a negative number: a step backwards in time,
contractive only if $F$ is replaced there by an operator $\tilde F$ for which the *reverse* Euler step is contractive,
$\lVert u - \Delta t\,\tilde F(u)\rVert \le \lVert u\rVert$ for $\Delta t \le \Delta t_{FE}$: the downwind-biased
discretization of the same derivative (Shu 1988; Gottlieb & Shu 1998; Ruuth & Spiteri 2004; Gottlieb, Ketcheson & Shu
2011, ch. 10). With it the barrier falls: order 5 and beyond are SSP (Ruuth & Spiteri 2004), and low orders gain a
larger $C$ (Ketcheson 2011, SINUM 49(4): $C \le s$ for explicit downwind schemes).

## The contract change

$\tilde F$ is a second residual of the same stage state, written by the caller where the scheme asks for it:

- `stage_needs_downwind_residual(k)`: true on the stages whose state enters some later stage with a negative
  coefficient;
- `rhs_downwind_register()`: where the caller writes $\tilde F(u^{(k)})$, next to `rhs_register()` ($F$);
- the scheme's coefficients split as $\beta = \beta^+ - \beta^-$, $\beta^\pm \ge 0$, with $\beta^-$ multiplying
  $\tilde F$; the order conditions see $\beta$ ($\tilde F$ approximates the same derivative), the SSP coefficient
  $C = \min \alpha_{ik}/(\beta^+_{ik} + \beta^-_{ik})$.

This is the IMEX pairs' structure (two residuals per stage, #13) with a different second operator: the stepper keeps
both residuals of the stages that need them, and the stage-state and update kernels read two weights per stage. No
reduction, no run-time recurrence: the coefficients are typed (D2).

Registers: the Butcher form needs $\tilde F$ only on the stages that have a negative coefficient somewhere below
them: $s + 1 + d$ for $d$ such stages, $2s + 1$ at most; a low-storage form is not possible in general (the negative
terms reach back to early stages).

## Sources and what was reachable

The published explicit schemes (Shu 1988; Gottlieb & Shu 1998, the four-stage fourth-order one with $C = 0.936$;
Ruuth & Spiteri 2004, orders up to 5) were not reachable tonight: SIAM shows the abstract only, ams.org refuses
automated access. The open papers (Ketcheson 2011, arXiv:1105.5798; Isherwood, Grant & Gottlieb 2018,
arXiv:1810.04800; Gottlieb & Grant 2024, arXiv:2412.15142) give the bounds and an implicit two-stage family, no
explicit table. So `notes/downwind-check.py` derives explicit downwind schemes itself: Ketcheson's formulation
(maximize $C$ subject to the order conditions on $\beta^+ - \beta^-$, $\alpha \ge C(\beta^+ + \beta^-)$,
$\sum_k \alpha_{ik} = 1$), SLSQP from feasible starts, every result checked against its order conditions. A feasible
start is built, not drawn: a random tableau of order $p$ (least squares on the order conditions) and a random positive
$\alpha$ give $\beta = K - \alpha K$, whose split into $\beta^\pm$ makes $C = \min \alpha/\lvert\beta\rvert > 0$.
Random points in $(\alpha, \beta^+, \beta^-)$ are almost never feasible at order 5: 120 of them gave $C = 0.0128$ for
$(6,5)$. The optimizer is local, so each $C$ below is a lower bound on the optimum of its $(s, p)$. These are derived
schemes, not the published ones: a catalogue entry would type the published coefficients once the papers are in hand.

`python3 -I notes/downwind-check.py` (`notes/downwind-check.txt`; the schemes in `notes/downwind-schemes.txt`), the
best of 16 starts at orders 2-4 and of 48 at order 5:

| Scheme | $C$ | Published | Negative terms | $\tilde F$ stages $d$ | $C/(s + d)$ |
|---|---|---|---|---|---|
| SSP(2,2)* | 1.215250 | | 1 | 1 | 0.405 |
| SSP(3,3)* | 1.438577 | | 3 | 2 | 0.288 |
| SSP(4,4)* | 0.981984 | 0.936 (Gottlieb & Shu 1998) | 7 | 4 | 0.123 |
| SSP(6,5)* | 1.193396 | | 11 | 5 | 0.109 |
| SSP(7,5)* | 1.823428 | | 13 | 5 | 0.152 |
| SSP(8,5)* | 2.760644 | | 12 | 6 | 0.197 |

Order residuals are at most $1.3\cdot10^{-15}$. $d$ counts the stage states whose $\tilde F$ some later stage reads.
Counting a $\tilde F$ like an $F$ (a second flux evaluation with the upwinding reversed costs as much as the first), a
step costs $s + d$ residuals and $C/(s + d)$ is the comparable effective coefficient. Two consequences:

- **At orders 2-4 downwinding loses per residual.** SSP(4,4)* gives 0.123, against 0.30 for `ssp-54` and 0.6 for
  `ssp-104`, which need no $\tilde F$: its larger $C$ per stage is spent on the extra residuals.
- **At order 5 it is the only one-step route.** No explicit Runge–Kutta scheme of order 5 has $C > 0$ with
  nonnegative coefficients (Ruuth & Spiteri 2002). The catalogue's SSP schemes above order 4 are
  multistep-multistage: `msrk-ssp-458` has order 8 and $C = 0.2391$ over 5 stages, 0.048 per residual, with a start-up
  and a history kept across steps. SSP(8,5)* gives 0.197 per residual from a single step.

## The prototype

`notes/downwind-proto.F90` (no library: `gfortran -O2 notes/downwind-proto.F90 -o exe/downwind-proto`) runs each
derived scheme with an upwind $F$ and a downwind $\tilde F$:

`notes/downwind-proto.txt`:

| Scheme | TV growth at $C\Delta t_{FE}$ (400 steps) | TV first grows at | Logistic: error at 4 to 64 steps | Observed order |
|---|---|---|---|---|
| SSP(2,2)* | 0 | $1.01\,C\Delta t_{FE}$ | $3.6\cdot10^{-3}$ to $1.1\cdot10^{-5}$ | 2.022 |
| SSP(3,3)* | 0 | $1.01\,C\Delta t_{FE}$ | $2.1\cdot10^{-4}$ to $4.0\cdot10^{-8}$ | 3.029 |
| SSP(4,4)* | 0 | $1.36\,C\Delta t_{FE}$ | $3.8\cdot10^{-5}$ to $5.1\cdot10^{-10}$ | 4.012 |
| SSP(6,5)* | 0 | $1.17\,C\Delta t_{FE}$ | $2.5\cdot10^{-7}$ to $2.3\cdot10^{-13}$ | 5.035 |
| SSP(7,5)* | 0 | $1.07\,C\Delta t_{FE}$ | $2.8\cdot10^{-7}$ to $2.6\cdot10^{-13}$ | 5.076 |
| SSP(8,5)* | 0 | $1.06\,C\Delta t_{FE}$ | $8.9\cdot10^{-8}$ to $7.6\cdot10^{-14}$ | 5.017 |

At $C\Delta t_{FE}$ the total variation never grows. Above it, where it first grows depends on the data and the
scheme ($C$ is a sufficient bound): from $1.01\,C$ to $1.36\,C$ on this square wave. A fixed probe at $1.1\,C$ (the
plan's gate) would find no growth for SSP(4,4)* and SSP(6,5)*, and that says nothing against them. The order-5 schemes
keep order 5 within 0.08 (the last halving whose error stays above $10^{-13}$).

## Options for the owner (D row of G4)

- **A** The contract (a second residual per stage, $\beta^\pm$ in the forms) with order-5 schemes only: the
  published ones of Ruuth & Spiteri (2004), typed from the paper once the owner has it, and the derived $(s,5)^*$ of
  this note as a second source (a check of the published $C$). No downwind scheme below order 5: they lose per residual
  to `ssp-54` and `ssp-104`.
- **B** The contract with the derived order-5 schemes only, refined in extended precision (the order conditions
  solved in mp on the optimizer's active set) and labelled as SELAH's own.
- **C** Defer: the cost is the caller's, a $\tilde F$ per scheme (a second flux evaluation with the upwinding
  reversed) on $d$ of the $s$ stages, and the gain is limited to order 5 in one step.

Recommended: **A**: the contract is small (#13's two-residual stage, reused), order 5 in one step is what no scheme of
the catalogue gives, and the published schemes are the literature's reference points, checked by the derived ones.
