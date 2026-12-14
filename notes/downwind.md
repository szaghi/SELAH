# Downwind-biased SSP schemes (#14, step 4.2: a design)

## Why downwinding

An explicit Runge–Kutta scheme with nonnegative Shu–Osher coefficients keeps every convex property of forward Euler
(TVD, positivity, a maximum principle) for $\Delta t \le C\,\Delta t_{FE}$, but such schemes stop at order 4 (Ruuth &
Spiteri 2002, Thm. 4.1: the order-5 condition $b^\top(c^2/2 - Ac)^2 = 0$ forces some $b_j \le 0$, while nonnegative
Shu–Osher coefficients force every $b_j > 0$). A negative coefficient $\beta_{ik}$ multiplies $\Delta t\,F(u^{(k)})$ by
a negative number: a step backwards in time, contractive only if $F$ is replaced there by an operator $\tilde F$ for
which the *reverse* Euler step is contractive, $\lVert u - \Delta t\,\tilde F(u)\rVert \le \lVert u\rVert$ for
$\Delta t \le \Delta t_{FE}$: the downwind-biased discretization of the same derivative (Shu 1988; Gottlieb & Shu
1998), which costs as much as $F$. The hypothesis on $\tilde F$ limits the gain to nondissipative equations (Ruuth &
Spiteri 2004, §2).

What downwinding buys depends on how it is counted. Ruuth & Spiteri (2004) require each stage to evaluate either $F$
or $\tilde F$, never both, so that the stage count is the number of evaluations and $C_{\mathrm{eff}} = C/s$ is fair.
In that setting they prove that downwinding does not raise $C_{\mathrm{eff}}$ at orders 1, 2 and 3 (Thms. 3.1,
3.4–3.6) and that no four-stage fourth-order scheme has $C > 0$ at all (Thm. 3.9). Its gain is order 5: their SSP(7,5),
SSP(8,5) and SSP(9,5) are the only explicit one-step SSP schemes of order 5 (§4, Tables 1–3).

## The contract change

With one evaluation per stage the scheme is an ordinary explicit tableau whose column $k$ has one sign, plus a flag
per stage: the stages with $b_k < 0$ (their whole column is $\le 0$) evaluate $\tilde F$ instead of $F$. In Butcher
form (Ruuth & Spiteri 2004, §2)

$$K_k = \begin{cases} F\bigl(u^n + \Delta t\sum_{j<k} a_{kj}K_j\bigr) & b_k \ge 0,\\ \tilde F\bigl(u^n + \Delta t\sum_{j<k} a_{kj}K_j\bigr) & b_k < 0,\end{cases}\qquad u^{n+1} = u^n + \Delta t\sum_k b_kK_k .$$

So the contract change is one query, `stage_residual_is_downwind(k)`: the caller writes $\tilde F$ instead of $F$ into
the same `rhs_register()` on the stages it names. Registers, stage kernels and update kernel are those of any explicit
tableau in the Butcher form ($s + 1$ registers); the coefficients are typed (D2), nothing is computed at run time. Each
published scheme downwinds exactly one stage. Differences $F - \tilde F$, which act as artificial dissipation, never
appear.

The first version of this note (and of `notes/downwind-check.py`) allowed a stage to feed later stages with both
signs, which needs $F$ *and* $\tilde F$ of that stage: $s + d$ evaluations and $s + 1 + d$ registers for $d$ such
stages, a second residual per stage in the contract. Its best order-5 scheme, eight stages with six of them also
downwinded, had $C = 2.760644$ for 14 evaluations, $C/14 = 0.197$, against SSP(8,5)'s $1.875685/8 = 0.2345$.

## Sources

Ruuth & Spiteri (2002, J. Sci. Comput. 17:211–220) and (2004, SIAM J. Numer. Anal. 42:974–996), from the owner's
copies (2026-12-12). Gottlieb & Shu (1998), whose four-stage fourth-order scheme needs two extra $\tilde F$
evaluations ($C = 0.936$, six evaluations), was not consulted. The coefficients of SSP(7,5), SSP(8,5) and SSP(9,5) are
typed from the paper's Tables 1–3, 15 digits as printed, in the catalogue's files
`notes/methods/ssp-downwind-{75,85,95}.json` (#16), which `notes/downwind-check.py` reads (`PUBLISHED`).

## How the schemes are computed

`notes/downwind-check.py`:

- **The SSP coefficient of a tableau.** With one sign per column, $K = K^+ - K^-$ ($K$ the $(s+1)\times(s+1)$ matrix of
  the stage-value form, $K^\pm \ge 0$ on disjoint columns) and $|K| = K^+ + K^-$. Adding $r|K|Y$ to both sides of the
  stage equations gives $Y = P\mathbf 1 u^n + rPK^+(Y + \Delta t F/r) + rPK^-(Y - \Delta t\tilde F/r)$,
  $P = (I + r|K|)^{-1}$: a convex combination of forward Euler steps with $F$ and backward Euler steps with
  $\tilde F$ whenever $P|K| \ge 0$ and $P\mathbf 1 \ge 0$. This is Kraaijevanger's characterization applied to $|K|$;
  $C$ is the largest such $r$ (bisection), and the same $P$ gives the canonical Shu–Osher form the prototype reads. On
  the published tables it reproduces the printed $C$ to $10^{-13}$ (a tolerance of $10^{-14}$ absorbs the 15-digit
  rounding of entries that vanish at the optimum).
- **The search.** For each sign pattern (which stages evaluate $\tilde F$), a random tableau of order $p$ with those
  column signs (bounded least squares on the order conditions) is feasible at $r = 0$; SLSQP maximizes $r$ over
  $(a, b, r)$ subject to the order conditions, the column signs and $P|K| \ge 0$, $P\mathbf 1 \ge 0$ (Ketcheson's
  formulation, with $|K|$ for downwinding). Phase 1 runs 64 starts on every pattern with at most one $\tilde F$ stage,
  phase 2 400 more on the two best patterns; the seeds are fixed. The optimizer is local: a result is a lower bound,
  and the comparison with the published optima, found by Ruuth & Spiteri with the global optimizer BARON, is the check.
  (The earlier search in $(\alpha, \beta)$ stalled at $C = 0.956$ for (7,5); in $(a, b, r)$ 400 starts reach 1.1785.)

## Results

`python3 -I notes/downwind-check.py` (`notes/downwind-check.txt`; the schemes in `notes/downwind-schemes.txt`):

| Scheme | $s$ | $p$ | $C$ | $\tilde F$ stage | $C/s$ | Order residual | Source |
|---|---|---|---|---|---|---|---|
| dw-3-3 | 3 | 3 | 1.000000000 | none | 0.333 | $6\cdot10^{-17}$ | derived (SSP(3,3)) |
| dw-4-4 | 4 | 4 | no scheme with $C > 0$ (11 patterns, $\le 2$ $\tilde F$ stages) | | | | derived |
| dw-7-5 | 7 | 5 | 1.178508348 | 5 | 0.168 | $3\cdot10^{-17}$ | derived |
| rs-7-5 | 7 | 5 | 1.178508348 | 3 | 0.168 | $1\cdot10^{-15}$ | Ruuth & Spiteri, Table 1 (printed 1.178508348471858) |
| dw-8-5 | 8 | 5 | 1.875684962 | 5 | 0.234 | $2\cdot10^{-16}$ | derived |
| rs-8-5 | 8 | 5 | 1.875684962 | 5 | 0.234 | $6\cdot10^{-16}$ | Ruuth & Spiteri, Table 2 (printed 1.875684961641323) |
| dw-9-5 | 9 | 5 | 2.695788289 | 4 | 0.300 | $2\cdot10^{-16}$ | derived |
| rs-9-5 | 9 | 5 | 2.695788289 | 5 | 0.300 | $2\cdot10^{-15}$ | Ruuth & Spiteri, Table 3 (printed 2.695788289294857) |

- **Ruuth & Spiteri's theorems hold in the search.** For (3,3) only the pattern without $\tilde F$ has a feasible
  scheme, with $C = 1$ (SSP(3,3)); a single $\tilde F$ stage contradicts $b^\top Ac = \frac16$. For (4,4) no pattern
  with up to two $\tilde F$ stages has $C > 0$ (Thm. 3.9).
- **Order 5: the search reaches the published optima.** At seven, eight and nine stages the derived optimum equals the
  published $C$ to the nine decimals the table shows, and the derived and published schemes are the same methods:
  their 85 elementary weights up to order 7 agree to $2\cdot10^{-15}$, $2\cdot10^{-15}$ and $2\cdot10^{-11}$ (order-6
  residuals are $10^{-3}$; `--compare`), so a different $\tilde F$ stage is a reordering of stages that do not feed
  each other (SSP(7,5) has $a_{43} = a_{53} = 0$). Phase 1 ranks the patterns: no scheme without $\tilde F$ (Ruuth &
  Spiteri 2002), none or $C = 0$ with $\tilde F$ at the first stage, and the best values with $\tilde F$ near the
  middle (stages 4–5: 1.1785, 1.8757, 2.6958; at stage 2: 0.904, 1.694, 2.398).
- **Per evaluation.** $C/s$ is 0.168, 0.234 and 0.300 for SSP(7,5), SSP(8,5), SSP(9,5), against 0.30 for `ssp-54` and
  0.6 for `ssp-104` at order 4. The catalogue's only SSP scheme above order 4 is multistep-multistage
  (`msrk-ssp-458`: order 8, $C = 0.2391$ over 5 stages, 0.048 per evaluation, with a start-up and a history kept
  across steps); Ruuth & Spiteri's best fifth-order SSP multistep method has 0.065.

## The prototype

`notes/downwind-proto.F90` (no library: `gfortran -O2 notes/downwind-proto.F90 -o exe/downwind-proto`) runs every
scheme of `notes/downwind-schemes.txt` with an upwind $F$ and a downwind $\tilde F$ on linear advection (TV at
$C\Delta t_{FE}$, 400 steps; onset of TV growth swept from $1.01\,C$) and on the logistic equation (observed order
within 0.1 of $p$):

`notes/downwind-proto.txt`:

| Scheme | TV growth at $C\Delta t_{FE}$ | TV first grows at | Logistic: error at 4 to 64 steps | Observed order |
|---|---|---|---|---|
| dw-3-3 | $1\cdot10^{-14}$ | $1.01\,C$ | $2.3\cdot10^{-4}$ to $3.9\cdot10^{-8}$ | 3.036 |
| dw-7-5 | $4\cdot10^{-16}$ | $1.05\,C$ | $1.2\cdot10^{-6}$ to $8.8\cdot10^{-13}$ | 5.055 |
| rs-7-5 | $1\cdot10^{-15}$ | $1.05\,C$ | $1.2\cdot10^{-6}$ to $8.8\cdot10^{-13}$ | 5.055 |
| dw-8-5 | 0 | $1.01\,C$ | $6.6\cdot10^{-7}$ to $5.2\cdot10^{-13}$ | 5.041 |
| rs-8-5 | $1\cdot10^{-15}$ | $1.01\,C$ | $6.6\cdot10^{-7}$ to $5.4\cdot10^{-13}$ | 5.040 |
| dw-9-5 | $4\cdot10^{-16}$ | $1.08\,C$ | $1.0\cdot10^{-7}$ to $8.8\cdot10^{-14}$ | 5.015 |
| rs-9-5 | $4\cdot10^{-15}$ | $1.08\,C$ | $1.0\cdot10^{-7}$ to $1.3\cdot10^{-13}$ | 5.006 |

TV growth is absolute, on a total variation of 3 (so all values are roundoff); the order is that of the last halving
whose error stays above $10^{-12}$ (below it, 64 steps of nine stages carry rounding of $10^{-13}$; with a $10^{-13}$
cutoff rs-9-5's last halving measured 4.55).

At $C\Delta t_{FE}$ the total variation does not grow. Above it, where it first grows depends on the data and the
scheme ($C$ is a sufficient bound), so the plan's fixed probe at $1.1\,C$ is replaced by the onset.

## Options for the owner (D row of G4)

- **A** The contract change above (`stage_residual_is_downwind`, no new register or kernel) with Ruuth & Spiteri's
  SSP(7,5), SSP(8,5), SSP(9,5), typed from the paper and checked by this note (order conditions, $C$ to $10^{-13}$, the
  derived search reaching the same optima, the prototype). No downwind scheme below order 5: Ruuth & Spiteri prove
  there is no gain there.
- **B** A, plus SSP$(s,5)$ for $10 \le s \le 16$ (the stage cap) derived by the same search, labelled as SELAH's own
  lower bounds; $C/s$ grows from 0.168 to 0.300 between seven and nine stages, and Ruuth & Spiteri stop at nine.
- **C** Defer: the gain is order 5 in one step, for nondissipative equations whose caller can supply $\tilde F$.

Recommended: **A**: the contract is a per-stage flag on an ordinary explicit tableau, order 5 in one step is what no
scheme of the catalogue gives, and the published schemes are checked here; B can follow if the 9-stage scheme proves
useful.
