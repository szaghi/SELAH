# Extrapolation and deferred correction (#14, step 4.3: the design; in the library since #18)

## The question

Extrapolation (Euler and midpoint bases) and deferred correction compute every value as $u^n$ plus $\Delta t$ times a
linear combination of the residuals they evaluate: they are explicit Runge–Kutta methods (Ketcheson & bin Waheed 2014,
CAMCoS 9(2), 175–200). The choice is between (A) writing them as plain tableaux, which run in the stage contract
unchanged, within the catalogue's stage cap (about 16, 17 if distinct), and (B) a storage form that runs their
independent chains as chains, with less memory traffic and the chains concurrent.

## The tableaux

`notes/extrapolation-check.py` builds each scheme in exact rational arithmetic, as the method it is (chains of Euler or
midpoint substeps, the extrapolation weights, the deferred-correction sweeps), and writes it as
a JSON file. The nine that #18 took into the library (D9 = A: `euler-ex-3` to `-6`, `midpoint-ex-4`, `-6`, `-8`,
`idc-3`, `idc-4`) are written to `notes/methods/<name>.json`, from where `methods-check.py --module` generates them
into `selah_schemes_fixed` and `selah_schemes_pairs`; the other three (`euler-ex-2` and `midpoint-ex-2`, both
`runge-2` again, and `idc-5`, above the cap) stay in `notes/methods/extrapolation/`, which `--module` does not read.
`python3 -I notes/methods-check.py <name>` (or `extrapolation/<name>`) checks each against every order condition: all
12 hold exactly, to their order, and miss the next.

- **Euler extrapolation of order $p$** (`euler-ex-<p>`, Hairer, Nørsett & Wanner I, II.9): chain $j = 1..p$ takes
  $n_j = j$ forward-Euler steps of $\Delta t/n_j$; the step is $\sum_j \gamma_j T_j$,
  $\gamma_j = \prod_{i \ne j} n_j/(n_j - n_i)$. The chains share $F(u^n)$: $s = 1 + p(p-1)/2$.
- **Midpoint extrapolation of order $2q$** (`midpoint-ex-<2q>`, Gragg 1965): chain $j$ takes $n_j = 2j$ steps of the
  explicit midpoint rule, without smoothing; $\gamma_j = \prod_{i \ne j} n_j^2/(n_j^2 - n_i^2)$: $s = 1 + q^2$.
- **Deferred correction of order $p$** (`idc-<p>`, Christlieb, Ong & Qiu 2010, the explicit SDC of Dutt, Greengard &
  Rokhlin 2000 on equispaced nodes): $p - 1$ substeps, a forward-Euler prediction and $p - 1$ Euler corrections of the
  error equation, the previous sweep's residuals integrated by their interpolant: $s = p(p-1)$.
- **Embedded estimates for free.** The extrapolant of all chains but the last has order $p - 1$ for Euler chains and
  $p - 2$ for midpoint chains (whose error expands in even powers): each extrapolation
  tableau carries it as $\hat b$ (checked at its order too). Every order below is available the same way, which is
  what variable-order extrapolation codes use.

`notes/extrapolation-check.txt`:

| Scheme | Order | Stages | Within the cap | Real-axis bound | per stage | Imaginary-axis bound |
|---|---|---|---|---|---|---|
| `euler-ex-3`, `-4`, `-5`, `-6` | 3, 4, 5, 6 | 4, 7, 11, 16 | yes | 2.51, 2.79, 3.22, 3.55 | 0.63, 0.40, 0.29, 0.22 | 1.73, 2.83, 0, 0 |
| `midpoint-ex-4`, `-6`, `-8` | 4, 6, 8 | 5, 10, 17 | yes | 2.79, 3.55, 4.31 | 0.56, 0.36, 0.25 | 2.83, 0, 3.39 |
| `idc-3`, `idc-4` | 3, 4 | 6, 12 | yes | 2.84, 4.05 | 0.47, 0.34 | 2.35, 0 |
| `idc-5` | 5 | 20 | no | 5.61 | 0.28 | 0 |

Against the catalogue's fixed tableaux of the same order they cost more residuals per step: order 6 takes 16 stages
in Euler extrapolation and 10 in midpoint extrapolation, against `butcher-6`'s 7; order 8 takes 17, against
`cooper-verner-8`'s 11. Their real-axis interval per stage (0.22 to 0.63) is below the catalogue's explicit schemes'
(0.70 for `rk4`). What they bring is structure: an estimate of every lower order, independent chains, and a storage
form of their own.

## The storage: the Butcher form against a chain form

In the Butcher form stage $k$'s state reads $q$ and $k - 1$ residuals, so a step moves about $s^2/2$ fields and keeps
$s + 1$ registers. A chain form advances one chain at a time with fused Euler (or midpoint) substeps, 3 accesses each,
and folds each chain's end into a combination register: about $3s + 3p$ accesses and 4 registers whatever the order.

| Scheme | Butcher form: accesses, registers | Chain form: accesses, registers | Ratio |
|---|---|---|---|
| `euler-ex-4` | 42, 8 | 35, 4 | 1.2 |
| `euler-ex-6` | 168, 17 | 68, 4 | 2.5 |
| `midpoint-ex-8` | 187, 18 | 65, 4 | 2.9 |
| `idc-4` | 102, 13 | 50, 4 | 2.0 |

On the A30 (`selah_bench_stepper`, job 1372740) the Butcher form's stage-state kernels run at 420 to 505 GB/s (SSP(5,4)
and SSP(10,4) Butcher), the low-storage forms' fused kernels at 700 to 808 GB/s (KCL, 3S*, 2N, RKC). With the field of
the benchmark (one access 0.052 ms at 808 GB/s), a step of `euler-ex-6` would take about $168 \times 0.052 \times
808/505 = 14$ ms in the Butcher form and $68 \times 0.052 = 3.5$ ms in a chain form: 4 times less. Running the chains
concurrently adds nothing on one device when the field fills it (every kernel is bandwidth-bound); it would help only
where a box is too small to occupy the device (latency-bound), a regime the benchmark does not measure.

## Options for the owner (D row of G4)

- **A** Add the in-contract tableaux to the catalogue: `euler-ex-3` to `-6`, `midpoint-ex-4`, `-6`, `-8` with their
  embedded estimates, `idc-3`, `idc-4`; generated as here (exact rationals), through `methods-check.py --module` into
  the generated modules, with the catalogue's analyses (SSP radius 0: the weights are negative; error constants; the
  stability tables). No new code beyond the generator.
- **B** A and a chain form (`FORM_EXTRAPOLATION`: 4 registers, one fused substep kernel, a combination kernel), 2 to 3
  times less traffic above 10 stages; a new form with its tests, golden lines and bench.
- **C** Neither: the catalogue's fixed tableaux are cheaper per step at every order here.

The owner chose **A** (#14 D9, 2026-12-12); #18 implements it. Recommended then: **A** now, with B a follow-up only after A's schemes are measured in the bench against `butcher-6` and
`cooper-verner-8` at equal accuracy: the case for B rests on the traffic ratio (2.5 for `euler-ex-6`), the case against
it on the residual count (2.3 times `butcher-6`'s at order 6).

## The measurement (#18 1.4)

Job 1373562 on the A30 (`docs/reference/performance.md`, *Extrapolation against the classical tableaux*), the logistic
equation to $t = 1$ at accuracies $10^{-6}$, $10^{-9}$, $10^{-12}$, the Butcher form:

- `midpoint-ex-6` takes the time of `butcher-6` to each accuracy (117.7 against 118.8 ms at $10^{-9}$), `midpoint-ex-8`
  that of `cooper-verner-8` (99.2 against 97.7 ms; 223.0 against 223.5 ms at $10^{-12}$); `euler-ex-6` 1.7 times
  `butcher-6`'s.
- The traffic estimate above was too high: the stage sums skip zero coefficients (#15 2.2, after this note), and the
  chains' rows are sparse. `euler-ex-6` makes 82 accesses a step, not 168, and its step takes 6.53 ms, against 6.8 ms
  re-estimated from the same rates (the 14 ms above assumed the full triangle). `midpoint-ex-8` makes 74, not 187.
- **The verdict on a chain form.** It would cut the extrapolations' integrator step from 6.4–6.5 ms to an estimated
  3.5 ms (68 or 65 accesses at the fused kernels' rate): `midpoint-ex-8` would then reach $10^{-12}$ in about 154 ms,
  0.69 times `cooper-verner-8`. In the Butcher form the extrapolations already match the classical tableaux of their
  order, so the form is a speed-up of about 1.5 at the highest accuracies, not a necessity. Recorded for the owner
  (#14 D9 option B, a follow-up issue if wanted).
