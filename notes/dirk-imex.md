# Diagonally implicit and IMEX Runge–Kutta schemes (issue #13, step 1.1)

What SELAH needs to know about the two families before it implements them, from the literature, with every tableau
checked by `notes/dirk-imex-check.py` (100-digit arithmetic). The tableaux are in `notes/methods/dirk/*.json` and
`notes/methods/imex/*.json`, each as its source prints it, with the source and where it was read. The reading guide
for the theory is the `ode-integration` bundle of llm-wiki (pages *Diagonally implicit Runge–Kutta methods*, *IMEX and
additive Runge–Kutta methods*, *Kennedy–Carpenter ARK methods*, *Stiff accuracy*, *Order reduction*, *Weak stage
order*, *Prothero–Robinson problem*); every statement below names the paper it rests on.

## 1. A DIRK stage is a fixed-point stage

A Runge–Kutta method $(A, b, c)$ is diagonally implicit when $a_{ij} = 0$ for $j > i$ and some $a_{ii} \ne 0$. Its
stage $i$ solves, one after the other,

$$Y_i = E_i + h\,a_{ii}\,R(t_n + c_i h, Y_i),\qquad E_i = y_n + h\sum_{j<i} a_{ij} K_j,\qquad K_j = R(t_n + c_j h, Y_j),$$

and the step is $y_{n+1} = y_n + h\sum_i b_i K_i$ (Butcher 1964, §1, who calls the class *semi-explicit*; Kennedy &
Carpenter 2016; Hairer & Wanner II, §IV.6). This is the equation SELAH's implicit multistep stages already pose,
$U = E + \gamma R(U)$ with $\gamma = h\,b_0$ (`docs/reference/stepper.md`, § Fixed-point stages): $E_i$ is a sum of
earlier residuals over the solution, which `selah_stage_state` builds for an explicit stage, and $\gamma_i = h\,a_{ii}$
is a per-stage `stage_gamma`. The caller's solver (`newton_solver`, `anderson_mixing`, `newton_krylov`, or its own)
solves the stage between `begin_stage` and `end_stage`, as for the multistep schemes (D1 = A).

**Subclasses.** SDIRK: every $a_{ii} = \gamma$, so a Newton iteration with a Jacobian frozen over the step factors one
matrix $I - h\gamma J$ for every stage. ESDIRK: $a_{11} = 0$ (an explicit first stage, $Y_1 = y_n$) and the other
diagonal entries equal. With an explicit first stage the first residual is the previous step's last one when the
method is stiffly accurate (the first-same-as-last property SELAH's Butcher form already uses).

## 2. Where a solved stage's derivative comes from (D2)

After the solve, the stage derivative $K_i$ enters every later stage and the update. Two ways to get it:

- **evaluate** $R(Y_i)$: one more residual per stage;
- **recover** it from the stage equation: $K_i = (Y_i - E_i)/(h\,a_{ii})$, no residual (D2 = B, $a_{ii} \ne 0$).

If the solver stops at $Y_i = Y_i^* + \delta$ ($Y_i^*$ the exact stage), the evaluated derivative is
$R(Y_i^*) + J\delta + O(\delta^2)$: the solve's error is multiplied by the Jacobian, whose norm is the stiffness. The
recovered one is $K_i^* + \delta/(h\,a_{ii})$: the error is multiplied by $1/(h\,a_{ii})$, independent of the
stiffness, and the stage equation holds exactly for the $(Y_i, K_i)$ the step uses. On $y' = \lambda y$ with
$|h\lambda| \gg 1$ the evaluated form amplifies $\delta$ by $|h\lambda|$ relative to the recovered one. This is the
argument of Hairer & Wanner II, §IV.8 (the implementation of implicit Runge–Kutta methods, where the stages are
solved for $z_i = Y_i - y_n$ and the update uses $d^T = b^T A^{-1}$ instead of new evaluations of $f$), as recalled:
the book was not available tonight, so the citation's section and page are left to the owner, and step 2.1 measures
the claim instead (a stage solved to a tolerance $\tau$: the step's error $O(\tau)$ whatever $\lambda$ with recovery,
growing with $|\lambda|$ with evaluation).

The recovered derivative needs $E_i$ kept apart from $Y_i$ until `end_stage`: one register per step (not per stage),
since $E_i$ is consumed by the recovery before $E_{i+1}$ is built.

## 3. What decides an implicit scheme's behaviour on stiff problems

Each quantity below is computed by the checker for every tableau.

- **Stage order** $q$: the largest $q$ with $A c^{k-1} = c^k / k$ for $k \le q$ (the simplifying assumption $C(q)$).
  An irreducible DIRK has $q \le 2$, and $q \le 1$ when $A$ is invertible (Ketcheson, Seibold, Shirokoff & Zhou 2020,
  Thm. 1; Biswas et al. 2023, Thm. 2.2); an ESDIRK reaches $q = 2$, never 3 (Kennedy & Carpenter 2003, §3.1.1: the
  second stage leaves $\tfrac43\gamma^3$).
- **Weak stage order** $q_{\mathrm w}$: the largest $q$ with $b^T A^j \tau^{(k)} = 0$ for $j < s$, $k \le q$, where
  $\tau^{(k)} = A c^{k-1} - c^k/k$ (Ketcheson et al. 2020; Biswas, Ketcheson, Seibold & Shirokoff 2023, Def. 3.1). It
  is not capped at 2 for DIRKs: the schemes of Biswas et al. (2023) reach $q_{\mathrm w} = 4$ and 5.
- **Stiff accuracy**: the last row of $A$ is $b$, so $y_{n+1} = Y_s$. With $A$ invertible it gives $R(\infty) = 0$, and
  an A-stable stiffly accurate method is then L-stable. With an explicit first stage $A$ is singular and stiff accuracy
  alone does not give $R(\infty) = 0$ (the trapezoidal ESDIRK: $R(-\infty) = -1$).
- **$R(-\infty)$, A- and L-stability**: $R(z) = 1 + z\,b^T(I - zA)^{-1}\mathbf 1$; A-stability is checked through the
  E-polynomial $E(y) = |Q(iy)|^2 - |P(iy)|^2 \ge 0$ ($R = P/Q$, Kennedy & Carpenter 2003, Eq. (29)) with the poles
  $1/a_{ii}$ in the right half-plane.
- **Internal stability**: the stage values' factors $R^{(i)}_{\mathrm{int}}(-\infty)$; a stage that amplifies at
  infinite stiffness (Griepentrog's methods: $-2.46$, $-4.91$, Kennedy & Carpenter 2003, Tables 10, 12) passes the
  solver's error on.

**Order reduction, predicted.** On the Prothero–Robinson problem $y' = \lambda(y - g) + g'$ the stage defects are
proportional to $\tau^{(k)}$ and reach the step through $z\,b^T(I - zA)^{-1}$; in the stiff limit this does not vanish
unless $b^T A^j \tau^{(k)} = 0$, so for $|h\lambda| \gg 1$ the observed rate falls below $p$, often to about the
stage order $q$, and weak stage order restores it to $\min(p, q_{\mathrm w})$ (Biswas et al. 2023, §2, Eqs. (6)–(8);
llm-wiki *Order reduction*, *Prothero–Robinson problem*). The checker's `--pr NAME` integrates that problem
exactly per stage in 100-digit arithmetic for $\lambda = -10^4$, 5 to 80 steps over $[0, 1]$ ($\lvert\lambda\Delta t
\rvert$ from 2000 to 125), $g(t) = \sin(t + 1/2)$; `--pr-fortran` writes the errors into `selah_vv_dirk`, which must
reproduce them (step 2.3 of #13; P7 of the verification pages). The slopes agree with the theory: the stiffly accurate
SDIRKs of stage order 1 converge at rate 1 whatever their order, with errors near $10^{-6}$ (the defect is damped by
$1/\lvert\lambda\rvert$); those that are not stiffly accurate (`gauss-1`, `crouzeix-3`, `kc-sdirk-5`) at about 2 with
errors near $10^{-5}$; the ESDIRKs of stage order 2 at 2.1 to 2.3 with errors near $10^{-10}$; the weak-stage-order
schemes at their $q_{\mathrm w}$ (`wso-433`, `wso-643` 3.0; `wso-744` 4.1; `wso-1255` 5.0).

**Decimals published to 10 digits** (`wso-432`, `wso-433`) meet their conditions to about $10^{-11}$ only, above double
precision. `--polish NAME` projects them onto their order conditions and weak-stage-order conditions by the
minimum-norm Gauss–Newton step $x \leftarrow x - J^T(JJ^T)^{-1}F(x)$ (stiff accuracy kept; the dependent rows of $J$
dropped by Gram–Schmidt in 100 digits), as #6 polished CF8: the largest change is $6\cdot10^{-12}$ and $1\cdot10^{-10}$
(within the printed digits, which the checker verifies against `a_printed`), the conditions then met to $10^{-100}$.

## 4. Additive (IMEX) pairs

An additive pair integrates $y' = R^{\mathrm E}(y) + R^{\mathrm I}(y)$ with an explicit tableau on $R^{\mathrm E}$ and a
DIRK on $R^{\mathrm I}$, on shared stage values:

$$Y_i = y_n + h\sum_{j<i} a^{\mathrm E}_{ij} K^{\mathrm E}_j + h\sum_{j\le i} a^{\mathrm I}_{ij} K^{\mathrm I}_j,\qquad
y_{n+1} = y_n + h\sum_i \big(b^{\mathrm E}_i K^{\mathrm E}_i + b^{\mathrm I}_i K^{\mathrm I}_i\big)$$

(Ascher, Ruuth & Spiteri 1997; Kennedy & Carpenter 2003, Eqs. (3)–(4)). Stage $i$ is again a fixed-point stage,
$E_i$ now summing both residual sets and $\gamma_i = h\,a^{\mathrm I}_{ii}$; the caller writes $K^{\mathrm E}_i$ and
$K^{\mathrm I}_i$ (D3: `rhs_register`, `rhs_implicit_register`), and $K^{\mathrm I}_i$ is recovered as in §2.

**Order conditions.** The conditions of an $N$-additive method are indexed by $N$-coloured rooted trees (Kennedy &
Carpenter 2003, §2.1.1, after Araújo, Murua and Sanz-Serna): every vertex takes one tableau, and the condition is
$b^{[\text{root}]} \cdot \Phi(t) = 1/\gamma(t)$, $\Phi(t)_i = \prod_u (A^{[u]}\Phi(u))_i$ over the root's children $u$.
The checker generates them: 2, 4, 14, 52, 214, 916 two-coloured trees at orders 1–6. With $b^{\mathrm E} = b^{\mathrm I}$
the root's colour does not matter, with $c^{\mathrm E} = c^{\mathrm I}$ a leaf's does not, and the conditions that
couple the two tableaux are the trees whose other vertices carry both colours: the checker counts 0, 0, 0, 2, 13, 63,
272 at orders 1–7, Kennedy & Carpenter's Table 4 (2, 13, 63, 272 at orders 4–7).

**Types.** Type I: $A^{\mathrm I}$ invertible. Type II: an explicit first implicit stage (ESDIRK; the Kennedy–Carpenter
pairs). Type ARS: type II with a zero first column and $b^{\mathrm I}_1 = 0$ (the padded DIRKs of Ascher et al.). A
stiffly accurate type-II implicit part is L-stable only if $R_\infty = \hat e^T \hat A^{-1}\hat a = 0$ (Orlando &
Bonaventura 2025, Eq. (68), citing Boscarino–Russo); the checker prints it. For the pair, the limit
$R(z_{\mathrm E}, -\infty)$ must vanish for every $z_{\mathrm E}$ (Kennedy & Carpenter 2003, Eq. (31)); the checker
evaluates it at three $z_{\mathrm E}$.

**Stage weights (D7).** A flux register refluxes $\sum_i b_i K_i$; with $b^{\mathrm E} \ne b^{\mathrm I}$ the explicit
and the implicit fluxes have their own weights, `stage_weight(k)` and `stage_weight_implicit(k)`.

## 5. Known misprints the checker must catch

- Orlando & Bonaventura (2025), Table 1, print $a^{\mathrm I}_{32}$ of ARK3(2)4L[2]SA with a plus sign: the row sums
  to 0.787 instead of $c_3 = 3/5$ (llm-wiki *IMEX Runge–Kutta*, Qualifications). File `imex/ark3-kc-misprint-ob2025`,
  `"expect": "fail"`.
- Nurkhametova et al. (2026) print SDIRK32's embedded weights summing to about 0.379 (llm-wiki *Diagonally implicit
  Runge–Kutta methods*, Qualifications). File `dirk/kc-sdirk-32-misprint-n2026`, `"expect": "fail"`.

- Kennedy & Carpenter (2016), §7.1.3, print the SDIRK4M of $\gamma = 1/4$ with $a_{42} = +201/2990$: the method is then
  not even of order 3. Solving the order conditions from the printed $\gamma$, $c$ and the other printed entries gives
  every other printed value and $a_{42} = -201/2990$ (and, from the row sum, $a_{41} = 12698/37375$), with which the
  method has order 4 exactly and its embedded weights order 3, and $\hat R(-\infty) = -0.5$ as the review states
  (found by the checker, derived twice independently). Files `dirk/kc-sdirk-43-printed` (`"expect": "fail"`) and
  `dirk/kc-sdirk-43` (the corrected sign; a second printing to confirm it is left to the owner).

## 6. What is not here

- **Kennedy & Carpenter (2019)**, ARK4(3)7L[2]SA1 and ARK5(4)8L[2]SA2 (*Appl. Numer. Math.* 136): no public full text
  was found (NTRS, OSTI, OpenAlex); nothing is reconstructed from memory or from software.
- **Kværnø's ESDIRKs** (2004, *BIT* 44): the only full printing reached, Pan, Yan, Peiró & Sherwin (2022, App. A),
  does not match the review's description of Kværnø's methods for two of the three (diagonal 0.29289 against 0.43587
  for the 3(2) pair; $\gamma = 0.27$, $c_3 = 1.278$ against 0.26 and 1.230 for the 5(4) pair). They are left out until
  Kværnø's paper is read.
- **Hairer–Wanner SDIRK4** is typed from memory of the book's Table IV.6.5 and validated by its order conditions
  (order 4, embedded 3, stiffly accurate, L-stable); the reading of the book is left to the owner.

## 7. The catalogue

The table is the checker's output (`python3 -I notes/dirk-imex-check.py --summary`), kept in
`notes/dirk-imex-check.txt`.
