# The integrators ADAM deleted, moved to SELAH: the theory behind SELAH #3

*2026-11-29, night selah3-leapfrog. The theory check of szaghi/SELAH#3. Labels: **[wiki: path]** an llm-wiki page of
the `ode-integration` bundle (`/home/stefano/llm-wiki/ode-integration/wiki/`); **[paper: DOI]** the primary source
(DOIs checked on Crossref; **read** when the full text was read for this note); **[computed]** computed by
`notes/integrators-adam-move-check.py` (output: `notes/integrators-adam-move-check.txt`) and, where a test exists,
reproduced by a SELAH test.*

ADAM deleted three integrators no application could run (szaghi/adam#134, ADAM `ba801226`): the leapfrog with the
Robert–Asselin–Williams filter, the Blanes–Moan splitting and the commutator-free Magnus integrator. SELAH takes over
the first two; the third leaves #3 for an issue of its own (#3, D1).

## 1. Blanes–Moan S6 and S10

**Definition.** A symmetric composition of the exact (or exactly integrable) sub-flows of a two-part splitting
$u' = F_A(u) + F_B(u)$,
$\psi_h = \varphi^{A}_{a_1h}\circ\varphi^{B}_{b_1h}\circ\varphi^{A}_{a_2h}\circ\dots\circ\varphi^{A}_{a_mh}\circ\dots
\circ\varphi^{B}_{b_1h}\circ\varphi^{A}_{a_1h}$ (ABA, palindromic), with $\sum a = \sum b = 1$; S6 has 6 B-stages and
order 4, S10 has 10 and order 6 [paper: 10.1016/S0377-0427(01)00492-7; wiki: methods/composition-methods.md, table of
§8.2: "6-BM02 / 10-BM02" are the recommended order-4 and order-6 two-part splittings]. A symmetric composition has
even order [wiki: methods/composition-methods.md]. SELAH stores the half sequence and expands the palindrome
(`src/lib/selah_splittings.F90`, `palindrome`); a sub-flow is a forward-Euler step of its partition, exact when that
partition's residual does not depend on its own variables (Maxwell's B and D, a drift and a kick).

**Digits.** SELAH's S6 and S10 are ADAM's `blanes_moan_object` digits, digit for digit [computed: parsed from both
sources]. The closures $a_m = 1 - 2\sum_{i<m} a_i$, $b_{\text{last}} = 1/2 - \sum b_i$ make $\sum a = \sum b = 1$ by
construction, so a sum test checks no digit. What checks them is the local error of the composition on two
non-commuting matrices in 80-digit arithmetic, against $e^{h(A+B)}$ [computed]:

| Scheme | Slopes of $E(h)$, $h = 2^{-3}..2^{-7}$ | Residual the printed digits leave |
|---|---|---|
| `blanes-moan-s6` | 4.961, 4.981, 4.990, 4.995 (exact order 4: 5) | $E(h)/h^3 \to 2.6\cdot10^{-17}$ |
| `blanes-moan-s10` | 6.999, 6.999, 7.000, 7.001 (exact order 6: 7) | $E(h)/h^3 \to 1.0\cdot10^{-16}$ |

The order-2 conditions are met by the printed digits to $10^{-16}$ to $10^{-17}$, the rounding of 15–16 significant
digits; every higher condition is met to the precision the slopes resolve. So the printed digits are those of an
order-4 and an order-6 method, to R8P precision. On these matrices the leading error constants are $C = 1.2\cdot10^{-4}$
(S6) and $2.9\cdot10^{-6}$ (S10), so the residual term $\delta h^3$ overtakes $C h^{p+1}$ only below $h = 4.7\cdot10^{-7}$
(S6) and $2.4\cdot10^{-3}$ (S10), where the local error is near $10^{-36}$ and $10^{-24}$, far below R8P round-off
[computed]: SELAH's observed orders 4.000 and 6.00 (`selah_test_splittings`) are those of the exact coefficients.

**Against the paper's table** (2026-11-30, the owner's copy of the paper, **read**: Table 2, "New PRK methods using
composition (7)"). All 14 free coefficients of S6 ($a_1..a_3$, $b_1, b_2$) and S10 ($a_1..a_5$, $b_1..b_4$) equal the
printed ones digit for digit; SELAH's literals only pad four of them with a trailing zero (S6 $a_2$; S10 $a_2$, $a_4$,
$a_5$). The closures are the paper's ($b_{\text{last}} = 1/2 - \sum b_i$, $a_{\text{last}} = 1 - 2\sum a_i$), and the
composition is the paper's (7), $S_s = e^{a_1hA}e^{b_1hB}\cdots e^{a_shA}e^{b_shB}e^{a_{s+1}hA}$, symmetric, $a_1$ on
$A$ first: SELAH's `palindrome` with `first` the partition of $A$. The table gives the effective errors $E_f = 0.56$
(S6) and 1.12 (S10). With the order check above, the digits are Blanes and Moan's optimised solutions, not only some
order-4 and order-6 members of the family. (Neither arXiv:0812.0377 nor Acta Numer. 33 (2024)
[paper: 10.1017/S0962492923000077] prints them.)

**ADAM's loop** (`integrate_blanesmoan`, `adam_prism_cpu_object.F90:4150-4171`): `nc` pairs (B += $b_s\Delta t R_B$,
then D += $a_s\Delta t R_D$) with $b_{nc} = 0$ [computed]:

| As ADAM runs it | Flows | $\sum a$ | $\sum b$ | Slopes of $E(h)$ |
|---|---|---|---|---|
| S6 | 8 | 0.609688 | 0.5 | 0.996 … 0.999 |
| S10 | 12 | 0.137237 | 0.5 | 0.988 … 0.998 |

The local error is $O(h)$: the step is not consistent (no order). Three defects: half of the palindrome only, its
flows interleaved B first while the composition starts with $a_1$ on A, and the full residual evaluated twice per pair.
`selah_test_splittings` reproduces it (#3, 1.2).

## 2. Leapfrog and the Robert–Asselin–Williams filter

*(Step 2.1 of #3.)* Sources: Williams (2009) [paper: 10.1175/2009MWR2724.1, **read**: the author's copy,
`met.reading.ac.uk/~williams/publications/i1520-0493-137-8-2538.pdf`], which also restates Robert (1966)
[paper: 10.2151/jmsj1965.44.5_237] and Asselin (1972) [paper: 10.1175/1520-0493(1972)100<0487:FFFTI>2.3.CO;2];
Williams (2011) [paper: 10.1175/2010MWR3601.1] (the filter with semi-implicit steps, not read) and Amezcua, Kalnay &
Williams (2011) [paper: 10.1175/2010MWR3530.1] (the filter in a climate model, not read). The wiki has the unfiltered
leapfrog only, as a weakly stable two-step method [wiki: methods/linear-multistep-method.md, §SSP and positivity;
methods/local-time-stepping.md, the second-order form]: the filter is a gap of the wiki (§4).

### 2.1 Definition

The leapfrog is a two-step method on three time levels, $U^{n+1} = U^{n-1} + 2\Delta t\,R(t^n, U^n)$: one residual
evaluation per step, at $t^n$. Its second characteristic root is the **computational mode**, an oscillation between even
and odd steps [paper: Williams 2009, §1]. The filter of Williams (2009, eqs. (7)–(9)) displaces the inner point by
$\alpha d$ and the outer one by $(\alpha-1)d$, $d = \tfrac{\nu}{2}(\bar U^{n-1} - 2U^n + U^{n+1})$, with $0\le\alpha\le1$:
$\alpha = 1$ is the Robert–Asselin filter (RA), $\alpha = 1/2$ conserves the three-level mean
$(U^{n-1}+U^n+U^{n+1})/3$ (the two displacements cancel), and the leapfrog step reads the *singly filtered* $U^n$ and the
*doubly filtered* $\bar U^{n-1}$. SELAH runs it in place on two registers besides the solution, the history $h$ and the
residual $r$ ($q$ holds $U^n$):

$$\text{new} = h + 2\Delta t\,r,\quad d = \tfrac{\nu}{2}(h - 2q + \text{new}),\quad h \leftarrow q + \alpha d,\quad
q \leftarrow \text{new} + (\alpha-1)d .$$

On $y' = \mu y$ this step is a $2\times2$ transfer matrix on $(h, q)$ whose characteristic polynomial is Williams's
eq. (11),
$$A^2 - \bigl(\nu + 2(1 - \tfrac{\nu(1-\alpha)}{2})\,\mu\Delta t\bigr)A + (\nu - 1 + \alpha\nu\,\mu\Delta t) = 0,$$
its eigenvalues equal to the roots to $9\cdot10^{-41}$ on 24 cases [computed]: the in-place kernel *is* Williams's
scheme. With $\nu = 0$ it is the unfiltered leapfrog, bitwise ($d = 0$).

**ADAM's filter** formed $\tfrac{\nu}{2}(U^n - U^{n+1})$ (its `q_old(:,2)` already held $U^{n+1}$) and added the $\alpha$
share to a copy the next step overwrote. On a constant sequence both forms give $d = 0$; on the linear sequence 1, 2, 3
SELAH's $d$ is 0 and ADAM's $-0.1$ ($\nu = 0.2$) [computed]. A filter must leave a linear sequence alone (it damps
curvature): the linear sequence is the regression test.

### 2.2 Orders, stability, computational mode

From the roots, physical mode $A_+$ (the root nearer 1) and computational mode $A_-$; errors at $t = 1$, $\omega = 1$,
$\Delta t = 2^{-4}..2^{-9}$; bounds by a scan and a bisection to $10^{-12}$ of the first crossing of $\max|A_\pm| = 1$
[computed; the orders agree with Williams 2009, Table 1]:

| Scheme | $\nu$ | $\alpha$ | Amplitude (drift) order | Phase order | Imaginary-axis bound | Real-axis bound | $\lvert A_-\rvert$, $\mu\Delta t\to0$ |
|---|---|---|---|---|---|---|---|
| leapfrog | 0 | — | exact ($\lvert A_+\rvert = 1$) | 2 | 1 | 0 | 1 |
| RA | 0.2 | 1 | 1 | 2 | 0.9045340337 | 0.1818181818 | 0.8 |
| RA, ADAM's $\nu$ | 0.01 | 1 | 1 | 2 | 0.9950124377 | 0.0099502488 | 0.99 |
| RAW, mean-conserving | 0.2 | 0.5 | 3 | 2 | **0** | 0.2 | 0.8 |
| `leapfrog-raw` defaults | 0.2 | 0.53 | 1 (tiny constant) | 2 | 0.4371414817 | 0.1988071571 | 0.8 |
| RAW | 0.1 | 0.53 | 1 (tiny constant) | 2 | 0.4497913423 | 0.0997008973 | 0.9 |

- **Orders.** Every filter keeps the phase second order; only $\alpha = 1/2$ makes the amplitude third order, every
  other $\alpha$ leaves it first order (with a constant $\propto \nu(\alpha - 1/2)$, small near 1/2) [paper: Williams
  2009, §3 and Table 1; computed]. These are orders of the amplification factor, the amplitude *drift*; the error of
  the stored state at a fixed time is second order at best for any filter (see "The stored value is displaced"
  below). So the global error of a filtered run is first order unless $\alpha = 1/2$, and second order then.
- **Stability on the imaginary axis.** Unfiltered: $|A_\pm| = 1$ for $\omega\Delta t \le 1$ (bound 1, a double root at 1).
  $\alpha = 1/2$ is unconditionally unstable, $|A_+| - 1 \sim +(\omega\Delta t)^4$ [paper: Williams 2009, §3], bound 0.
  $\alpha$ slightly above 1/2 restores a finite range; Williams's estimate (21), $\sqrt{8(\alpha-\tfrac12)(1-\tfrac\nu2)}$,
  gives 0.4648 for the defaults against the computed 0.4371. The RA values fit $\sqrt{(1-\nu/2)/(1+\nu/2)}$ (imaginary)
  and $\nu/(1+\nu/2)$ (real) to ten digits [computed: an observation on two values of $\nu$, not a derivation]. The
  bound table in $\nu$, $\alpha$ is in `notes/integrators-adam-move-check.txt`; the stepper's `imag_axis_bound` and
  `real_axis_bound` compute the same first crossings from the same quadratic.
- **Stability on the real axis.** The unfiltered leapfrog is unstable for every decay, $|A_-| = \lambda\Delta t +
  \sqrt{1 + \lambda^2\Delta t^2} > 1$; the filter makes small decays stable, up to $\lambda\Delta t \approx \nu$
  [computed]. A damped problem through the unfiltered leapfrog is valid on a short horizon only.
- **Computational mode.** At $\mu\Delta t\to0$ the roots are 1 and $\nu - 1$: the filter damps the computational mode by
  $|1-\nu|$ per step (0.8 for $\nu = 0.2$), the unfiltered leapfrog not at all.
- **The stored value is displaced** (found by `selah_vv_leapfrog`, #3 3.4). The state after a step is the *singly*
  filtered $U^{n+1}$, displaced from the solution by $(\alpha-1)d = O(\nu(1-\alpha)\Delta t^2)$, a bias that does not
  grow. Williams's third amplitude order is that of the amplification factor (the drift); the error of the stored state
  at a fixed time is second order for every $\alpha \ne 1$, $\alpha = 1/2$ included: RAW-1/2 at 512 steps per unit
  time, amplitude error $1.1\cdot10^{-7}$ at $t = 1$, drift between $t = 1$ and 2 $1.2\cdot10^{-10}$ (orders 2.00 and
  3.00). The tests measure the drift for the amplitude order ([A9](/verification/accuracy/leapfrog)). [computed]

### 2.3 Start-up, step changes, uses

- **Start-up** (#3 D2). At $n = 0$ there is no $U^{-1}$. SELAH's leapfrog stepper runs one `ssp-22` step in the
  two-register form, whose $u^n$ register then holds $U^0$, the history the first leapfrog step needs. A one-step start
  of order 2 commits one $O(\Delta t^3)$ local error, so the global order 2 is kept; on $y' = iy$ the computational mode
  it excites has amplitude $\approx\Delta t^4/16$ [computed: $|c_-|/\Delta t^3$ halves with $\Delta t$]. Williams
  (2009, Fig. 2) starts with one forward step; a periodic restart is also how some models control the computational
  mode without a filter [paper: Williams 2009, §1, Pfeffer et al. 1992].
- **Constant step** (#3 D3). The scheme and its filter assume equal steps; a change of $\Delta t$ needs a restart.
- **Uses.** One evaluation per step, second order, oscillatory problems: non-separable hyperbolic systems. A separable
  one (Maxwell's B and D, positions and momenta) is better served by `strang` with those partitions, the staggered
  leapfrog (Yee): self-starting, no computational mode, no filter.
- **Defaults** (#3 D6). `leapfrog-raw`: $\nu = 0.2$, $\alpha = 0.53$, the values of Williams (2009, Figs. 2 and 5), in
  the practical range $\nu = O(0.01\text{–}0.2)$ he quotes; ADAM's $\nu = 0.01$ is in that range.

## 3. Commutator-free Magnus: why it is not moved

ADAM's CFM-4 was a four-stage explicit Runge–Kutta of order 2 (#3 §2). A commutator-free Magnus method needs the
action of exponentials of Gauss-node combinations of $A(t)$ [paper: 10.1016/j.apnum.2005.11.004; 10.1137/05063042;
10.1016/j.jcp.2011.04.006; 10.1016/j.cpc.2017.07.016]. SELAH's stages are box-local and driven by the caller, with no
global reduction: a Krylov action is out of reach, a fixed-degree Taylor action is a polynomial Runge–Kutta on a linear
autonomous problem, and adaptive degree breaks the fixed stage loop. It moves to an issue of its own (#3 D1, 4.1).

## 4. Gaps of the llm-wiki

- The Robert–Asselin and RAW filters (Robert 1966, Asselin 1972, Williams 2009 and 2011, Amezcua et al. 2011): only the
  unfiltered leapfrog is described.
- The commutator-free Magnus families (Blanes & Moan 2006, Thalhammer 2006, Alvermann & Fehske 2011, Blanes, Casas &
  Thalhammer 2017): not ingested.
- The Blanes–Moan (2002) coefficients: cited by stage count, not printed.

## References

- A. J. Robert (1966), J. Meteor. Soc. Japan 44, 237–245, https://doi.org/10.2151/jmsj1965.44.5_237
- R. Asselin (1972), Mon. Wea. Rev. 100, 487–490, https://doi.org/10.1175/1520-0493(1972)100<0487:FFFTI>2.3.CO;2
- P. D. Williams (2009), Mon. Wea. Rev. 137, 2538–2546, https://doi.org/10.1175/2009MWR2724.1 (read)
- P. D. Williams (2011), Mon. Wea. Rev. 139, 1996–2007, https://doi.org/10.1175/2010MWR3601.1
- J. Amezcua, E. Kalnay, P. D. Williams (2011), Mon. Wea. Rev. 139, 608–619, https://doi.org/10.1175/2010MWR3530.1
- S. Blanes, P. C. Moan (2002), J. Comput. Appl. Math. 142, 313–330, https://doi.org/10.1016/S0377-0427(01)00492-7
- S. Blanes, F. Casas, A. Murua (2024), Acta Numer. 33, 1–161, https://doi.org/10.1017/S0962492923000077
- S. Blanes, P. C. Moan (2006), Appl. Numer. Math. 56, 1519–1537, https://doi.org/10.1016/j.apnum.2005.11.004
- M. Thalhammer (2006), SIAM J. Numer. Anal. 44, 851–864, https://doi.org/10.1137/05063042
- A. Alvermann, H. Fehske (2011), J. Comput. Phys. 230, 5930–5956, https://doi.org/10.1016/j.jcp.2011.04.006
- S. Blanes, F. Casas, M. Thalhammer (2017), Comput. Phys. Commun. 220, 243–262, https://doi.org/10.1016/j.cpc.2017.07.016

DOIs, titles, volumes and pages checked on Crossref on 2026-11-29.
