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

**Not checked: the digits against the paper's table.** The paper is behind Elsevier's paywall; neither the Blanes,
Casas & Murua review of 2008 (arXiv:0812.0377, its Table 5 cites "6-[16]" and "10-[16]" by stage count only) nor their
Acta Numerica survey of 2024 [paper: 10.1017/S0962492923000077] prints the coefficients. The order check above shows
the digits are those of order-4 and order-6 ABA compositions with 6 and 10 stages, but not that they are Blanes and
Moan's optimised solution among the family (the order conditions leave free parameters). Left to the owner (#3, 1.1).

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

*(Step 2.1 of #3.)*
