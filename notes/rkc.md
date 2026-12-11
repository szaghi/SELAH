# Runge–Kutta–Chebyshev without a run-time recurrence (#14, phase 3)

## The schemes

A Runge–Kutta–Chebyshev (RKC) step of s stages advances $u' = F(t, u)$ by the three-term recurrence

$$Y_0 = u^n,\quad Y_1 = Y_0 + \tilde\mu_1\Delta t\,F_0,\quad
Y_j = (1-\mu_j-\nu_j)Y_0 + \mu_jY_{j-1} + \nu_jY_{j-2} + \tilde\mu_j\Delta t\,F(Y_{j-1}) + \tilde\gamma_j\Delta t\,F_0,$$

$u^{n+1} = Y_s$, whose stability polynomial is a shifted, scaled Chebyshev polynomial: the real-axis limit grows as
$s^2$, against $s$ for any other explicit family. With $T_j$ the Chebyshev polynomials and $w_0 = 1 + \varepsilon/s^2$
(the damping $\varepsilon$ keeps $|P_s| < 1$ inside the interval, so that a rounding is not left undamped):

| | RKC1 (van der Houwen & Sommeijer 1980) | RKC2 (Verwer, Hundsdorfer & Sommeijer 1990; Sommeijer, Shampine & Verwer 1997) |
|---|---|---|
| order | 1 | 2 |
| $\varepsilon$ | 0.05 | 2/13 |
| $w_1$ | $T_s(w_0)/T_s'(w_0)$ | $T_s'(w_0)/T_s''(w_0)$ |
| $b_j$ | $1/T_j(w_0)$ | $T_j''(w_0)/T_j'(w_0)^2$ ($j \ge 2$), $b_0 = b_1 = b_2$ |
| $P_s(z)$ | $T_s(w_0 + w_1 z)/T_s(w_0)$ | $a_s + b_sT_s(w_0 + w_1 z)$, $a_j = 1 - b_jT_j(w_0)$ |

and for both $\mu_j = 2w_0b_j/b_{j-1}$, $\nu_j = -b_j/b_{j-2}$, $\tilde\mu_j = 2w_1b_j/b_{j-1}$, $\tilde\mu_1 = b_1w_1$,
$\tilde\gamma_j = -a_{j-1}\tilde\mu_j$ ($a_j = 0$ for RKC1).

## No recurrence on the device (D2)

The coefficients need Chebyshev polynomials at $w_0$: a recurrence of $s$ terms in each of them, and the stage count
would be chosen per step. SELAH computes every set for $2 \le s \le 16$ once, in 50 digits
(`notes/rkc-check.py --fortran`), and types them as constants: changing $s$ changes the scalars a kernel receives,
never a register or a loop (D5: $s$ from a caller-supplied $\rho(J)\Delta t$ through a host function).

## The real-axis limit, closed forms

RKC1: $|T_s(x)| \le T_s(w_0)$ on $[-w_0, w_0]$, so $\beta(s) = 2w_0/w_1$, $2s^2$ undamped. RKC2: for even $s$,
$P_s = +1$ where $T_s(x) = T_s(w_0)$, $x = -w_0$, so $\beta = 2w_0/w_1$; for odd $s$, $P_s = -1$ where
$T_s(x) = -(1 + a_s)/b_s$, $x_b = -\cosh(\operatorname{acosh}((1+a_s)/b_s)/s)$, so $\beta = (w_0 - x_b)/w_1$.
`notes/rkc-check.py` bisects $|P_s(-\beta)| = 1$ with $P_s$ evaluated by the stage recurrence itself (the power basis
loses every digit at $|z| \sim s^2$) and finds the closed forms to $10^{-41}$; $\beta/s^2 \to 1.936$ (RKC1) and about
0.65 (RKC2, as Sommeijer, Shampine & Verwer state). The recurrence converted to Butcher arrays meets every order
condition to $10^{-40}$ (order 1 and 2), and the internal amplification of its Butcher form (phase 1's measure) grows
with $s$: 58 for `rkc1-16`, 141 for `rkc2-15` (`notes/rkc-check.txt`).
