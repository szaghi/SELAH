# Padé degree selection for the Magnus exponentials (#12, 1.2)

The dense action of `magnus_stepper` (`MAGNUS_DENSE`) and the Krylov action's small Hessenberg exponential
(`expm_host`) share one exponential, `src/lib/selah_magnus_expm.INC`. Before #12 it always used the diagonal Padé
approximant of degree 8 after scaling to $\|X/2^s\|_1 \le 1$. This note gives the backward-error thresholds that let
the degree follow the norm instead, the cost of each degree, and why every degree keeps the exponential of a
skew-symmetric block orthogonal. `notes/magnus-expm-theta.py` computes the thresholds; `notes/magnus-expm-theta.txt` is
its output.

## 1. The backward error of the [m/m] approximant

Let $r_m(x) = p_m(x)/p_m(-x)$, with $p_m(x) = \sum_{j=0}^m \frac{(2m-j)!\,m!}{(2m)!\,j!\,(m-j)!} x^j$. Higham (2005,
SIAM J. Matrix Anal. Appl. 26(4), 1179–1193, section 3) writes $r_m(X) = e^{X + \Delta X}$ with

$$
\Delta X = h_{2m+1}(X), \qquad h_{2m+1}(x) = \log\!\big(e^{-x} r_m(x)\big) = \sum_{k \ge 2m+1} c_k x^k ,
$$

so that $\|\Delta X\| / \|X\| \le f(\|X\|)/\|X\|$ with $f(x) = \sum_k |c_k| x^k$. The threshold $\theta_m$ is the
largest $\theta$ with $f(\theta)/\theta \le u$. For $\|X\| \le \theta_m$ the approximant is the exact exponential of a
matrix within the unit roundoff $u$ of $X$ (relative): as good as rounding $X$ to the working precision. The series
starts at $x^{2m+1}$ (the script checks this). It is summed in 100 digits to 400 terms, and $\theta_m$ found by bisection.

| $m$ | products | $\theta_m$, $u = 2^{-53}$ (R8P) | Higham (2005), table 2.3 | $\theta_m$, $u = 2^{-24}$ (R4P) |
|---|---|---|---|---|
| 3 | 2 | 1.495585217958291e-2 | 1.495585217958292e-2 | 4.258730034898e-1 |
| 5 | 3 | 2.539398330063232e-1 | 2.539398330063230e-1 | 1.880152698534 |
| 7 | 4 | 9.504178996162932e-1 | 9.504178996162932e-1 | 3.925724846433 |
| 9 | 5 | 2.097847961257068 | 2.097847961257068 | 6.249156334514 |

The double-precision values agree with Higham's to 15 digits, well past the 3 the gate asks for.

**The degree in use before #12.** Degree 8 at $\|X\|_1 \le 1$ has a backward-error bound of $2.2 \times 10^{-19}$:
500 times below $u$. Its own threshold is $\theta_8 = 1.473$, so the scaling to 1 costs an extra squaring for
$1 < \|X\| \le 1.47$. In single precision the same rule wastes still more: degree 7 would reach $\|X\| = 3.93$.

## 2. The cost of one approximant

For an $n \times n$ block, after the scaling $X \leftarrow X / 2^s$ with $s$ the least integer such that
$\|X/2^s\|_1 \le \theta_m$:

- the even powers: $X^2$ ($m = 3$); $X^2, X^4$ ($m = 5$); $X^2, X^4, X^6$ ($m = 7$); $X^2, X^4, X^6 = X^4X^2, X^8 =
  X^4X^4$ ($m = 9$);
- $V = \sum_{j \text{ even}} b_j X^j$, $W = \sum_{j \text{ odd}} b_j X^{j-1}$, $U = X W$: one product;
- the solve $(V - U) F = V + U$ with $n$ right-hand sides: LU with partial pivoting and $n$ forward and back
  substitutions, about $\tfrac{4}{3} n^3$ multiply-adds;
- $s$ squarings, one product each.

| Degree | products | $\|X\|_1$ covered without squaring (R8P) |
|---|---|---|
| 3 | 2 | ≤ 0.01496 |
| 5 | 3 | ≤ 0.2539 |
| 7 | 4 | ≤ 0.9504 |
| 9 | 5 | ≤ 2.098, beyond it $s = \lceil \log_2(\|X\|_1/\theta_9) \rceil$ squarings |
| 8 (before #12) | 5 | ≤ 1, beyond it $s = \lceil \log_2 \|X\|_1 \rceil$ squarings |

The rule: take the smallest $m \in \{3, 5, 7, 9\}$ with $\|X\|_1 \le \theta_m$; otherwise $m = 9$ and scale to
$\theta_9$. Degree 9 then costs what degree 8 cost, and saves a squaring wherever $\|X\|_1 \in (2^k, 2.098 \cdot 2^k]$,
$k \ge 0$. The two exponentials of a `cf4-2` step in the benchmark (`selah_bench_stepper`):

| Operation | $\|X\|_1$ | before (degree 8) | degree selection |
|---|---|---|---|
| op 36, $h = 10^{-3}$ | 0.96e-3, 1.54e-3 | 5 products, $s = 0$ | degree 3: 2 products |
| op 51, $h = 2.6$ | 2.50, 4.00 | 5 products, $s = 2$ (both): 7 | degree 9, $s = 1$ (both): 6 |

The norm is computed before the degree is chosen in both versions, so the selection adds only a few comparisons.

## 3. Every degree keeps a skew-symmetric block's exponential orthogonal

For a real skew-symmetric $X$ ($X^T = -X$), $p_m(X)^T = p_m(X^T) = p_m(-X)$. The polynomials in $X$ commute, so

$$
r_m(X)^T = p_m(-X)^{-T}\, p_m(X)^T = p_m(X)^{-1} p_m(-X) = r_m(X)^{-1} ,
$$

for every $m$. The approximant is orthogonal in exact arithmetic whatever the degree, and the squarings keep it so.
The `skew` flag of `magnus_stepper` and the norm-preservation checks of #6 (`selah_test_magnus`, `selah_vv_magnus`)
therefore mean the same under degree selection. What changes is the rounding error of the orthogonality: fewer products
leave less of it, and the gate of 2.1 bounds it at 16 eps.

## 4. Coefficients

$b_j = \frac{(2m-j)!\,m!}{(2m)!\,j!\,(m-j)!}$, so $b_0 = 1$ and $b_1 = 1/2$ for every $m$:

- $m = 3$: $b = (1, 1/2, 1/10, 1/120)$;
- $m = 5$: $b = (1, 1/2, 1/9, 1/72, 1/1008, 1/30240)$;
- $m = 7$: $b = (1, 1/2, 3/26, 5/312, 5/3432, 1/11440, 1/308880, 1/17297280)$;
- $m = 9$: $b = (1, 1/2, 2/17, 7/408, 7/4080, 1/8160, 1/159120, 1/4455360, 1/196035840, 1/17643225600)$.

The script derives the same values from the formula; 2.1 writes them as exact rational parameters, divided at compile
time in the working kind, as the degree-8 coefficients are today (`MX_C1`–`MX_C8` in `selah_magnus.F90`).
