---
title: Sources
---

# Sources

The schemes, the forms and the properties SELAH implements and verifies, with the work they come from.

## Runge–Kutta schemes and forms

- L. Euler, *Institutionum calculi integralis*, vol. 1, St Petersburg (1768). `euler`, the forward Euler step.
- J. C. Butcher, *Numerical Methods for Ordinary Differential Equations*, 3rd ed., Wiley, 2016. The Butcher form,
  the order conditions as rooted trees.
- W. Kutta, *Beitrag zur näherungsweisen Integration totaler Differentialgleichungen*, Z. Math. Phys. 46 (1901)
  435–453. The classic `rk4`, and `kutta-3`, his third-order scheme.
- C.-W. Shu, S. Osher, *Efficient implementation of essentially non-oscillatory shock-capturing schemes*, J. Comput.
  Phys. 77 (1988) 439–471. The Shu–Osher form, `ssp-22` and `ssp-33`.
- S. Gottlieb, C.-W. Shu, *Total variation diminishing Runge–Kutta schemes*, Math. Comp. 67 (1998) 73–85.
- S. Gottlieb, C.-W. Shu, E. Tadmor, *Strong stability-preserving high-order time discretization methods*, SIAM Rev.
  43 (2001) 89–112. The SSP property and coefficient, the theorem of [P1](/verification/properties/ssp-tvd).
- R. J. Spiteri, S. J. Ruuth, *A new class of optimal high-order strong-stability-preserving time discretization
  methods*, SIAM J. Numer. Anal. 40 (2002) 469–491. `ssp-54`.
- L. Isherwood, Z. J. Grant, S. Gottlieb, *Strong stability preserving integrating factor Runge–Kutta methods*, SIAM J.
  Numer. Anal. 56 (2018) 3276–3307. The 15-digit coefficients of `ssp-54`.
- D. I. Ketcheson, *Highly efficient strong stability-preserving Runge–Kutta methods with low-storage
  implementations*, SIAM J. Sci. Comput. 30 (2008) 2113–2136. `ssp-104` and its two-register recipe; and (#14) the
  families SSPRK(s,2), eqs. (3.8)–(3.9) and Pseudocode 1, `ssprk-32` … `ssprk-162` (`ssprk-32`, `ssprk-42`,
  `ssprk-52`, `ssprk-62`, `ssprk-72`, `ssprk-82`, `ssprk-92`, `ssprk-102`, `ssprk-112`, `ssprk-122`, `ssprk-132`,
  `ssprk-142`, `ssprk-152`, `ssprk-162`), and SSPRK(n²,3), Theorem 3, eqs. (3.10) and Pseudocode 2, `ssprk-93` and
  `ssprk-163`, with their two-register implementations (the abscissa ranges of eq. (3.11) are misprinted; his 2009
  thesis, eq. (6.19), has them right).
- J. H. Williamson, *Low-storage Runge–Kutta schemes*, J. Comput. Phys. 35 (1980) 48–56. The 2N form, `lsrk-33`.
- C. A. Kennedy, M. H. Carpenter, R. M. Lewis, *Low-storage, explicit Runge–Kutta schemes for the compressible
  Navier–Stokes equations*, Appl. Numer. Math. 35 (2000) 177–219; read in the report NASA/CR-1999-209349 (ICASE 99-22),
  Tables 1 and 2 and the algorithms of App. A. The 2R+ and 3R+ forms (#14) and their pairs, `kcl-32-2r`
  (RK3(2)4[2R+]C), `kcl-43-2r` (RK4(3)5[2R+]C), `kcl-54-2r` (RK5(4)9[2R+]S), `kcl-43-3r` (RK4(3)5[3R+]C) and
  `kcl-54-3r` (RK5(4)8[3R+]C).
- D. I. Ketcheson, *Runge–Kutta methods with minimum storage implementations*, J. Comput. Phys. 229 (2010) 1763–1773,
  Table 6 and Algorithm 6 (the author's postprint; its Algorithm 6 misses the S2 := 0 of Algorithms 3 and 5). The 3S*
  form (#14) and `ketcheson-43-3s`, RK4(3)5[3S*], its estimate from the δ coefficients.
- M. Parsani, D. I. Ketcheson, W. Deconinck, *Optimized explicit Runge–Kutta schemes for the spectral difference
  method applied to wave propagation problems*, SIAM J. Sci. Comput. 35 (2013) A957–A986, Appendix A (arXiv:1207.5830).
  `pkd-53-3s`, `pkd-94-3s`, `pkd-105-3s`, their ERK(5,3), ERK(9,4), ERK(10,5) in 3S*.
- H. Ranocha, L. Dalcin, M. Parsani, D. I. Ketcheson, *Optimized Runge–Kutta methods with automatic step size control
  for compressible computational fluid dynamics*, Commun. Appl. Math. Comput. 4 (2022) 1191–1228 (arXiv:2104.06836) and
  the authors' repository (Zenodo 10.5281/zenodo.4671927): the column the paper heads $\beta_i$ holds the Butcher
  weights $b_i$, a misprint; $\beta$ from the repository. `rdpk-32-3s`, `rdpk-43-3s`, `rdpk-54-3s`, their non-FSAL
  RK3(2)5, RK4(3)9, RK5(4)10[3S*+] pairs.
- M. H. Carpenter, C. A. Kennedy, *Fourth-order 2N-storage Runge–Kutta schemes*, NASA TM-109112, 1994. `lsrk-54`.

### The schemes ported from FOODIE (issue #10)

Each coefficient set comes from `notes/foodie-port-check.py`, which reads FOODIE's sources and checks or refines them
in 60 digits ([Porting from FOODIE](/cookbook/foodie)).

- V. Allampalli, R. Hixon, M. Nallasamy, S. D. Sawyer, *High-accuracy large-step explicit Runge–Kutta (HALE-RK) schemes
  for computational aeroacoustics*, J. Comput. Phys. 228 (2009) 3837–3850,
  [doi:10.1016/j.jcp.2009.02.015](https://doi.org/10.1016/j.jcp.2009.02.015). `lsrk-64` and `lsrk-74`, the 2N schemes
  of 6 and 7 stages, the published 12 digits refined by FOODIE to meet the order conditions exactly.
- J. Niegemann, R. Diehl, K. Busch, *Efficient low-storage Runge–Kutta schemes with optimized stability regions*,
  J. Comput. Phys. 231 (2012) 364–372, [doi:10.1016/j.jcp.2011.09.003](https://doi.org/10.1016/j.jcp.2011.09.003).
  `lsrk-124`, `lsrk-134` and `lsrk-144`, the 2N schemes of 12, 13 and 14 stages; their double-precision digits refined to meet the order conditions to 60 digits,
  each coefficient moved by less than 1e-16.
- J. R. Cash, A. H. Karp, *A variable order Runge–Kutta method for initial value problems with rapidly varying
  right-hand sides*, ACM Trans. Math. Softw. 16 (1990) 201–222,
  [doi:10.1145/79505.79507](https://doi.org/10.1145/79505.79507). `cash-karp-54`, the embedded pair 5(4).
- J. R. Dormand, P. J. Prince, *A family of embedded Runge–Kutta formulae*, J. Comput. Appl. Math. 6 (1980) 19–26,
  [doi:10.1016/0771-050X(80)90013-3](https://doi.org/10.1016/0771-050X(80)90013-3). `dopri-54`, the embedded pair 5(4), advancing
  with the fifth-order row (FOODIE names it order 4).
- M. Calvo, J. I. Montijano, L. Rández, *A new embedded pair of Runge–Kutta formulas of orders 5 and 6*, Comput. Math.
  Appl. 20 (1990) 15–24, [doi:10.1016/0898-1221(90)90064-Q](https://doi.org/10.1016/0898-1221(90)90064-Q).
  `calvo-65`, the embedded pair 6(5), its published rationals (their order conditions hold to 1.1e-15).
- T. Feagin, *A tenth-order Runge–Kutta method with error estimate*, Proc. IAENG Conf. on Scientific Computing, 2007.
  `feagin-108`, the embedded pair 10(8), to FOODIE's 21 digits.
- The linear-SSP family, `lssp-<s>` and `lssp-<s>-1`, follows Gottlieb, Shu and Tadmor (2001), above: FOODIE's
  recurrences for the weights, computed in the working real.
- Y. Hadjimichael, D. I. Ketcheson, L. Lóczi, A. Németh, *Strong stability preserving explicit linear multistep
  methods with variable step size*, SIAM J. Numer. Anal. 54 (2016) 2799–2832,
  [doi:10.1137/15M101717X](https://doi.org/10.1137/15M101717X). The variable-step LMM-SSP schemes `lmm-ssp-vss-22`,
  `lmm-ssp-vss-32`, `lmm-ssp-vss-33`, `lmm-ssp-vss-43`, `lmm-ssp-vss-53`, and at a constant step `lmm-ssp-32`,
  `lmm-ssp-43`, `lmm-ssp-53` (#10, phase 3).
- C. Bresten, S. Gottlieb, Z. Grant, D. Higgs, D. I. Ketcheson, A. Németh, *Explicit strong stability preserving
  multistep Runge–Kutta methods*, Math. Comp. 86 (2017) 747–769, [doi:10.1090/mcom/3115](https://doi.org/10.1090/mcom/3115).
  The multistep–multistage SSP schemes `msrk-ssp-223`, `msrk-ssp-323`, `msrk-ssp-458` (#10, phase 3).

### The tableaux of issue #11

Each tableau is typed from its paper into `notes/methods/<name>.json` (the file records where the digits were read) and
checked by `notes/methods-check.py` against every order condition in 100-digit arithmetic
([Schemes](/reference/schemes#the-tableaux-of-issue-11)).

- C. Runge, *Über die numerische Auflösung von Differentialgleichungen*, Math. Ann. 46 (1895) 167–178. `runge-2`, the
  explicit midpoint rule.
- K. Heun, *Neue Methoden zur approximativen Integration der Differentialgleichungen einer unabhängigen
  Veränderlichen*, Z. Math. Phys. 45 (1900) 23–38. `heun-2`, and `heun-euler-21`, Heun's step with the forward Euler
  step embedded.
- A. Ralston, *Runge–Kutta methods with minimum error bounds*, Math. Comp. 16 (1962) 431–437, section 5. `ralston-4`.
- E. B. Shanks, *Solutions of differential equations by evaluations of functions*, Math. Comp. 20 (1966) 21–38;
  also NASA TN D-2920 (1965). `shanks-4` (formula 4-4), `shanks-7` (7-9), `shanks-7b` (8-10, at order 7),
  `shanks-8` (8-12).
- J. C. Butcher, *On Runge–Kutta processes of high order*, J. Austral. Math. Soc. 4 (1964) 179–194. `butcher-6`.
- S. J. Ruuth, *Global optimization of explicit strong-stability-preserving Runge–Kutta methods*, Math. Comp. 75 (2006)
  183–207, Table 2. `ssp-53`, the globally optimal SSP(5,3); and Table 1, $s = 6$, p. 196: `ssp-63`, SSP(6,3)
  (#14).
- G.-S. Jiang, C.-W. Shu, *Efficient implementation of weighted ENO schemes*, J. Comput. Phys. 126 (1996) 202–228,
  eq. (1.4). `jiang-shu-4`.
- G. J. Cooper, J. H. Verner, *Some explicit Runge–Kutta methods of high order*, SIAM J. Numer. Anal. 9 (1972)
  389–405. `cooper-verner-8`.
- H. Tanaka, S. Muramatsu, S. Yamashita, *On the optimization of some nine-stage seventh-order Runge–Kutta method*
  (in Japanese), Trans. IPSJ 33 (1992) 1512–1526. `tmy-7s`.
- M. Stepanov, *On Runge–Kutta methods of order 10*, Electron. Trans. Numer. Anal. 63 (2025) 609–626. `stepanov-10`.
- D. K. Zhang, *Discovering new Runge–Kutta methods using unstructured numerical search*, arXiv:1911.00318 (2019).
  `zhang-10`.
- P. Bogacki, L. F. Shampine, *A 3(2) pair of Runge–Kutta formulas*, Appl. Math. Lett. 2 (1989) 321–325. `bs-32`.
- E. Fehlberg, *Low-order classical Runge–Kutta formulas with stepsize control and their application to some heat
  transfer problems*, NASA TR R-315 (1969). `fehlberg-45`.
- Ch. Tsitouras, *Runge–Kutta pairs of order 5(4) satisfying only the first column simplifying assumption*, Comput.
  Math. Appl. 62 (2011) 770–775. `tsitouras-54`.
- M. Stepanov, *Embedded (4, 5) pairs of explicit 7-stage Runge–Kutta methods with FSAL property*, Calcolo 59 (2022)
  41. `stepanov-54`.
- S. N. Papakostas, G. Papageorgiou, *A family of fifth-order Runge–Kutta pairs*, Math. Comp. 65 (1996) 1165–1181.
  `pp-54a`, `pp-54b`.
- P. J. Prince, J. R. Dormand, *High order embedded Runge–Kutta formulae*, J. Comput. Appl. Math. 7 (1981) 67–75.
  `dopri-65` (RK6(5)8M), `dopri-87` (RK8(7)13M).
- Ch. Tsitouras, S. N. Papakostas, *Cheap error estimation for Runge–Kutta methods*, SIAM J. Sci. Comput. 20 (1999)
  2067–2088. `tsit-pap-64`, `tsit-pap-75`, `tsit-pap-86`.
- J. H. Verner, *Explicit Runge–Kutta methods with estimates of the local truncation error*, SIAM J. Numer. Anal. 15
  (1978) 772–790. `verner-65a`, `verner-78a`, `verner-89`.
- J. H. Verner, *Numerically optimal Runge–Kutta pairs with interpolants*, Numer. Algorithms 53 (2010) 383–396.
  `verner-65r`, `verner-76e`, `verner-76r`, `verner-87e`, `verner-87r`, `verner-98e`, `verner-98r`.
- E. Fehlberg, *Classical fifth-, sixth-, seventh-, and eighth-order Runge–Kutta formulas with stepsize control*,
  NASA TR R-287 (1968). `fehlberg-78`, `fehlberg-89`.
- P. W. Sharp, J. H. Smart, *Explicit Runge–Kutta pairs with one more derivative evaluation than the minimum*, SIAM
  J. Sci. Comput. 14 (1993) 338–348. `sharp-smart-76`.
- W. H. Enright, *The relative efficiency of alternative defect control schemes for high-order continuous Runge–Kutta
  formulas*, SIAM J. Numer. Anal. 30 (1993) 1419–1445. `enright-ver-87`.
- Ch. Tsitouras, *Optimized explicit Runge–Kutta pair of orders 9(8)*, Appl. Numer. Math. 38 (2001) 123–134.
  `tsitouras-98`.
- P. W. Sharp, *High order explicit Runge–Kutta pairs for ephemerides of the Solar System and the Moon*, J. Appl.
  Math. Decis. Sci. 4 (2000) 183–192. `sharp-98`.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer, 1993; the
  DOP853 code. `dopri-853`, the Dormand–Prince 8(5,3) pair with two estimates.
- P. Bogacki, L. F. Shampine, *An efficient Runge–Kutta (4,5) pair*, Comput. Math. Appl. 32 (1996) 15–28. `bs-54`, its
  coefficients as the paper points to them (RKSUITE's CONST).
- J. F. B. M. Kraaijevanger, *Contractivity of Runge–Kutta methods*, BIT 31 (1991) 482–528. SSP(4,3), `ssp-43`.
- S. Conde, I. Fekete, J. N. Shadid, *Embedded error estimation and adaptive step-size control for optimal explicit
  strong stability preserving Runge–Kutta methods*, arXiv:1806.08693 (2018), section 2.2. The embedded weights of
  `ssp-43`.

### The classical tableaux and pairs of issue #14

Typed and checked as those of #11 ([Schemes](/reference/schemes#the-tableaux-of-issue-14)); each JSON records the
copy read.

- K. Heun (1900), above, formula VI), p. 30. `heun-3`.
- A. Ralston (1962), above, eqs. (3.1) and (3.5), p. 432 ($\alpha_2 = 2/3$). `ralston-2`.
- R. Wang, R. J. Spiteri, *Linear instability of the fifth-order WENO method*, SIAM J. Numer. Anal. 45 (2007)
  1871–1901, section 4.1, items (5)–(8) (the author's copy). `wang-spiteri-21`, `wang-spiteri-32`,
  `wang-spiteri-33`, `wang-spiteri-53`: their NSSP(2,1), (3,2), (3,3) and (5,3), designed for the linear stability of
  WENO5, not SSP.
- R. H. Merson, *An operational method for the study of integration processes*, Proc. Symp. Data Processing, Weapons
  Research Establishment, Salisbury (1957) 110–125; read in the Encyclopedia of Mathematics, *Kutta–Merson method*,
  eq. (2) (the proceedings are not online). `merson-43`.
- J. A. Zonneveld, *Automatic numerical integration*, Math. Centre Tracts 8, Mathematisch Centrum, Amsterdam (1964),
  chapter 5, p. 50 ($r = 4$). `zonneveld-43`; its embedded weights are $y^* - \mathrm{th}^4\mathrm{dy}$, the
  fourth-order solution less the tract's estimate of the $h^4$ term (pp. 13–14).
- E. Fehlberg, *Low-order classical Runge–Kutta formulas with stepsize control and their application to some heat
  transfer problems*, NASA TR R-315 (1969), Table VII (RK3(4), formula 1). `fehlberg-34`, advanced at order 3 as the
  report does (first-same-as-last on that solution).
- D. J. Higham, G. Hall, *Embedded Runge–Kutta formulae with stable equilibrium states*, J. Comput. Appl. Math. 29
  (1990) 25–33, Tables 1 and 3 (the author's copy). `higham-hall-54` (RK5(4)7FEq1) and `higham-hall-54s` (RK5(4)7FEq3,
  stable over the wider range of the dominant eigenvalue's argument).

Not in, for want of a source to read: the 3(2) pair of Sharp & Smart (SIAM J. Sci. Comput. 14 (1993) 338–348, behind
the publisher's wall), Söderlind's 4(3) pair (no publication prints it) and a six-stage fifth-order scheme of Butcher
(his 1964 paper has none; two different tableaux circulate under his name, uncited).

### Downwind-biased SSP schemes (issue #16)

- S. J. Ruuth, R. J. Spiteri, *High-order strong-stability-preserving Runge–Kutta methods with downwind-biased spatial
  discretizations*, SIAM J. Numer. Anal. 42 (2004) 974–996, Tables 1–3 (the owner's copy), 15 decimals as printed.
  `ssp-downwind-75`, `ssp-downwind-85`, `ssp-downwind-95`: their SSP(7,5), SSP(8,5) and SSP(9,5), whose stages with
  $b_k < 0$ evaluate the downwind residual $\tilde F$ (Eq. (2.3)); the theorems that rule out a gain below order 5
  (Thms. 3.1, 3.4–3.6, 3.9). The design and its checks: `notes/downwind.md`, `notes/downwind-check.py`.
- S. J. Ruuth, R. J. Spiteri, *Two barriers on strong-stability-preserving time discretization methods*, J. Sci.
  Comput. 17 (2002) 211–220: no explicit SSP Runge–Kutta scheme of order 5 with nonnegative coefficients (Thm. 4.1).

### Extrapolation and deferred correction (issue #18)

- D. I. Ketcheson, U. bin Waheed, *A comparison of high-order explicit Runge–Kutta, extrapolation, and deferred
  correction methods in serial and parallel*, Commun. Appl. Math. Comput. Sci. 9 (2014) 175–200,
  [doi:10.2140/camcos.2014.9.175](https://doi.org/10.2140/camcos.2014.9.175). Extrapolation and deferred correction
  written as explicit Runge–Kutta methods, the view in which `euler-ex-*`, `midpoint-ex-*` and `idc-*` are tableaux.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer, 1993, II.9.
  Euler extrapolation on the harmonic sequence, `euler-ex-3`, `euler-ex-4`, `euler-ex-5`, `euler-ex-6`, the
  extrapolant of the first $p - 1$ chains the embedded estimate.
- W. B. Gragg, *On extrapolation algorithms for ordinary initial value problems*, SIAM J. Numer. Anal. 2 (1965)
  384–403, [doi:10.1137/0702030](https://doi.org/10.1137/0702030). The explicit midpoint rule's error expansion in
  even powers: `midpoint-ex-4`, `midpoint-ex-6`, `midpoint-ex-8` (the sequence 2, 4, 6, 8, no smoothing step).
- A. Christlieb, B. Ong, J.-M. Qiu, *Integral deferred correction methods constructed with high order Runge–Kutta
  integrators*, Math. Comp. 79 (2010) 761–783,
  [doi:10.1090/S0025-5718-09-02276-5](https://doi.org/10.1090/S0025-5718-09-02276-5); A. Dutt, L. Greengard,
  V. Rokhlin, *Spectral deferred correction methods for ordinary differential equations*, BIT 40 (2000) 241–266,
  [doi:10.1023/A:1022338906936](https://doi.org/10.1023/A:1022338906936). `idc-3`, `idc-4`: a forward-Euler prediction
  on $p - 1$ equispaced substeps and $p - 1$ Euler corrections of the error equation. The tableaux, built in exact
  rationals: `notes/extrapolation-check.py`, `notes/extrapolation.md`.

### Linear multistep schemes

- F. Bashforth, J. C. Adams, *An Attempt to Test the Theories of Capillary Action*, Cambridge University Press (1883).
  The Adams–Bashforth formulas, `ab-<k>`.
- F. R. Moulton, *New Methods in Exterior Ballistics*, University of Chicago Press (1926). The Adams–Moulton formulas,
  `am-<k>`, and their use as the corrector of a predictor, `abm-<k>`.
- C. F. Curtiss, J. O. Hirschfelder, *Integration of stiff equations*, Proc. Natl. Acad. Sci. USA 38 (1952) 235–243.
  The backward differentiation formulas, `bdf-<k>`.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer (1993), III.1:
  the Adams and BDF families as SELAH writes them. SELAH's weights are solved in rational arithmetic from the
  exactness conditions, not copied ([Schemes](/reference/schemes#linear-multistep-schemes)).
- E. J. Nyström, *Über die numerische Integration von Differentialgleichungen*, Acta Soc. Sci. Fennicae 50 (1925)
  1–55; W. E. Milne, *Numerical integration of ordinary differential equations*, Amer. Math. Monthly 33 (1926)
  455–460. The explicit Nyström and the implicit Milne–Simpson schemes (#14), `nystrom-<k>` and `milne-simpson-<k>`,
  as Hairer, Nørsett & Wanner I, III.1, eqs. (1.13)–(1.14) write them; the weights solved from the exactness
  conditions (`notes/multistep-check.py`) ([Schemes](/reference/schemes#nystrom-and-milne-simpson)).

### Dense output and events (issue #11)

- J. R. Dormand, P. J. Prince, *Runge–Kutta triples*, Comput. Math. Appl. 12 (1986) 1007–1017. The continuous
  extension of `dopri-54`, as Hairer's DOPRI5 code forms it.
- M. Dowell, P. Jarratt, *A modified regula falsi method for computing the root of an equation*, BIT 11 (1971)
  168–174. The Illinois iteration of `event_locator`.
- L. F. Shampine, I. Gladwell, R. W. Brankin, *Reliable solution of special event location problems for ODEs*, ACM
  Trans. Math. Softw. 17 (1991) 11–25. Locating events on the step's interpolant.

### The Nordsieck form (issue #11)

- A. Nordsieck, *On numerical integration of ordinary differential equations*, Math. Comp. 16 (1962) 22–49. The
  array of scaled derivatives `nordsieck_stepper` keeps.
- C. W. Gear, *Numerical Initial Value Problems in Ordinary Differential Equations*, Prentice-Hall (1971). The
  Pascal predictor and the corrector vector $l$.
- G. D. Byrne, A. C. Hindmarsh, *A polyalgorithm for the numerical solution of ordinary differential equations*, ACM
  Trans. Math. Softw. 1 (1975) 71–96. Fixed coefficients per order, the rescaling at a step change.
- A. C. Hindmarsh, *Detecting stability barriers in BDF solvers*, in J. R. Cash, I. Gladwell (eds.), Computational
  Ordinary Differential Equations, Oxford University Press (1992) 87–96. The principle of the BDF stability-limit
  detection (SELAH's is a simplification of it).

### Second-order systems (issue #11)

- E. J. Nyström, *Über die numerische Integration von Differentialgleichungen*, Acta Soc. Sci. Fennicae 50(13)
  (1925) 1–55. `rkn-4`, as E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed.,
  Springer (1993), II.14, give it with the order conditions of the Nyström trees.
- J. R. Dormand, M. E. A. El-Mikkawy, P. J. Prince, *Families of Runge–Kutta–Nyström formulae*, IMA J. Numer. Anal.
  7 (1987) 235–250. `rkn-64` (RKN6(4)6FM).
- J. R. Dormand, M. E. A. El-Mikkawy, P. J. Prince, *High-order embedded Runge–Kutta–Nyström formulae*, IMA J. Numer.
  Anal. 7 (1987) 423–430. `rkn-1210` (RKN12(10)17M); its 30 digits as Brankin, Gladwell, Dormand, Prince and Lu,
  ACM TOMS Algorithm 670 (1989), give them.

- C. Störmer, *Sur les trajectoires des corpuscules électrisés dans l'espace*, Arch. Sci. Phys. Nat. Genève 24
  (1907). The explicit two-step scheme of the second difference; P. H. Cowell, A. C. D. Crommelin, *Investigation
  of the motion of Halley's comet from 1759 to 1910*, Greenwich Observations (1910), and B. V. Numerov (1924), the
  implicit ones: `stormer-<k>` and `cowell-<k>`. SELAH's weights are derived, not copied: `notes/stormer-check.py`.

### Stiff and implicit solvers (issue #11)

- H. H. Robertson, *The solution of a set of reaction rate equations*, in J. Walsh (ed.), Numerical Analysis: an
  Introduction, Academic Press (1966) 178–182. The stiff kinetics of the [Stiff terms](/cookbook/stiff) recipe.
- E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd ed., Springer (1996). Robertson's
  reference solution; Newton's method in the implicit stage (IV.8).
- A. Prothero, A. Robinson, *On the stability and accuracy of one-step methods for solving stiff systems of
  ordinary differential equations*, Math. Comp. 28 (1974) 145–162. The test problem of `selah_test_newton`'s
  diagonal form.
- D. G. Anderson, *Iterative procedures for nonlinear integral equations*, J. ACM 12 (1965) 547–560. The
  acceleration of `anderson_mixing`.
- H. F. Walker, P. Ni, *Anderson acceleration for fixed-point iterations*, SIAM J. Numer. Anal. 49 (2011)
  1715–1735. Its form (Algorithm AA) and its equivalence to GMRES on a linear problem.
- Y. Saad, M. H. Schultz, *GMRES: a generalized minimal residual algorithm for solving nonsymmetric linear
  systems*, SIAM J. Sci. Stat. Comput. 7 (1986) 856–869. The Krylov solver of `newton_krylov`.
- D. A. Knoll, D. E. Keyes, *Jacobian-free Newton–Krylov methods: a survey of approaches and applications*, J.
  Comput. Phys. 193 (2004) 357–397. The difference-quotient product and its step.

### Diagonally implicit Runge–Kutta schemes (issue #13)

Each tableau is in `notes/methods/dirk/<name>.json` with where it was read, checked by `notes/dirk-imex-check.py`.

- R. Alexander, *Diagonally implicit Runge–Kutta methods for stiff O.D.E.'s*, SIAM J. Numer. Anal. 14 (1977)
  1006–1021. `alexander-2` and `alexander-3`.
- C. A. Kennedy, M. H. Carpenter, *Diagonally implicit Runge–Kutta methods for ordinary differential equations. A
  review*, NASA/TM-2016-219173 (2016). `alexander-2` as read (§4.1.2), `trapezoid`, the theory of the family.
- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer (1993), p. 207.
  `crouzeix-3`, the two-stage third-order SDIRK with the best damping.
- E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd ed., Springer (1996), IV.3. `backward-euler`
  and `gauss-1` (the implicit midpoint rule) as Runge–Kutta methods.
- L. Euler, *Institutionum calculi integralis*, vol. 1 (1768). The Euler step, here `backward-euler` (as for `euler`).
- E. Hairer, G. Wanner (1996), above, Table IV.6.5: `hw-sdirk-43`, the five-stage L-stable SDIRK of order 4 with its
  embedded third-order weights.
- C. A. Kennedy, M. H. Carpenter (2016), above: `kc-sdirk-3` (SDIRK3M, §6.1.3), `kc-sdirk-43` (SDIRK4M, §7.1.3, with
  $a_{42}$'s sign corrected: [Schemes](/reference/schemes#the-misprint-of-sdirk4m)), `kc-sdirk-5` (SDIRK5()5L[1],
  Table 24).
- D. I. Ketcheson, B. Seibold, D. Shirokoff, D. Zhou, *DIRK schemes with high weak stage order*, in Spectral and High
  Order Methods for PDEs (ICOSAHOM 2018), LNCSE (2020); arXiv:1811.01285, §3, read from the LaTeX. `wso-432`, `wso-433`
  (both published to 10 digits and polished), `wso-643`.
- A. Biswas, D. I. Ketcheson, B. Seibold, D. Shirokoff, *Design of DIRK schemes with high weak stage order*, Commun.
  Appl. Math. Comput. Sci. (2023); arXiv:2204.11264, App. A, Table 3, read from the LaTeX. `wso-744`, `wso-1254`,
  `wso-1255`.
- C. A. Kennedy, M. H. Carpenter, *Additive Runge–Kutta schemes for convection–diffusion–reaction equations*,
  NASA/TM-2001-211038 (2001), App. D; Appl. Numer. Math. 44 (2003) 139–181. The ESDIRKs of its three pairs,
  `kc-esdirk-3`, `kc-esdirk-4`, `kc-esdirk-5`.
- R. E. Bank, W. M. Coughran, W. Fichtner, E. H. Grosse, D. J. Rose, R. K. Smith, *Transient simulation of silicon
  devices and circuits*, IEEE Trans. Computer-Aided Design 4 (1985) 436–451, eqs. (31)–(33); M. E. Hosea,
  L. F. Shampine, *Analysis and implementation of TR-BDF2*, Appl. Numer. Math. 20 (1996) 21–37, section 2 (its
  Butcher array and third-order estimate). `tr-bdf2` (#14).
- S. P. Nørsett, *Semi explicit Runge–Kutta methods*, report 6/74, University of Trondheim (1974); M. Crouzeix,
  *Sur l'approximation des équations différentielles opérationnelles linéaires par des méthodes de Runge–Kutta*,
  thesis, Université Paris VI (1975). Neither is online: read in Kennedy & Carpenter (2016), eq. (50).
  `norsett-sdirk-34` (#14).
- D. I. Ketcheson, C. B. Macdonald, S. Gottlieb, *Optimal implicit strong stability preserving Runge–Kutta methods*,
  Appl. Numer. Math. 59 (2009) 373–392, eqs. (17) and (18) (the authors' postprint). The implicit SSP families
  (#14), `sspirk-22`, `sspirk-32`, `sspirk-42`, `sspirk-52`, `sspirk-62`, `sspirk-72`, `sspirk-82`, `sspirk-92`,
  `sspirk-102`, `sspirk-112`, `sspirk-122`, `sspirk-132`, `sspirk-142`, `sspirk-152`, `sspirk-162` and `sspirk-23`,
  `sspirk-33`, `sspirk-43`, `sspirk-53`, `sspirk-63`, `sspirk-73`, `sspirk-83`, `sspirk-93`, `sspirk-103`,
  `sspirk-113`, `sspirk-123`, `sspirk-133`, `sspirk-143`, `sspirk-153`, `sspirk-163`.

### Fully implicit Runge–Kutta schemes (issue #17)

- J. C. Butcher, *Implicit Runge–Kutta processes*, Math. Comp. 18 (1964) 50–64. The Gauss methods, `gauss-2`,
  `gauss-3` and `gauss-4` (the last built from its nodes by collocation, #19).
- B. L. Ehle, *On Padé approximations to the exponential function and A-stable methods for the numerical solution of
  initial value problems*, Research Report CSRR 2010, University of Waterloo (1969). The Radau IIA methods,
  `radau-iia-2`, `radau-iia-3` and `radau-iia-4` (the last built from its nodes by collocation, #19).
- F. H. Chipman, *A-stable Runge–Kutta processes*, BIT 11 (1971) 384–388. The Lobatto IIIC methods, `lobatto-iiic-2`,
  `lobatto-iiic-3` and `lobatto-iiic-4` (the last built from its nodes, $a_{i1} = b_1$ and $C(s-1)$, #19).
- E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd ed., Springer (1996), IV.5: every tableau
  of the six as typed in `notes/methods/firk/`, in closed form; IV.12, their algebraic stability; IV.8, the
  transformed simplified Newton iteration of SELAH's solve.
- J. C. Butcher, *On the implementation of implicit Runge–Kutta methods*, BIT 16 (1976) 237–240. The transformation
  $T^{-1}A^{-1}T$ that splits the coupled stages into one real and one complex block (`firk_transformation`,
  `newton_firk_update`).

### IMEX (additive) Runge–Kutta pairs (issue #13)

Each pair is in `notes/methods/imex/<name>.json` with where it was read, checked by `notes/dirk-imex-check.py` on the
two-coloured trees.

- U. M. Ascher, S. J. Ruuth, R. J. Spiteri, *Implicit-explicit Runge–Kutta methods for time-dependent partial
  differential equations*, Appl. Numer. Math. 25 (1997) 151–167, §2 (read from the authors' preprint, the page
  images). `ars-111`, `ars-121`, `ars-122`, `ars-222`, `ars-232`, `ars-233`, `ars-343`, `ars-443`.
- C. A. Kennedy, M. H. Carpenter, *Additive Runge–Kutta schemes for convection–diffusion–reaction equations*,
  NASA/TM-2001-211038 (2001), App. D; Appl. Numer. Math. 44 (2003) 139–181 (read from the TM's page images).
  `kc-ark-3` (ARK3(2)4L[2]SA), `kc-ark-4` (ARK4(3)6L[2]SA), `kc-ark-5` (ARK5(4)8L[2]SA); Kaps' problem (§7.1), the Van
  der Pol oscillator (§7.2) and the error forms of Table 15.
- L. Pareschi, G. Russo, *Implicit–explicit Runge–Kutta schemes and applications to hyperbolic systems with
  relaxation*, J. Sci. Comput. 25 (2005) 129–155; arXiv:1009.2757, §3 (Tables 1–6). `pr-ssp2-222`, `pr-ssp2-322`,
  `pr-ssp2-332`, `pr-ssp3-332`, `pr-ssp3-433` (polished from its 13 digits).
- C. A. Kennedy, M. H. Carpenter, *Higher-order additive Runge–Kutta schemes for ordinary differential equations*,
  Appl. Numer. Math. 136 (2019) 183–205, [doi:10.1016/j.apnum.2018.10.007](https://doi.org/10.1016/j.apnum.2018.10.007),
  App. A, Table 8. `kc-ark-437` (ARK4(3)7L[2]SA1), `kc-ark-548` (ARK5(4)8L[2]SA2), and their ESDIRKs alone,
  `kc-esdirk-437`, `kc-esdirk-548`.
- D. Cavaglieri, T. Bewley, *Low-storage implicit/explicit Runge–Kutta schemes for the simulation of stiff
  high-dimensional ODE systems*, J. Comput. Phys. 286 (2015) 172–193; read from D. Cavaglieri, PhD dissertation, UC San
  Diego (2016), ch. 2 (the paper's text), cross-checked with A. Guesmi, S. Grotteschi, J. Stiller, arXiv:2112.04167,
  App. A. `cb-2`, `cb-3a`, `cb-3b`, `cb-3c`, `cb-3d`, `cb-3e`, `cb-3f`, `cb-4`, the low-storage form
  `FORM_IMEX_LOW_STORAGE`; and `cn-rkw3`, H. Le and P. Moin's CN/RKW3 (J. Comput. Phys. 92 (1991) 369–379) as they reprint it.

### IMEX linear multistep schemes (issue #14)

- U. M. Ascher, S. J. Ruuth, B. T. R. Wetton, *Implicit-explicit methods for time-dependent partial differential
  equations*, SIAM J. Numer. Anal. 32 (1995) 797–823. `sbdf-1`, `sbdf-2`, `sbdf-3`, `sbdf-4`, `cnab`, `mcnab`, `cnlf`
  ([Schemes](/reference/schemes)).

## Commutator-free Magnus integrators (issue #6)

The coefficient sets come from the papers, checked in 80 digits word by word against Dyson's series by
`notes/magnus-check.py` (`notes/methods/magnus/`, a JSON file per scheme with its parameters and provenance).

- S. Blanes, P. C. Moan, *Fourth- and sixth-order commutator-free Magnus integrators for linear and non-linear
  dynamical systems*, Appl. Numer. Math. 56 (2006) 1519–1537,
  [doi:10.1016/j.apnum.2005.11.004](https://doi.org/10.1016/j.apnum.2005.11.004). `cf4-2`, and `cf6-5b` (their
  $\psi_5^{[6]}$, as Alvermann and Fehske tabulate it).
- M. Thalhammer, *A fourth-order commutator-free exponential integrator for nonautonomous differential equations*,
  SIAM J. Numer. Anal. 44 (2006) 851–864, [doi:10.1137/05063042](https://doi.org/10.1137/05063042). `cf4-2` and its
  convergence on evolution equations.
- A. Alvermann, H. Fehske, *High-order commutator-free exponential time-propagation of driven quantum systems*, J.
  Comput. Phys. 230 (2011) 5930–5956, [doi:10.1016/j.jcp.2011.04.006](https://doi.org/10.1016/j.jcp.2011.04.006).
  The Legendre form of the order conditions, `cf4-3opt`, `cf6-5`, `cf6-5opt` and `cf8-11` (the digits from the
  authors' source, arXiv:1102.5071; the printed $f_{2,2}$ of CF6:5b is wrong from its 15th decimal, `notes/magnus.md`).
- S. Blanes, F. Casas, M. Thalhammer, *High-order commutator-free quasi-Magnus exponential integrators for
  non-autonomous linear evolution equations*, Comput. Phys. Commun. 220 (2017) 243–262,
  [doi:10.1016/j.cpc.2017.07.016](https://doi.org/10.1016/j.cpc.2017.07.016). `cf4-4`, whose exponentials all advance
  forward in time (their exact coefficients).
- C. Moler, C. Van Loan, *Nineteen dubious ways to compute the exponential of a matrix, twenty-five years later*,
  SIAM Rev. 45 (2003) 3–49, [doi:10.1137/S00361445024180](https://doi.org/10.1137/S00361445024180); N. J. Higham,
  *The scaling and squaring method for the matrix exponential revisited*, SIAM J. Matrix Anal. Appl. 26 (2005)
  1179–1193, [doi:10.1137/04061101X](https://doi.org/10.1137/04061101X). The dense action's exponential: the diagonal
  Padé approximant with scaling and squaring; Higham's backward-error thresholds $\theta_m$ of the degrees 3, 5, 7, 9
  (#12), recomputed in both precisions by `notes/magnus-expm-theta.py`.
- Y. Saad, *Analysis of some Krylov subspace approximations to the matrix exponential operator*, SIAM J. Numer. Anal.
  29 (1992) 209–228, [doi:10.1137/0729014](https://doi.org/10.1137/0729014). The Krylov action and its a-posteriori
  error estimate.

## Leapfrog and its filter

- E. Hairer, S. P. Nørsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer (1993), III.1.
  `leapfrog`, the explicit two-step midpoint rule.
- A. J. Robert, *The integration of a low order spectral form of the primitive meteorological equations*, J. Meteor.
  Soc. Japan 44 (1966) 237–245, [doi:10.2151/jmsj1965.44.5_237](https://doi.org/10.2151/jmsj1965.44.5_237). The filter.
- R. Asselin, *Frequency filter for time integrations*, Mon. Wea. Rev. 100 (1972) 487–490,
  [doi:10.1175/1520-0493(1972)100<0487:FFFTI>2.3.CO;2](https://doi.org/10.1175/1520-0493(1972)100%3C0487:FFFTI%3E2.3.CO;2).
  Its analysis: the Robert–Asselin filter, `leapfrog-raw` with $\alpha = 1$.
- P. D. Williams, *A proposed modification to the Robert–Asselin time filter*, Mon. Wea. Rev. 137 (2009) 2538–2546,
  [doi:10.1175/2009MWR2724.1](https://doi.org/10.1175/2009MWR2724.1). The RAW filter as `leapfrog-raw` runs it, its
  amplification factor, orders and the defaults $\nu = 0.2$, $\alpha = 0.53$.
- P. D. Williams, *The RAW filter: an improvement to the Robert–Asselin filter in semi-implicit integrations*, Mon.
  Wea. Rev. 139 (2011) 1996–2007, [doi:10.1175/2010MWR3601.1](https://doi.org/10.1175/2010MWR3601.1).
- J. Amezcua, E. Kalnay, P. D. Williams, *The effects of the RAW filter on the climatology and forecast skill of the
  SPEEDY model*, Mon. Wea. Rev. 139 (2011) 608–619, [doi:10.1175/2010MWR3530.1](https://doi.org/10.1175/2010MWR3530.1).

## Splitting schemes

- G. Strang, *On the construction and comparison of difference schemes*, SIAM J. Numer. Anal. 5 (1968) 506–517.
  `strang`.
- H. F. Trotter, *On the product of semi-groups of operators*, Proc. Amer. Math. Soc. 10 (1959) 545–551,
  [doi:10.1090/S0002-9939-1959-0108732-6](https://doi.org/10.1090/S0002-9939-1959-0108732-6). The Lie–Trotter product,
  `lie`.
- H. Yoshida, *Construction of higher order symplectic integrators*, Phys. Lett. A 150 (1990) 262–268. `yoshida-4`.
- S. Blanes, P. C. Moan, *Practical symplectic partitioned Runge–Kutta and Runge–Kutta–Nyström methods*, J. Comput.
  Appl. Math. 142 (2002) 313–330, [doi:10.1016/S0377-0427(01)00492-7](https://doi.org/10.1016/S0377-0427(01)00492-7).
  `blanes-moan-s6`, `blanes-moan-s10` (ADAM's `blanes-moan4`, `blanes-moan6`); the digits equal to the paper's
  Table 2 and checked by their order conditions in `notes/integrators-adam-move.md` §1.
- E. Hairer, C. Lubich, G. Wanner, *Geometric Numerical Integration*, 2nd ed., Springer, 2006. Symplecticity and the
  long-time energy behaviour of [P3](/verification/properties/splitting-energy).

## Limiters, additive splitting and particles

- X. Zhang, C.-W. Shu, *On positivity-preserving high order discontinuous Galerkin schemes for compressible Euler
  equations on rectangular meshes*, J. Comput. Phys. 229 (2010) 8918–8934. A limiter inside SSP stages: the
  forward-Euler step each stage must make admissible (`stage_euler_fraction`).
- B. Sportisse, *An analysis of operator splitting techniques in the stiff case*, J. Comput. Phys. 161 (2000)
  140–168. Strang splitting with a stiff operator: its order reduction, the stiff operator outside.
- J. G. Verwer, B. Sportisse, *A note on operator splitting in a stiff linear case*, Report MAS-R9830, CWI,
  Amsterdam, 1998. The stiff flow outside as the more accurate ordering, and Strang's order reduction in the stiff
  limit.
- S. Blanes, F. Casas, *On the necessity of negative coefficients for operator splitting schemes of order higher than
  two*, Appl. Numer. Math. 54 (2005) 23–37. Why `additive_splitting` refuses the high-order compositions for an
  irreversible operator.
- R. H. D. Townsend, *An exact integration scheme for radiative cooling in hydrodynamical simulations*, Astrophys. J.
  Suppl. 181 (2009) 391–397. The exact cooling flow of the model problem of [A6](/verification/accuracy/additive-splitting).
- T. Quinn, R. P. Perrine, D. C. Richardson, R. Barnes, *A symplectic integrator for Hill's equations*, Astron. J. 139
  (2010) 803–807. Kick–drift–kick for sink particles.
- J. P. Boris, *Relativistic plasma simulation: optimization of a hybrid code*, Proc. Fourth Conf. Numerical
  Simulation of Plasmas, NRL, 1970, 3–67. `PUSHER_BORIS`.
- H. Qin, S. Zhang, J. Xiao, J. Liu, Y. Sun, W. M. Tang, *Why is Boris algorithm so good?*, Phys. Plasmas 20 (2013)
  084503. Volume preservation.
- J.-L. Vay, *Simulation of beams or plasmas crossing at relativistic velocity*, Phys. Plasmas 15 (2008) 056701.
  `PUSHER_VAY`, the force-free test.
- A. V. Higuera, J. R. Cary, *Structure-preserving second-order integration of relativistic charged particle
  trajectories in electromagnetic fields*, Phys. Plasmas 24 (2017) 052104. `PUSHER_HIGUERA_CARY`.
- T. Zh. Esirkepov, *Exact charge conservation scheme for Particle-in-Cell simulation with an arbitrary form-factor*,
  Comput. Phys. Commun. 135 (2001) 144–153. The charge-conserving current the stage currents rest on.

## Perfectly matched layers and exponential integrators

- J.-P. Bérenger, *A perfectly matched layer for the absorption of electromagnetic waves*, J. Comput. Phys. 114 (1994)
  185–200.
- M. Kuzuoglu, R. Mittra, *Frequency dependence of the constitutive parameters of causal perfectly matched
  anisotropic absorbers*, IEEE Microw. Guided Wave Lett. 6 (1996) 447–449. The complex-frequency-shifted PML.
- J. A. Roden, S. D. Gedney, *Convolution PML (CPML): an efficient FDTD implementation of the CFS-PML for arbitrary
  media*, Microw. Opt. Technol. Lett. 27 (2000) 334–339. The recursion whose Runge–Kutta analogue `decay=` is.
- M. Hochbruck, A. Ostermann, *Exponential integrators*, Acta Numer. 19 (2010) 209–286. The exponential stage format
  and its equilibrium conditions.

## Software

- [ADAM](https://github.com/szaghi/adam): the code SELAH was carved from, and the oracle of [C1](/verification/contracts/adam-equivalence).
- [FUNDAL](https://github.com/szaghi/FUNDAL): device memory and the portable directives.
- [GIDEON](https://github.com/szaghi/GIDEON): the space operators of the test programs and of the documentation's
  examples (a dependency of those, not of the library).
- [PENF](https://github.com/szaghi/PENF): the kinds.
- [SETH](https://github.com/szaghi/SETH): the documentation and verification tooling SELAH's follows.
