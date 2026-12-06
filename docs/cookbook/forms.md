---
title: Coefficient forms
---

# Convert between coefficient forms

[[toc]]

A Runge–Kutta scheme has one Butcher tableau and, for some schemes, low-storage forms: the Shu–Osher form
($\alpha$, $\beta$), its two-register special case ($a$, $b$, $c$ per stage) and Williamson's 2N form ($A$, $B$ per
stage). Every form converts to the Butcher tableau, the form the order conditions and the stability polynomial are
stated in. The definitions: [Schemes](/reference/schemes#the-coefficient-forms).

## A scheme of your own

Write the scheme in the form its source gives, convert, and check it. Kraaijevanger's SSP(4,3), four stages of order 3
with $C = 2$ (the catalogue's `ssp-43`, written here by hand to show the conversion), written as $u_1 = u + \tfrac{\Delta t}{2}F(u)$,
$u_2 = u_1 + \tfrac{\Delta t}{2}F(u_1)$, $u_3 = \tfrac23 u + \tfrac13 u_2 + \tfrac{\Delta t}{6}F(u_2)$,
$u^{n+1} = u_3 + \tfrac{\Delta t}{2}F(u_3)$: each stage from $u^n$ and the previous stage only, the two-register form.

<<< @/examples/snippets/cookbook_forms-own.F90{fortran}

<<< @/examples/output/forms-own.txt{text}

- `shu_osher_from_2r` gives the Shu–Osher form, `butcher_from_shu_osher` the tableau (with `order=` as declared, and
  the SSP coefficient of the form). `butcher_from_shu_osher_2r` does both at once.
- The four conditions of order 3 hold, and $b^T A^2 c = 1/48 \ne 1/24$: order 3, not 4. $g_4 = 1/48$ in the stability
  polynomial is the same fact on a linear problem.
- $C = 2$ for four stages, $C/s = 0.5$, where `ssp-33` has $1/3$
  ([Schemes](./schemes#the-largest-strong-stability-preserving-time-step)). The forward-Euler fractions $f_k$ are all
  $1/2$.
- The stepper takes schemes of the catalogue only, by name. A scheme of your own runs through the flat kernels:
  [A step of your own](./own-step) runs this one.

## The catalogue's forms

Every scheme's forms besides the Butcher one, converted back, against `butcher(scheme)`:

<<< @/examples/snippets/cookbook_forms-catalogue.F90{fortran}

<<< @/examples/output/forms-catalogue.txt{text}

`shu_osher(scheme)`, `shu_osher_2r(scheme)` and `williamson_2n(scheme)` return a form of 0 stages when the scheme has
no such form (`-`). Every conversion gives the catalogue's tableau bitwise (0). For `ssp-54`, `ssp-104` and the `lsrk`
schemes that is by construction: `butcher` stores the conversion of their published form. For the others with a
low-storage or Shu–Osher form (`euler`, `ssp-22`, `ssp-33`, `ssp-43`, `ssp-53`, `jiang-shu-4`) the Butcher literals and their converted low-storage forms agree to the last bit.
