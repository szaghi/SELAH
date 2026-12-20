---
title: AMOS Oracles
icon: order-conditions
---

# AMOS Oracles

External-oracle Code Verification and 4-grid Roache Solution Verification of SELAH's multi-block stage-wise `stepper`,
low-storage forms, and two-level electromagnetic particle pushers against independent 3-D analytical and manufactured
solutions from [AMOS](https://github.com/szaghi/AMOS), with all spatial derivatives supplied by
[GIDEON](https://github.com/szaghi/GIDEON).

> [!IMPORTANT]
> **Strict dependency and operator boundary:** `AMOS` and `GIDEON` are test/dev-only dependencies (`[dev-dependencies]`
> in `fpm.toml`, excluded from library targets in `fobos`). `libselah.a` and `libselah.so` contain zero `AMOS` or
> `GIDEON` symbols (`nm libselah.a | grep -ci amos == 0`), and `scripts/check_separation.py` enforces zero hand-written
> spatial stencils in `src/tests/`.

| Case | Regime | Target Operators | Spatial / External Oracles | Page |
|---|---|---|---|---|
| **AM1** | Code Verification + 4-Grid Roache $\mathrm{GCI}_{21}$ | `stepper` (`Butcher`, `Shu-Osher 2R`, `Williamson 2N`, `Ketcheson 2R`, `Leapfrog`), `stage_time(k)` up to $p = 5$ | `amos_pic_whistler_state`, `amos_mms_mhd`, `amos_mms_ns_periodic`, `gideon_fd_curl_c10`, `gideon_fd_gradient_c6`, `gideon_fd_laplacian_c6` | [AM1 3-D PDE stages & GCI](./pde-stages) |
| **AM2** | Code Verification + Force-Free Invariance | `selah_push` (`PUSHER_BORIS`, `PUSHER_BORIS_RELATIVISTIC`, `PUSHER_VAY`, `PUSHER_HIGUERA_CARY`) | `amos_pic_whistler_particle`, `amos_pic_whistler_state`, `amos_pic_two_stream_gamma`, `amos_pic_weibel_gamma` | [AM2 EM particle pushers](./pic-pushers) |

## Reproducing the AMOS V&V Artifacts

```bash
fobis fetch                                                    # PENF, FUNDAL, GIDEON, AMOS
fobis build --mode tests-gnu -t selah_vv_amos.F90
SELAH_VV_DIR=exe/vv-data ./exe/selah_vv_amos                   # emits amos_*.csv
python3 docs/scripts/make_vv_tables.py --data exe/vv-data --tables docs/verification/_tables
python3 docs/scripts/make_vv_figures.py --data exe/vv-data --out docs/public/verification
```
