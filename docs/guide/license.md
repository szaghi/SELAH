---
title: License
---

# License

SELAH is available under your choice of license.

| License | SPDX | File |
|---|---|---|
| GNU General Public License v3 | GPL-3.0-or-later | [LICENSE.gpl3.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.gpl3.md) |
| BSD 2-Clause | BSD-2-Clause | [LICENSE.bsd-2.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.bsd-2.md) |
| BSD 3-Clause | BSD-3-Clause | [LICENSE.bsd-3.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.bsd-3.md) |
| MIT | MIT | [LICENSE.mit.md](https://github.com/szaghi/SELAH/blob/main/LICENSE.mit.md) |

The same expression, `GPL-3.0-or-later OR BSD-2-Clause OR BSD-3-Clause OR MIT`, is the `license` of `fpm.toml` and
of `CITATION.cff`.

## Dependencies

The dependencies are fetched by `fobis fetch` (or fpm) into `src/third_party/`, not shipped in this repository. Each
is offered under the same four licenses, at your choice, by its own `LICENSE.gpl3.md`, `LICENSE.bsd-2.md`,
`LICENSE.bsd-3.md` and `LICENSE.mit.md`:

| Dependency | Needed by | Copyright |
|---|---|---|
| [PENF](https://github.com/szaghi/PENF): the kinds | the library | 2016–2026 Stefano Zaghi |
| [FUNDAL](https://github.com/szaghi/FUNDAL): the memory and device layer | the library | 2024–2026 Stefano Zaghi |
| [GIDEON](https://github.com/szaghi/GIDEON): the space operators | the tests and the documentation's examples only | 2026 Stefano Zaghi |

GIDEON's `fpm.toml` states the SPDX expression `GPL-3.0-or-later OR BSD-2-Clause OR BSD-3-Clause OR MIT`; PENF's
and FUNDAL's state "Multiple licenses", and their READMEs name the GPL v3 for free software and the BSD 2-Clause,
BSD 3-Clause or MIT license for closed-source or commercial use.

## Documentation

- **Figures and animations:** SELAH's own results, drawn by the scripts in `docs/scripts/` from the output of the
  verification programs (`scripts/run_vv.sh`) and from the benchmark records in `notes/`. The papers the schemes
  and their published values come from are on the [Sources](./sources) page.
- **The identity:** the mark (Hamon in Tsuyukusa), the navbar marks, the favicons and the icons of `docs/public/`
  are SELAH's own, generated geometry drawn by the scripts of `docs/brand/source/`;
  [`docs/brand/IDENTITY.md`](https://github.com/szaghi/SELAH/blob/main/docs/brand/IDENTITY.md) lists the files and
  the rules for their use.
- **Fonts:** IBM Plex Sans (the display face and the text) and IBM Plex Mono (the code), the family's fonts
  (`docs/.vitepress/theme/fonts.css`), bundled into the site from the @fontsource packages, not shipped in this
  repository; both are released under the SIL Open Font License 1.1.

© 2026 [Stefano Zaghi](https://github.com/szaghi)
