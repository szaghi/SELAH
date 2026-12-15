---
title: Contributing
---

# Contributing

This is a FOSS project — anyone interested in using, developing, or contributing
is welcome. The project follows a KISS (Keep It Simple and Stupid) philosophy.

## Reporting Issues

- Open a ticket on the repository **GitHub Issues** page
- Clearly describe the problem, including steps to reproduce for bugs
- Note the earliest version you know has the issue

## Pull Requests

1. Fork the repository on GitHub
2. Create a topic branch from the default branch (`main` or `master`):
   ```bash
   git checkout -b fix/my_contribution
   ```
3. Test your changes: `fobis build --mode tests-gnu && bash scripts/run_tests.sh`, and the single-precision build
   (`fobis build --mode tests-gnu-r4 && bash scripts/run_tests.sh --exe-dir exe-r4`). A test or an example that needs a
   space operator (a residual) takes it from GIDEON, never a hand-written stencil: SELAH is the source of the time
   operators, GIDEON and SETH of the space operators (issue #2); `python3 scripts/check_separation.py` checks it, and CI
   runs it
4. Check for unnecessary whitespace: `git diff --check`
5. Submit a pull request with a clear commit message

## Fortran Coding Style

- **Clarity over brevity**: `real :: gas_ideal_air` is better than `real :: gia`
- Single-character variable names only for loop counters
- Name all constants
- `implicit none` in every module and program
- Declare `intent` for all procedure arguments, ordered: pass arg → `inout` → `in` → `out` → optional
- Indent with spaces (not tabs), consistently with the surrounding code
- No trailing whitespace; blank lines must contain no spaces
- Use `>, <, ==` instead of `.gt., .lt., .eq.`
- Avoid Windows-style CRLF line endings
- **Every device kernel has an OpenMP twin**, the tests' own too: an `!$acc parallel loop` is followed by its
  `!$omp OMPLOOP`, and an `!$acc serial` region by an `!$omp target DEVICEPTR(...)` inside `#if defined DEV_OMP`
  (the host builds have no target region), with a scalar the region writes mapped `tofrom`. In every file of
  `src/tests`, `grep -c '!\$acc \(serial\|parallel\)'` equals `grep -c '!\$omp \(target\|OMPLOOP\)'` (#15 1.3).

### Recommended git whitespace settings

```ini
[color]
  ui = true
[color "diff"]
  whitespace = red reverse
[core]
  whitespace = fix,-indent-with-non-tab,trailing-space,cr-at-eol
```

## Commit style

Use [Conventional Commits](https://www.conventionalcommits.org/) so that `CHANGELOG.md` is generated automatically from the git log:

| Prefix | Purpose | Changelog section |
|--------|---------|-------------------|
| `feat:` | New feature or capability | New features |
| `fix:` | Bug fix | Bug fixes |
| `perf:` | Performance improvement | Performance |
| `refactor:` | Code restructuring | Refactoring |
| `docs:` | Documentation only | Documentation |
| `test:` | Tests | Testing |
| `build:` | Build system | Build system |
| `ci:` | CI/CD pipeline | CI/CD |
| `chore:` | Maintenance | Miscellaneous |

Append `!` for breaking changes (`feat!:`, `fix!:`). Reference issues with `#123` — they are auto-linked.

```
feat: add a parallel reader for binary files
fix(io): handle empty input files (#42)
feat!: rename the init procedure to initialize
```

---

## Creating a release

Releases are fully automated via `scripts/release.sh` and GitHub Actions. The only steps needed are:

```bash
# Install git-cliff once (or download it from https://github.com/orhun/git-cliff/releases)
cargo install git-cliff

# Then, to release:
scripts/release.sh --patch   # v1.2.3 → v1.2.4
scripts/release.sh --minor   # v1.2.3 → v1.3.0
scripts/release.sh --major   # v1.2.3 → v2.0.0
scripts/release.sh v2.1.0    # explicit version
```

`release.sh` will ask for confirmation, then:

1. Regenerate `CHANGELOG.md` from the git log via [git-cliff](https://git-cliff.org/)
2. Update `VERSION`
3. Commit with `chore(release): vX.Y.Z`
4. Create an annotated git tag
5. Push commit + tag

Pushing the tag triggers the GitHub Actions release workflow, which automatically:
- Packages a versioned tarball
- Publishes a GitHub release with the changelog section as release notes, attaching the tarball and `scripts/install.sh`

Tests, coverage and this documentation site are not part of the release workflow. On every branch push `matrix.yml` runs
`scripts/ci/matrix.sh` with gfortran, nvfortran and ifx (`check_separation.py` and `check_docs.py`, then the test suite
in double and single precision, and with gfortran also under host OpenMP with 4 threads), and `ci.yml` runs the test suite with coverage (gfortran, the fobos rule
`makecoverage-analysis`). After a green `ci.yml` run on the default branch, `docs.yml` builds and deploys this site. The
tagged commit has therefore already been tested and its documentation deployed.

## Changing what SELAH computes

- **Golden values.** A change that moves results moves the golden values ([C4](/verification/contracts/golden)). Never
  edit a golden file: write a new one and its single-precision twin (`selah_test_golden write
  src/tests/golden/selah_golden_v18.txt` from a `tests-gnu` build, `selah_golden_r4_v18.txt` from `tests-gnu-r4`: v17
  is the current one), make them the test's default, and say in the commit why the values moved.
- **Verification data.** Run `bash scripts/run_vv.sh` and commit the regenerated figures and tables
  (`docs/public/verification/`, `docs/verification/_tables/`). It redraws every other figure too: the conventions
  and the performance records (`docs/public/guide/`) and the tutorial's, from the outputs of
  `scripts/docs_examples.sh` (`docs/public/tutorial/`; run that script first). No figure is edited or drawn by hand.
- **Documentation examples.** Run `bash scripts/docs_examples.sh` and commit the regenerated snippets and outputs; the
  Docs examples workflow fails when they drift.
- **A new scheme** gets its `SCHEME_*` constant, an entry in its family's `*_SCHEMES` array, and its name in that
  module's `NAME_LEN_CHECK`. A diagonally implicit scheme or an IMEX pair has no constant: its tableau is a JSON of
  `notes/methods/dirk/` or `notes/methods/imex/`, checked by `notes/dirk-imex-check.py` and generated into
  `selah_schemes_dirk.F90` or `selah_schemes_imex.F90` (`--module`, `--module-imex`), its name an entry of
  `DIRK_SCHEMES` or `IMEX_SCHEMES`. Every list of names is declared with `character(SCHEME_NAME_LEN)` (`FORM_NAME_LEN` for
  forms), never with a length of its own: a shorter list truncates a longer name without a diagnostic.
- **A new feature** needs a verification case (a program that asserts against something independent), a line on
  [Test programs](/verification/unit-tests), and mutants in `scripts/mutation_test.py` that the suite kills
  ([C6](/verification/contracts/mutation)).

### The facts the pages state

`python3 scripts/check_docs.py` (run by CI with the other checks) compares what the pages say with what the source
computes, so a page cannot go stale silently. It fails on:
- a count written in `README.md`, `docs/index.md`, `docs/guide/index.md`, [Test programs](/verification/unit-tests) or
  [Regression](/verification/regression) ("37 test programs", "Thirty-three programs", "eight Runge–Kutta schemes",
  "six storage forms", "51 of 51 mutants") that differs from the source: the test programs of `src/tests/` (the
  `_xfail_` ones included), the elements of each family's catalogue array (`*_SCHEMES`), the `FORM_*` parameters,
  the entries of `MUTANTS` in `scripts/mutation_test.py`;
- a name exported by `use selah` that no page of the guide (and of `docs/reference/`, `docs/start/`) names, unless the
  script's `EXPORT_EXEMPT` lists it with its reason;
- a test program with no `[[test]]` entry in `fpm.toml` (the `_xfail_` programs are excluded: `fpm test` cannot
  expect a failure);
- a verification case page whose header claims a GPU while none of its programs appears in the device runs recorded
  by [C5](/verification/contracts/device).

When a change moves a fact, update the page in the same commit. A new pattern goes in the script's
`PROSE_PATTERNS` table; `python3 scripts/check_docs.py --self-test` plants each kind of stale fact and checks that it
is caught.

Two checks run only on their option:
- `--redirects`: every old path of `docs/.vitepress/theme/redirects.ts` is no longer a page, every new path is one,
  and no page links to an old path. When you move a page, add its old path there and link the new one.
- `--walk`, after `npm run docs:build`: from [About](/guide/), the "Next page" links of the built site visit every page
  of the sidebar exactly once, in its order.

The site build checks itself: `npm run docs:build` (which the Docs workflow runs) ends with `scripts/check_api_doc.py`
(every exported name on the generated API page, every scheme and family on the catalogue pages and on a verification
page) and `scripts/check_docs_links.py` (no link to an anchor the built site lacks), through `postdocs:build` in
`docs/package.json`; either one failing fails the build, and so the deploy.

The site build checks itself: `npm run docs:build` (which the Docs workflow runs) ends with `scripts/check_api_doc.py`
(every exported name on the generated API page, every scheme and family on the catalogue pages and on a verification
page) and `scripts/check_docs_links.py` (no link to an anchor the built site lacks), through `postdocs:build` in
`docs/package.json`; either one failing fails the build, and so the deploy.
