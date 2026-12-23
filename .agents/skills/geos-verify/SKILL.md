---
name: geos-verify
description: >-
  What proves a change to GEOS works, per kind of change: core C++ logic, constitutive models, solver
  residuals/Jacobians, XML attributes, physics features, parallel runs, GPU portability, performance, docs and
  style; what those checks need (test-enabled build, TPLs, baselines, CI); and how to report the result. Use when
  you plan how a change is verified, before you say it is done, works or is fixed, and when asked to "verify",
  "test", "prove" or "validate" a change. The commands live in the skills each row names.
---

# Verify a change to GEOS

Pick every row your change touches, prove each acceptance criterion with what the row names, and run the rest of
the row for what the change could break. The named skill owns the commands; do not improvise them.

## What these checks need
| Need | For | Skill |
|---|---|---|
| A build dir with `GEOS_ENABLE_TESTS=ON` | every gtest row (unit tests, `src/coreComponents/integrationTests/`) | `geos-build`, `geos-unit-test` |
| The TPLs the feature uses (hypre, VTK, mathpresso, ...) | building and running it at all | `geos-tpl` |
| ATS environment (geosPythonPackages) and baselines named in `.integrated_tests.yaml` (downloaded, needs internet) | integrated tests, restart and curve checks | `geos-integrated-tests` |
| `mpirun` and a case that partitions (`-x/-y/-z`) | parallel rows | `geos-run-case` |
| Caliper in the build (`ENABLE_CALIPER`) | performance | `geos-performance` |
| Sphinx / Doxygen | docs | `geos-docs` |
| A PR with CI; label `ci: run device builds` for CUDA/ROCm jobs (self-hosted runners) | GPU, full test matrix, rebaselines | `geos-ci`, `geos-git-workflow` |
Builds take tens of minutes: say so before configuring a new build dir or reconfiguring one (`AGENTS.md`).

## What proves what
| The change touches | Proven by | Skill |
|---|---|---|
| C++ utility / core logic (`common`, `dataRepository`, `mesh`, `functions`, ...) | a gtest in `<lib>/unitTests/` that fails without the change; the rest of that test target | `geos-unit-test` |
| Constitutive model (`src/coreComponents/constitutive/`) | its gtest in `constitutive/unitTests/` (incl. derivatives vs finite differences); a driver deck in `inputFiles/constitutiveDriver/` (`PVTDriver`, `RelpermDriver`, `TriaxialDriver`) compared with reference data | `geos-constitutive`, `geos-unit-test`, `geos-integrated-tests` |
| Solver residual / Jacobian | analytic vs numerical Jacobian test (`fillNumericalJacobian` in `integrationTests/fluidFlowTests/testCompFlowUtils.hpp`, `testSingleFlowUtils.hpp`); quadratic Newton convergence in the log on a small case; an integrated test | `geos-solver-dev`, `geos-debug` |
| New or renamed XML attribute / catalog name | regenerated `schema.xsd` + `.xsd.other` committed; `geosx -i <deck> -v` on every deck using it; old decks still load | `geos-xml-schema` |
| Physics feature | an integrated test deck (`_smoke`, `.ats`) with restart check and curve check; agreement with an analytic solution or a reference simulator (Intersect/Eclipse) within a stated tolerance | `geos-integrated-tests`, `geos-run-case`, `geos-intersect-compare` |
| Results changed on purpose | rebaseline with an entry in `BASELINE_NOTES.md` (CI job `baseline_log`) | `geos-integrated-tests` |
| Parallel correctness, ghosting, partitioning | the same case with `mpirun -np 1` vs `-np 2`/`4`: same Newton iterations and fields within solver tolerance (`scripts/parallelRestartDiff.py --baseline '<dir>/rank_*.hdf5' --restart ... --fields ...` matches per-rank restart HDF5 by coordinates; needs h5py, e.g. `$PY` from `geos-intersect-compare`) | `geos-run-case` |
| Kernels, GPU portability | builds and passes in the CI CUDA/ROCm jobs; locally only the host rules (no host containers in kernels) | `geos-kernels-portability`, `geos-ci` |
| Performance | Caliper timings (`-t runtime-report`) before and after, same case, same ranks/threads, several runs | `geos-performance` |
| Documentation (`.rst`, doxygen comments) | Sphinx build without warnings; `testDoxygenCheck` | `geos-docs` |
| C++ / XML style, code rules | uncrustify and code rules clean (CI "Check code style", `check_code_rules`) | `geos-style` |
| Build system, CMake, TPL versions | a clean configure + build of the affected targets; CI CPU matrix | `geos-build`, `geos-tpl` |
| `AGENTS.md`, skills | every command written ran once and printed what the text says | |

Every change: `geosx` builds without new warnings, and the unit and integrated tests of the touched areas pass.
A crash or non-convergence found on the way goes to `geos-debug`, not around it.

## Reporting
- Name each check, where it ran (this machine, build dir, ranks) and its result; give tolerances and numbers for comparisons.
- Say **"verified locally, not yet in CI"** until the CI job that covers it has passed; name that job.
- Say what was not verified and why (no test build, no baselines, GPU-only path, no reference result).

## Good to know
- Fix the start state yourself: clean output dir, same input, same `-x/-y/-z`; never trust an earlier run's files.
- Small decks first (`inputFiles/` `_smoke` decks run in seconds); long local cases only with a time estimate (`geos-run-case`).
- **Field-case convergence fixes:** Passing a tiny reproducer or only the initial schedule phase (e.g. injector-only cycles before producers open or rate tables ramp) does not prove the full case works. After verifying fast reproducers (direct, MGR, MPI, and the untouched mode such as `isThermal="0"`), run the actual `localTests/` deck with `-o <scratch_dir>` past all failing schedule transitions and the requested time horizon before declaring done.
- `geosx -v` only proves the input loads, not that the physics is right.

## This machine
- `build-DTU-release` (Release) has `GEOS_ENABLE_TESTS=OFF`, `ENABLE_DOCS=OFF`, `ENABLE_XML_UPDATES=OFF`,
  `ENABLE_CALIPER=ON`, `ENABLE_CUDA=OFF`: unit tests, integrated tests and docs need a reconfigured or new build dir (ask first).
- `mpirun` works: `mpirun -np 2 build-DTU-release/bin/geosx -i <smoke deck> -x 2 -v` returned 0 (2026-12-17).
- Reference simulator results for the developer's cases are in `localTests/` (`geos-intersect-compare`).
