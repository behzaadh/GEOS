# AGENTS.md: GEOS

Instructions for AI coding agents working in this repository, and a short orientation for people. This file names the commands
and paths that matter and points to the skills and developer guide that explain the rest.

## What it is
GEOS is an open-source C++20 (`BLT_CXX_STD` in `src/CMakeLists.txt`) multiphysics simulator for subsurface problems (flow in porous media, wells, geomechanics, fractures,
thermal and reactive transport, wave propagation), built for CPUs and GPUs with MPI, RAJA and LvArray. A simulation is driven by
one XML input file run by the `geosx` executable. Upstream is `GEOS-DEV/GEOS` (GitHub); this checkout is the fork
`behzaadh/GEOS` (`origin`), default branch `develop`. Third-party libraries (TPLs: hypre, VTK, RAJA, Caliper, ...) are built
separately in `../thirdPartyLibs` and found through a host-config.

## Rules for agents
- **Asking the user.** The user does not see your reasoning or tool calls. Before a question, write in the chat what you are doing
  and why you stopped, the problem with its evidence, and the choices with their cost and your recommendation. Then ask in one line.
- **Builds are expensive.** A full GEOS build takes tens of minutes and much memory. Never start a full rebuild, a new build
  directory, a TPL build or a `make clean` without saying so first; build only the target you need (skill `geos-build`). Never run
  two builds in one build directory at once.
- **Long simulations.** Cases under `inputFiles/` used by the integrated tests are small; other cases (`localTests/`, field
  models) can run for hours. Say how long you expect a run to take before starting one longer than a few minutes, and run it in
  the background with its log written to a file (skill `geos-run-case`).
- **Preserve working modes.** When fixing an optional mode (e.g. `isThermal="1"` wells), do not alter shared code paths used by
  working modes (`isThermal="0"`) unless strictly needed and agreed; gate mode-specific fixes on the mode flag and verify both.
- **Verify fixes past real schedule transitions.** Use tiny reproducers to diagnose fast, but do not declare a fix for a
  `localTests/` case complete until the actual case (with outputs redirected to a scratch `-o` directory) passes the failing
  events (well openings, rate ramps) and the required time horizon (skill `geos-verify`).
- **Local files you must not change or commit.** `host-configs/DTU*.cmake` hold the developer's own paths; `build*/`,
  `install*/` and `localTests*/` are git-ignored and belong to the developer. Do not edit or delete them unless the task is about them.
- **Staged and uncommitted work** in the checkout is the developer's. Do not stage, unstage, stash, reset or commit it unless asked.
- **Submodules** (`src/cmake/blt`, `src/coreComponents/LvArray`, `src/coreComponents/constitutive/HPCReact`,
  `src/coreComponents/fileIO/coupling/hdf5_interface`) are separate repositories. Do not change their content or their pinned
  commit unless the task says so (skill `geos-git-workflow`).
- **Generated files:** `src/coreComponents/schema/schema.xsd` and `schema.xsd.other` are regenerated, not edited by hand; the
  documentation tables in `src/docs/sphinx/datastructure/` are generated and git-ignored (skill `geos-xml-schema`).
- **Baselines:** never change `.integrated_tests.yaml` without an entry in `BASELINE_NOTES.md` (CI job `baseline_log`; skill
  `geos-integrated-tests`).
- **Tools:** do not install system packages or use `sudo`; if a tool is missing, tell the user.
- **Git:** commit or push only when asked. Never push to `GEOS-DEV/GEOS`; PRs to upstream are opened by the developer.

## Skills
Project skills live in `.agents/skills/<name>/SKILL.md`. **Before you build, test, run, format or change code in an area, read
the matching skill in full.** Commands and options here are easy to get wrong and fail late; do not improvise them from memory.
A typical code change goes through `geos-build`, `geos-unit-test` or `geos-run-case`, `geos-style` and `geos-verify`.

| Skill | Load it when |
|---|---|
| `geos-build` | You configure or build GEOS: host-configs, `config-build.py`, build directories, targets, build types. |
| `geos-tpl` | You build or point to the third-party libraries, or a TPL is missing or the wrong version. |
| `geos-unit-test` | You run, debug or add gtest unit tests (`unitTests/` folders, ctest, MPI tests). |
| `geos-integrated-tests` | You run or add integrated tests (ATS), compare against baselines, or rebaseline. |
| `geos-run-case` | You run `geosx` on an XML input: serial or MPI, partitions, restarts, output, log levels, validating an input. |
| `geos-style` | Before you push C++ or XML changes, or a CI style/code-rules job failed: uncrustify, code rules, naming, XML format. |
| `geos-xml-schema` | You write or change an XML input, add or rename an input attribute, or regenerate the schema. |
| `geos-core` | You work with the data repository (`Group`, `Wrapper`), the mesh, events, functions, field specifications or the object catalog. |
| `geos-physics` | You need to know which solver models which physics, how solvers couple, and where each family lives. |
| `geos-solver-dev` | You add or change a physics solver: assembly, residuals, Jacobians, Newton loop, registration. |
| `geos-constitutive` | You add or change a constitutive model: fluid/PVT, relative permeability, capillary pressure, solid, permeability, tables. |
| `geos-kernels-portability` | You write a compute kernel: LvArray containers, RAJA `forAll`, `GEOS_HOST_DEVICE`, policies, forbidden host containers. |
| `geos-debug` | A crash, NaN, floating-point exception, MPI hang, or Newton/linear solver failing to converge. |
| `geos-performance` | You profile with Caliper, run benchmarks, or compare timings. |
| `geos-docs` | You change Sphinx or Doxygen documentation, or a feature that is documented. |
| `geos-intersect-compare` | You compare GEOS with Intersect/Eclipse results for a case in `localTests/` (`geos_to_intersect.py`). |
| `geos-ci` | You read or reproduce a GitHub Actions job, or a CI job failed. |
| `geos-git-workflow` | You branch, sync the fork with upstream, update submodules, commit, or prepare a PR. |
| `geos-verify` | You plan how a change will be proven, or are about to say it is done, works or is fixed. |

Custom agents for larger roles are in `.github/agents/` (solver developer, reviewer, case runner, convergence debugger).

## Layout and documents
Open a document when your task touches its area; when you change what it describes, update it in the same change.

| Area | Where | Documents |
|---|---|---|
| Entry point | `src/main/main.cpp`; problem setup in `src/coreComponents/mainInterface/` (`ProblemManager`) | |
| Core libraries (one folder each, tests in `<lib>/unitTests/`) | `src/coreComponents/<lib>/` | `src/docs/sphinx/developerGuide/KeyComponents/` |
| Physics solvers | `src/coreComponents/physicsSolvers/<family>/` | `PhysicsSolvers.rst`, `SolutionStrategy.rst` there |
| Constitutive models | `src/coreComponents/constitutive/<kind>/` | `src/coreComponents/constitutive/docs/` |
| XML schema (generated) | `src/coreComponents/schema/` | `developerGuide/KeyComponents/XML.rst` |
| Python interface | `src/pygeosx/` | `pygeosx_documentation.rst` |
| Example and test inputs | `inputFiles/<physics>/` (integrated tests, `*.ats`), `examples/` | `developerGuide/Contributing/IntegratedTests.rst` |
| Host-configs | `host-configs/` (developer: `DTU.cmake` release, `DTU_d.cmake` debug) | `src/docs/sphinx/buildGuide/` |
| Scripts (config, style, tests, XML) | `scripts/` | |
| CMake | `src/CMakeLists.txt`, `src/cmake/` (BLT in `src/cmake/blt`) | |
| CI | `.github/workflows/ci_tests.yml`, `build_and_test.yml`; image tag in `.devcontainer/devcontainer.json` | `developerGuide/Contributing/WorkInteractivelyOnCI.rst` |
| Developer guide (style, rules, tests, git, docs) | `src/docs/sphinx/developerGuide/` | |
| Baseline history | `.integrated_tests.yaml`, `BASELINE_NOTES.md` | |
| Developer's local cases (git-ignored) | `localTests/` | skill `geos-intersect-compare` |
| Agent instructions and skills | `AGENTS.md`, `.agents/skills/<name>/`, `.github/agents/` | Update them when you change anything they state |
