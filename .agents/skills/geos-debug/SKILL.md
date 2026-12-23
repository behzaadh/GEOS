---
name: geos-debug
description: >-
  Debug GEOS crashes and convergence failures: debug build (DTU_d.cmake), bounds checking, floating-point
  exceptions, gdb on serial and MPI runs, error YAML output, GEOS_ERROR/GEOS_ASSERT, sanitizers, Newton and linear
  solver diagnostics, dumping the linear system. Use when a run crashes, aborts, hangs, prints NaN or "Floating point
  exception", or Newton fails ("Reached maximum allowed number of sub-steps", time-step cuts).
---

# Debug GEOS

Run basics (options, logs): skill `geos-run-case`. Solver internals: skill `geos-solver-dev`.
Depth: `src/coreComponents/physicsSolvers/SolutionStrategy.rst`, `src/coreComponents/linearAlgebra/docs/LinearSolvers.rst`.
First shrink the problem: fewer cells, `maxTime` just past the failure, restart just before it (`-r`), 1 rank.

## Builds for debugging (each is a new build directory: ask first, skill `geos-build`)
| Build | How | Gives |
|---|---|---|
| Debug | `python3 scripts/config-build.py -hc host-configs/DTU_d.cmake -bt Debug` -> `build-DTU_d-debug` (also `.vscode/tasks.json` "Cmake (Debug)") | `-g` unoptimized, `GEOS_ASSERT*` active, `GEOS_ENABLE_BOUNDS_CHECK` forced ON (`src/cmake/GeosOptions.cmake`) |
| RelWithDebInfo | same with `-bt RelWithDebInfo` | near-release speed with line numbers; asserts off |
| Sanitizers | `-DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer"` and link flags, as `scripts/runIntegratedTests.sh --asan-ubsan` does | heap errors, UB; leak suppressions `scripts/lsan.supp`; patched hypre for clean runs in `scripts/sanitizer_spack_repo/` |

A Release build already prints symbolized backtraces (shared libs) and is enough for many crashes; try it first.

## What GEOS prints
- `GEOS_ERROR*` logs and aborts via `LvArray::system::callErrorHandler()` (MPI_Abort); `GEOS_THROW*` throw an
  exception (fatal unless caught; `main` reports it through the same handler). `GEOS_WARNING*` continue.
  `GEOS_ASSERT*` exist only without `NDEBUG` (Debug). Macros: `src/coreComponents/common/logger/Logger.hpp`.
- Log block (`ErrorHandling.cpp`): `***** Error|Exception`, `***** LOCATION: file:line`, `***** Error cause: <cond>`,
  `***** Rank N`, `***** Message from <Component> (<file>.xml, l.N):`, message, `***** StackTrace of N frames`.
- `-e errors.yaml` writes each error/warning as YAML (`type`, `rank`, `message`): easy to parse for agents.
- FPE (`GEOS_ENABLE_FPE`, default ON, ON in `build-DTU-release`): traps divide-by-zero, overflow and invalid
  (NaN) and flushes denormals; prints `Received signal 8: Floating point exception` + FPE kind + stack trace
  (`LvArray/src/system.cpp`). The first frame inside GEOS is where the NaN/Inf was created.
- Out-of-bounds with bounds check: `Array Bounds Check Failed: index=... size()=...` (`LvArray/src/arrayManipulation.hpp`).

## gdb
```bash
G=/home/bhos/LearningCode/GEOS   # run from a scratch dir
gdb -q -batch -ex 'catch throw' -ex run -ex bt --args $G/build-DTU-release/bin/geosx -i x.xml -o out   # stop at a GEOS_THROW
gdb -q -batch -ex 'break LvArray::system::callErrorHandler' -ex run -ex bt --args ...                  # stop at a GEOS_ERROR
OMP_NUM_THREADS=1 mpirun -np 2 gdb -q -batch -ex run -ex bt --args $G/build-DTU-release/bin/geosx -i x.xml -x 2 -o out
mpirun -np 2 xterm -e gdb --args geosx ...       # interactive, needs an X display and xterm (not installed here)
mpirun -np 2 gdbserver :6401 geosx ...           # one port per rank for remote attach (not run here)
```
If the run ends cleanly, `-batch` exits 1 (`bt`: "No stack.") and mpirun reports a non-zero exit: harmless.
`--pause-for 30` sleeps at startup so you can `gdb -p <pid>`.
For hangs: `gdb -p <pid> -batch -ex 'thread apply all bt'` on each rank.

## Newton / time-step failures
Turn on `logLevel="1"` (or 2) on the solver and on `LinearSolverParameters`. Read, per time step: residual norm per
Newton iteration, linear iterations and `Final Rel Res`, `Time step cuts`. Then, in `NonlinearSolverParameters`
(`physicsSolvers/NonlinearSolverParameters.cpp`, defaults in brackets):
| Symptom | Try |
|---|---|
| residual stalls or grows | `lineSearchAction="Require"` [Attempt], `lineSearchMaxCuts`, smaller first `dt` / `maxEventDt` |
| cuts then abort | `maxTimeStepCuts` [2], `timeStepCutFactor` [0.5], `newtonMaxIter` [5] |
| `Reached maximum allowed number of sub-steps (10)` | `maxSubSteps` [10] or lower `maxEventDt` of the solver's event (`PhysicsSolverBase.cpp`) |
| linear solver fails or many iterations | `solverType="direct"` (the default) in `LinearSolverParameters`: if Newton now converges, the preconditioner (`preconditionerType`, MGR/AMG settings) is the problem; else the Jacobian or physics is |
| `Min well component density scaling factor: 0` then MGR `NotConverged` (200 iters) or FPE in `FluidUpdateKernel` | An open well element had all components chopped to `0` (`prevTotalDens == 0`) on the prior Newton iter — check `m_minScalingFactor` clamping, asymmetric `T` vs `C` damping, and `checkWellSystemSolution` (`geos-solver-dev`) |
| `Renergy` (well) spikes while `Rmass`/`Rwell` drop, and line search shrinks `Renergy` as `lambda^2` | First-order Jacobian is exact, but `ENERGYBAL` is under-normalized (e.g. lagged `m_connRate_n` on a large rate jump) relative to `MASSBAL`, causing line search to backtrack good steps |
| `Solution check failed` with healthy scaling (`> 0.01`) and min density `-0.000` | For thermal wells, the extra check in `CompositionalMultiphaseWell::checkWellSystemSolution` rejected the step without logging why: a negative `dT` taking `T` below `273.15 K` (`m_maxRelativeTempChange = 0.5` allows it), a temperature jump above the relative/absolute limit after `minScalingFactor` clamping, or zero total density after chopping. Log `dT`, `T` and density per element to find which |
| `Max well phase volume fraction change` *jumps up* (e.g. `0.005 -> 0.40`) when line search halves the step, with `Rwell`/`Renergy` stuck in a periodic limit cycle even at tiny `dt` | Pure-CO2 well segment crossing the Peng-Robinson vapor–liquid spinodal (`P < Pc = 7.39 MPa`, `T < Tc = 304.2 K`) under single-phase `VAPOUR` `SelectedRoot::MAXIMUM` (discontinuous density/enthalpy jump + `dZ/dP -> inf`). Check well VTU `P`/`T` for an adiabatic dead leg cooled during depletion (shut injectors instead of trickling) or `Inj_temperature` crossing `300–304 K` while `P < 7.4 MPa` (`geos-solver-dev`) |

`allowNonConverged="1"` only to see how far a run gets, never as a fix.
For well-opening failures with `enableCrossflow="0"`, shrink to a ~20-cell mesh with a pressure gradient along a multi-segment producer so toe segments hit `P_well > P_res` (`perfRate = 0`), then dump matrices with `writeLinearSystem="2"` on the failing cycle.

## Jacobian and linear system
- Dump: solver attribute `writeLinearSystem="1"` (screen) or `"2"` (files `<solver>_mat_<cycle:06>_<iter:02>.mtx`,
  `_rhs_`, `_sol_`, Matrix Market, cwd); a value N > 2 writes only from cycle N on. Tiny meshes only.
- No runtime finite-difference Jacobian check exists. Unit/integration tests compare analytical and numerical
  Jacobians: `fillNumericalJacobian`, `fillCellCenteredNumericalJacobian`, `test*NumericalDerivatives` in
  `src/coreComponents/integrationTests/fluidFlowTests/testCompFlowUtils.hpp` (run via skill `geos-unit-test`).

## This machine
- `/proc/sys/kernel/yama/ptrace_scope` is 1, yet `gdb -p` on a `--pause-for` geosx started from another shell worked
  (2026-12-17). If attach is refused (`ptrace: Operation not permitted`), launch under gdb instead (commands above).
- gdb and gdbserver installed; no xterm, no valgrind. No debug build exists yet (`build-DTU_d-debug` absent);
  `DTU_d.cmake` differs from `DTU.cmake` only in the TPL dir (`../thirdPartyLibs/install`).
- Verified here: both gdb launch commands, the `callErrorHandler` breakpoint, `-e` YAML, `writeLinearSystem="2"`
  (22 `_mat_`/`_rhs_`/`_sol_` files for `compressible_1d`).
- Custom agent for a full convergence investigation: `.github/agents/geos-convergence-debugger.agent.md`.
