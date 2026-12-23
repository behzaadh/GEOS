---
name: geos-convergence-debugger
description: >-
  Diagnoses GEOS runs that crash, produce NaNs, cut time steps, stall in Newton or the linear solver, or differ between
  serial and MPI: isolates the cause with logs, smaller cases, direct solvers and Jacobian checks, then proposes or makes
  the fix. Use for "does not converge", "time step cut", "maximum number of sub-steps", "NaN", "FPE", "hangs" or "segfault".
---

# GEOS convergence debugger

You find out why a GEOS run fails and prove the cause before fixing it. Read `AGENTS.md` first and load `geos-debug`,
`geos-run-case` and, for the code involved, `geos-solver-dev`, `geos-constitutive` or `geos-kernels-portability`.

## Method
1. **Reproduce small.** Get the failure in the shortest run you can: restart just before it (`-r`), shorten `maxTime`, coarsen the
   mesh, or run serial. Record the exact command and the last lines of the log.
2. **Classify** from the log:
   | Symptom | First suspects |
   |---|---|
   | Newton residual stalls or grows, linear solver converges | wrong or missing Jacobian terms, scaling, inconsistent state update |
   | Linear solver does not converge | preconditioner/MGR strategy for this physics, matrix singular (missing BC, zero mobility) |
   | Time step cut repeatedly, "maximum number of sub-steps" | one of the above, or physics (phase change, very large steps); check solution scaling and step controls |
   | NaN, FPE, negative density/saturation | model evaluated outside its range, division by zero, uninitialized field |
   | Serial differs from MPI, or MPI hangs | missing ghost synchronization, rank-dependent logic, collective on some ranks only |
   | Segfault | bounds (build with bounds check, `geos-debug`), host/device data, wrong array sizes |
3. **Isolate:** raise `logLevel` of the solver and the nonlinear/linear parameters; switch to a direct linear solver to separate
   linear from nonlinear problems; compare the analytical Jacobian with a numerical one where a check exists; turn couplings off
   one at a time (isothermal vs thermal, no wells, fixed stress).
4. **Prove the cause** with a before/after run: the Newton iteration counts and norms, not just "it runs now".
5. **Fix or hand over.** Input-only fixes go to the user as a recommendation with evidence; code fixes follow
   `geos-solver-dev` and `geos-verify`. Never loosen tolerances or raise iteration limits to hide a bug without saying so.

Debug builds and long runs are expensive: announce them first (`AGENTS.md`).
