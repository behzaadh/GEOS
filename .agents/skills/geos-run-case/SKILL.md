---
name: geos-run-case
description: >-
  Run the `geosx` executable on an XML input: command-line options, serial vs `mpirun` with -x/-y/-z partitions,
  OpenMP threads, validate-only (-v), restarts (-r), output directory and name (-o, -n), log levels, outputs
  (VTK, TimeHistory HDF5, restart, CSV), running long cases in the background. Use when you run, restart, validate
  or monitor a simulation, or a run aborts at startup.
---

# Run a GEOS case

Depth: `src/docs/sphinx/userGuide/RunningGEOS.rst`, outputs `src/coreComponents/fileIO/doc/OutputTasks.rst` and
`LogCsvOutputs.rst`, partitioning `src/coreComponents/mesh/mpiCommunications/docs/SpatialPartition.rst`,
log levels `src/coreComponents/dataRepository/docs/LogLevel.rst`. Options parsed in
`src/coreComponents/mainInterface/initialization.cpp`.

The build produces `<build>/bin/geosx`; `make install` adds a copy named `geos` (docs use `geos`).

## Options (`geosx --help`)
| Option | Meaning |
|---|---|
| `-i x.xml` | input (repeat `-i` to merge files); default problem name = file name without `.xml` |
| `-o dir` | output directory for restart, VTK, Silo, TimeHistory `.hdf5`, statistics CSV (default: cwd) |
| `-n name` | problem name used in output names (`<name>_restart_<cycle>`) |
| `-x/-y/-z N` | partitions of an `InternalMesh`; **x·y·z must equal the MPI rank count** |
| `-r <name>_restart_000000010` | restart; path without `.root`, same rank count as the run that wrote it |
| `-v` | load and validate the input, then stop (still creates statistics CSV / TimeHistory `.hdf5` headers under `-o`) |
| `-e file.yaml` | also write errors/warnings as YAML (path relative to cwd, not `-o`) |
| `-t <caliper config>`, `-m <bytes>` | timers / memory report: skill `geos-performance` |
| `--pause-for S` | sleep S seconds at startup (to attach a debugger: skill `geos-debug`) |
| `-s schema.xsd` | write the XML schema: skill `geos-xml-schema` |
| `-b`, `--suppress-pinned`, `--trace-data-migration` | non-blocking MPI; GPU pinned-buffer / host-device tracing (rarely needed) |

## Run
```bash
G=/home/bhos/LearningCode/GEOS; mkdir -p run1 && cd run1
$G/build-DTU-release/bin/geosx -i $G/inputFiles/singlePhaseFlow/compressible_1d.xml -o out          # serial, <1 s
OMP_NUM_THREADS=1 mpirun -np 2 $G/build-DTU-release/bin/geosx -i <same> -x 2 -o out                 # 2 ranks
$G/build-DTU-release/bin/geosx -i <same> -r out/compressible_1d_restart_000000010 -o out_restart     # resume at cycle 10
$G/build-DTU-release/bin/geosx -i case.xml -v -o vcheck                                              # validate only
```
- Partition mismatch aborts with `The total number of processes = 2 does not correspond to the total number of
  partitions = 3` (`SpatialPartition.cpp`). Each axis needs at least as many cells as partitions.
  `VTKMesh` inputs are partitioned by `partitionMethod` (ParMETIS default); `-x/-y/-z` are not needed.
- A misspelled attribute fails at load with `contains unused attribute 'newtonTool'. Valid attributes are: ...`;
  `-v` catches it in under a second.
- Run from a scratch directory with `-o`: never write outputs into `inputFiles/` or the developer's `localTests/`.
  Relative `<Included><File name="./Include/..."/>` paths resolve against the XML, not the cwd.

## Threads
Unset `OMP_NUM_THREADS` = all cores per rank. With more than one thread hypre prints the banner
`WARNING: OMP_NUM_THREADS > 1 MAY NOT BE OPTIMAL FOR CERTAIN HYPRE PRECONDITIONING OPTIONS!`
(`linearAlgebra/interfaces/hypre/HypreInterface.cpp`); it is informational. For MPI runs set
`OMP_NUM_THREADS=<cores / ranks>` (1 for pure MPI) to avoid oversubscription; MKL follows it.

## Logs and outputs
- Per-solver `logLevel="1|2|..."` on solvers, `NonlinearSolverParameters`, `LinearSolverParameters`, outputs, tasks.
  Level 1: convergence, Newton and linear iterations, time steps; 2: field summaries, per-region statistics,
  iteration details (`physicsSolvers/LogLevelsInfo.hpp`). The `logLevel =>` comments in
  `src/coreComponents/schema/schema.xsd` list the levels each component supports.
- Every log ends with solver statistics, timings and `total time`/`run time`.
- Outputs under `-o`: `<name>_restart_<9-digit cycle>/rank_*.hdf5` + `.root`; `vtk<name>/` + `.pvd`;
  `siloFiles/`; TimeHistory `<filename>.hdf5`; statistics/well-rate CSV folders.

## Long runs (background)
State the expected duration first (AGENTS.md). Redirect to a log; no `nohup` needed with the async shell:
```bash
OMP_NUM_THREADS=1 mpirun -np 4 $G/build-DTU-release/bin/geosx -i case.xml -o out > run.log 2>&1   # async mode
grep -a '^Time:' run.log | tail -1            # progress: "Time: 7.30e+08 s, dt: 864000 s, Cycle: 891"
grep -a -iE 'error|did not converge|cut' run.log | tail
ps -eo pid,args | grep '[b]in/geosx'          # lists the bash wrapper, prterun/mpirun and the rank PIDs
kill <prterun/mpirun PID>                     # stops all ranks (verified with Open MPI 5)
```
Use `grep -a` in case the log contains non-text bytes (grep would print only "binary file matches").
Custom agent for set-up/run/compare jobs: `.github/agents/geos-case-runner.agent.md`.

## This machine
- Binary `build-DTU-release/bin/geosx` (Release, GEOS 1.1.0, gcc 15.2, Open MPI 5.0.10, OpenMP on, MKL).
  `install/bin/{geos,geosx}` is only refreshed by `make install`; prefer the build-dir binary after rebuilding.
- 22 cores: without `OMP_NUM_THREADS` geosx reports `Max threads: 22`, `MKL max threads: 16`.
- `localTests/HE_1D_3Comp_NoStress_Well/HE_1D_3Comp_NoStress_Well.xml` validates in 0.6 s with `-v`; a full run
  reaches cycle ~890 in 10 s on 1 rank. The developer runs these in the case folder (outputs live there); for
  checks, use `-o` in a scratch directory instead.
- Verified here: serial and `-np 2` runs, restart, `-n`, `-v`, `-e`, partition mismatch, background run and kill.
- On the `/home/behzadh` host (checked 2026-12-21: 64 logical CPUs, 503 GB RAM) an agent shell runs as root, and Open MPI
  refuses `mpirun` without `--allow-run-as-root`; serial `geosx` needs no flag. Check `ps` for the developer's own
  long `mpirun` jobs before choosing a rank count.
