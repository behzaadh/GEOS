---
name: geos-performance
description: >-
  Profile and time GEOS: Caliper via `geosx -t` or CALI_CONFIG, adiak metadata, `.cali` files and cali-query,
  GEOS_MARK_* annotations, solver timer logs, memory report (-m), MPI/OpenMP scaling runs, benchmarks/ scripts,
  roofline scripts. Use when you profile, compare timings between branches, add timing annotations, or study scaling.
---

# GEOS performance and profiling

Depth: `src/docs/sphinx/developerGuide/Contributing/Caliper.rst`, `Benchmarks.rst` (same folder).
Running cases: skill `geos-run-case`. Always compare timings from the same build type (Release), the same
`OMP_NUM_THREADS`, an otherwise idle machine, and more than one repetition.

## Timing sources
| Source | How | Output |
|---|---|---|
| Totals | always | log end: `total time`, `initialization time`, `run time` |
| Solver phases | solver `logLevel>=1` (`logInfo::Timers`) | `<solver>: assemble time = ... s (min), ... s (max)`, linear setup/solve times |
| Caliper tree | `-t runtime-report,output=stdout` (or `output=file.txt`) | per-region Min/Max/Avg time per rank, Time % |
| Caliper file | `-t 'spot()'` | `<yymmdd-hhmmss>_<pid>_<id>.cali` in the **cwd** (not `-o`), with adiak metadata |
| Same, no flag | `CALI_CONFIG=runtime-report,output=stdout geosx ...` | identical to `-t` |
| Memory | `-m <bytes>` | "Data repository memory allocations" tree (min/max/sum per Group/Wrapper above the threshold) + Umpire pool table |

Caliper is configured once at startup (`setupCaliper`, `src/coreComponents/common/initializeEnvironment.cpp`) and
flushed only when the run completes (`GeosxState.cpp`): an aborted run writes no report.
Other configs: `runtime-report,aggregate_across_ranks=false`, `max_column_width=200`, `profile.mpi` (adds MPI_* regions, verified);
`CALI_LOG_VERBOSITY=2` shows how Caliper parsed the config.

```bash
G=/home/bhos/LearningCode/GEOS; X=$G/inputFiles/singlePhaseFlow/3D_10x10x10_compressible_smoke.xml
TPL=/home/bhos/LearningCode/thirdPartyLibs/install-DTU-release; mkdir -p prof && cd prof   # scratch dir, not the repo
OMP_NUM_THREADS=1 $G/build-DTU-release/bin/geosx -i $X -o out -t runtime-report,output=report.txt
OMP_NUM_THREADS=1 $G/build-DTU-release/bin/geosx -i $X -o out -t 'spot()'
$TPL/caliper/bin/cali-query -t *.cali | head          # table view; also cali-stat, cali2traceevent (Chrome trace)
```

## Annotate code
`src/coreComponents/common/TimingMacros.hpp`: `GEOS_MARK_FUNCTION`, `GEOS_MARK_SCOPE( name )`,
`GEOS_MARK_BEGIN( name )` / `GEOS_MARK_END( name )`; also NVTX ranges with `ENABLE_CUDA_NVTOOLSEXT`. Overloads share one
`GEOS_MARK_FUNCTION` name; use `GEOS_MARK_SCOPE` with a unique name to separate them. No-ops without Caliper.

## Scaling runs
```bash
for p in "1 1 1" "2 1 1" "2 2 1"; do set -- $p; n=$(( $1*$2*$3 ))
  OMP_NUM_THREADS=1 mpirun -np $n $G/build-DTU-release/bin/geosx -i $X -x $1 -y $2 -z $3 -o np$n \
    -t runtime-report,output=np$n.txt > np$n.log 2>&1
  echo "np=$n $(grep -a '^run time' np$n.log)"; done
```
- Strong scaling needs enough cells per rank (tens of thousands); the 1000-cell smoke case gets slower with ranks.
- Hybrid: `ranks x OMP_NUM_THREADS <= cores`; with >1 thread hypre warns some preconditioners scale poorly.
  Pin with `mpirun --bind-to core --map-by ...:PE=<threads>` (Open MPI syntax; not run here).
- Linear solver choice dominates most flow cases: compare `linear solver setup/solve time` lines first.

## Benchmarks and roofline
- `benchmarks/runBenchmarks.py` submits to retired LLNL/OLCF machines (Quartz, Lassen, Crusher) only;
  `benchmarks/` holds no inputs. `benchmarks/compareBenchmarks.py <newDir> <baselineDir>` compares two finished runs
  (init and run speed-ups). Not usable here without adding a machine (see `Benchmarks.rst`).
- `scripts/roofline/collection.bash -h`: GPU roofline with Nsight Compute + a Caliper run; `roofline.py`,
  `V100/` example data. CUDA builds only.

## This machine
- `build-DTU-release`: `ENABLE_CALIPER=ON`, `ENABLE_ADIAK=ON`; TPL `TPL=/home/bhos/LearningCode/thirdPartyLibs/install-DTU-release`
  (`cali-query`, `cali-stat`, `cali2traceevent`, `mpi-caliquery` in `$TPL/caliper/bin`).
- Verified: `-t runtime-report,output=stdout|file`, `CALI_CONFIG`, `-t 'spot()'` (+ `cali-query -t`), `-m 1000`,
  the scaling loop above (np 1/2/4).
- `-t runtime-report` **without** `output=` printed nothing here (serial and MPI); always pass `output=`.
- `ncu`/`nsys` exist in `/usr/local/cuda/bin`, but this build has no CUDA. Neither `~/.venvs/geos-tools` nor
  system python has `hatchet` or `pandas` (needed by the Python example in `Caliper.rst`); use `cali-query`.
