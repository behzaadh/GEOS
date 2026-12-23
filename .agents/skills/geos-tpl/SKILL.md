---
name: geos-tpl
description: >-
  Third-party libraries (TPLs) for GEOS: the thirdPartyLibs repository, GEOS_TPL_DIR and host-configs/tpls.cmake,
  building TPLs, the GEOS_TPL_TAG docker image tag, and diagnosing a missing or wrong TPL.
  Use when you build or point to TPLs, change a TPL version, or configure fails with "GEOSX requires <lib>",
  "'GEOS_TPL_DIR' does not exist" or a hypredrive/mathpresso error.
---

# Third-party libraries

TPLs (hypre, hypredrive, VTK, RAJA/CHAI/Umpire, Caliper, Adiak, Conduit, HDF5, Silo, METIS/ParMETIS, SCOTCH, SuiteSparse,
SuperLU_dist, pugixml, fmt, uncrustify, doxygen) come from `GEOS-DEV/thirdPartyLibs`, cloned next to GEOS.
Depth: `src/docs/sphinx/QuickStart.rst` ("Compile the third-party libraries"), `buildGuide/Dependencies.rst`,
`buildGuide/ContinuousIntegration.rst`, `buildGuide/SpackUberenv.rst`.

## Rules
- A TPL build takes 30 min to hours and replaces the install GEOS links against: never start one without asking.
- The thirdPartyLibs checkout is read-only for agents unless the task is about it.
- Use the **same host-config** for TPLs and GEOS (`ENABLE_MPI`, `ENABLE_CUDA`, `ENABLE_OPENMP` must match).

## How GEOS finds TPLs
1. The host-config sets `GEOS_TPL_DIR` and `include(${CMAKE_CURRENT_LIST_DIR}/tpls.cmake)`; a missing dir only
   warns (`'GEOS_TPL_DIR' does not exist.`), the error comes later.
2. `host-configs/tpls.cmake` sets `<LIB>_DIR` to `${GEOS_TPL_DIR}/<lib>` (`CACHE ... FORCE`, so `-D<LIB>_DIR` on
   the config-build line is overridden) for each folder that exists
   (`hypre`, `vtk`, `raja`, `chai`, `caliper`, ..., `uncrustify/bin/uncrustify`, `doxygen/bin/doxygen`).
3. `src/cmake/thirdparty/SetupGeosxThirdParty.cmake` imports each one; a required one missing gives
   `GEOSX requires <lib>, either: - Verify ... GEOS_TPL_DIR ... - Or set <LIB>_DIR`; optional ones print `Not using <lib>.`
- `quick-start-template.cmake` sets `CONFIG_NAME "quick-start"` and, if `GEOS_TPL_DIR` is not a directory, uses
  `../thirdPartyLibs/install-${CONFIG_NAME}-release`: in a copy, set `CONFIG_NAME` to the new host-config file name.

## Build TPLs (not run here)
```bash
cd ../thirdPartyLibs
python3 scripts/config-build.py -hc ../GEOS/host-configs/<name>.cmake -bt Release [-DNUM_PROC=8]
make -C build-<name>-release          # no -j: each library build already uses NUM_PROC cores
make -C build-<name>-release hypre    # one library (targets: `make help` in the TPL build dir)
```
- Installs into `install-<name>-release/<lib>/`; sources are downloaded from the `*_URL` entries in
  thirdPartyLibs `CMakeLists.txt` (needs network). `ENABLE_<LIB>` options there select libraries.
- The TPL build also writes a `host-config-*.cmake` into the install dir (target `geos_tpl_host_config`).

## Docker images and GEOS_TPL_TAG
- `.devcontainer/devcontainer.json` `build.args.GEOS_TPL_TAG` (e.g. `370-1138` = thirdPartyLibs PR `#370`, build `1138`)
  is the single source of the TPL version for CI (`ci_tests.yml` reads it with `jq`) and the devcontainer
  (`.devcontainer/Dockerfile`: `FROM geosx/ubuntu24.04-gcc13:${GEOS_TPL_TAG}`).
- Images `geosx/<os>-<compiler>[-cuda...]:<tag>` on Docker Hub ship TPLs plus `/spack-generated.cmake` as host-config
  (skill `geos-ci`). Built by thirdPartyLibs `.github/workflows/docker_build_tpls.yml` (`scripts/reproduce_ci.sh`).
- Bumping TPLs in GEOS = changing `GEOS_TPL_TAG` (e.g. commit `Update TPL tag (#4142)`); local TPLs must then be rebuilt.

## Diagnose a missing or wrong TPL
```bash
grep -E '^(GEOS_TPL_DIR|[A-Z_]+_DIR):PATH=' <builddir>/CMakeCache.txt   # what GEOS resolved
ls "$(sed -n 's/^GEOS_TPL_DIR:PATH=//p' <builddir>/CMakeCache.txt)"     # what is installed
grep -E '^(ENABLE_[A-Z_]+|NUM_PROC):' ../thirdPartyLibs/build-<name>-release/CMakeCache.txt  # what TPLs were built with
git -C ../thirdPartyLibs log -1 --oneline                                  # compare with GEOS_TPL_TAG's PR number
```
- `ENABLE_HYPREDRV` defaults OFF but `tpls.cmake` forces it ON when `${GEOS_TPL_DIR}/hypredrive` exists; a broken
  hypredrive install then fails configure. Fix the TPL install, or in the existing build dir run
  `cmake -DENABLE_HYPREDRV=OFF .` (through `config-build.py` the host-config's `FORCE` wins over `-D`).
- Library/ABI errors after a compiler or MPI change: TPLs and GEOS must be rebuilt with the same toolchain.

## This machine
- `/home/bhos/LearningCode/thirdPartyLibs` (origin `GEOS-DEV/thirdPartyLibs`), HEAD `Add MacOS CI job (#370)`,
  matching `GEOS_TPL_TAG 370-1138`; it has local uncommitted changes to `CMakeLists.txt`. No README at its root.
- `build-DTU-release` configured with `GEOS/host-configs/DTU.cmake` (see its `cmake_cmd`), `NUM_PROC=22`,
  `ENABLE_MATHPRESSO OFF`, `ENABLE_TRILINOS OFF`, `ENABLE_PETSC OFF`; installs into `install-DTU-release` (used by `DTU.cmake`),
  which also holds the generated `host-config-gcc@15.2.0-cpu.cmake`.
- `install/` (no suffix) is the older install used by `DTU_d.cmake`.
- Mathpresso is not built, so `MATHPRESSO_DIR` is empty in GEOS's cache; the staged change in
  `SetupGeosxThirdParty.cmake` skips an empty `MATHPRESSO_DIR` (developer's work; do not touch).
- uncrustify used by GEOS style targets: `install-DTU-release/uncrustify/bin/uncrustify` (skill `geos-style`).
- Verified here: TPL `config-build.py --help`, `make help` in its build dir, cache greps, Docker Hub tag
  `geosx/ubuntu24.04-gcc13:370-1138` exists. Not run here: any TPL build, `docker pull`.
