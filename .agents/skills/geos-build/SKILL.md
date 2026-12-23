---
name: geos-build
description: >-
  Configure and build GEOS: scripts/config-build.py, host-configs, cmake -C, build directories, single targets,
  build types, key CMake options (tests, physics packages, bounds check, FPE), Ninja, compile_commands.json, install.
  Use when you configure, reconfigure, compile, link or install GEOS, change a CMake option, or a build fails.
---

# Build GEOS

Depth: `src/docs/sphinx/buildGuide/BuildProcess.rst` (options table), `src/docs/sphinx/QuickStart.rst`.
Authoritative option list and defaults: `src/cmake/GeosOptions.cmake`. TPLs: skill `geos-tpl`.

## Rules
- A full build is tens of minutes: say so before starting one, a new build dir, or `make clean` (`AGENTS.md`).
- Build only the target you need. Never run two builds in the same build dir at once.
- Do not edit `host-configs/DTU*.cmake`; pass `-D...` on the command line instead.

## Configure
`scripts/config-build.py` writes `<builddir>/cmake_cmd` and runs it (`cmake [-D...] -C<host-config> <repo>/src`).
```bash
python3 scripts/config-build.py -hc host-configs/<name>.cmake -bt Release [-bp <builddir>] [-ip <installdir>] [-n] [-ecc] [-DOPT=VAL ...]
```
| Option | Effect |
|---|---|
| `-hc` (required) | host-config used as CMake initial cache (`-C`) |
| `-bt` | `Release`, `Debug` (default), `RelWithDebInfo`, `MinSizeRel` |
| no `-bp`/`-br` | build dir `./build-<hostconfig-file-name>-<buildtype lowercase>`; install dir `./install-<same>` |
| `-bp` / `-br` | explicit build dir / root for the auto-named dir (mutually exclusive); `-ip` / `-ir` likewise |
| `--noinstall` | no `CMAKE_INSTALL_PREFIX` |
| `-n` | Ninja generator (`ninja` is not installed on this machine) |
| `-ecc` | `CMAKE_EXPORT_COMPILE_COMMANDS=ON` (BLT already turns it on: `src/cmake/blt/SetupBLT.cmake`) |
| other `-D...` | forwarded to cmake, before `-C` |

The script does **not** delete an existing build dir (that code is commented out), whatever the docs say.

Host-configs (`host-configs/`): `quick-start-template.cmake` (start here), `tpls.cmake` (maps `GEOS_TPL_DIR/<lib>` to
`<LIB>_DIR`), `environment.cmake` (fallback of `ci_build_and_test_in_container.sh`; CI jobs use the image's
`/spack-generated.cmake`), site folders `LLNL/ ORNL/ Stanford/ TOTAL/ apple/`.

## Reconfigure
- CMake re-runs by itself when a `CMakeLists.txt` changes. Sources are listed explicitly in each
  `CMakeLists.txt` (e.g. `src/coreComponents/events/CMakeLists.txt`): add new files there.
- `kernelSpecs.json` files are read with `file( READ )` at configure time and are **not** a configure dependency:
  after editing one, run `cmake .` in the build dir (keeps the cache) before `make`, or the new kernel instantiations
  are not generated (verified 2026-12-21: `make` alone rebuilt nothing).
- Precedence: a host-config `set(... CACHE ... FORCE)` beats `-D` (e.g. `tpls.cmake` `*_DIR`, `ENABLE_HYPREDRV`);
  `-D` beats the cache; a non-`FORCE` host-config `set` never changes an existing cache entry, so editing a
  host-config does nothing to an existing dir. To change an option there: `cmake -DGEOS_ENABLE_BOUNDS_CHECK=ON .`
  in the build dir (no `-C`, so the host-config is not re-read).
- Changing compiler, MPI or build type: use a fresh build dir (ask first).

## Build
```bash
cd <builddir>
make help                      # list targets: geosx, one per library (common, mesh, constitutive, physicsSolvers,
                               # fluidFlowSolvers, solidMechanicsSolvers, ...), lvarray, uncrustify_*, docs, ats_*
make -j 16 geosx               # the executable, bin/geosx
make -j 16 constitutive        # one library, to check it compiles
make -n geosx                  # dry run, compiles nothing
```
- `-j`: a few less than the cores; template-heavy solver files take several GB each (estimate, not measured).
  Lower `-j` on `Killed signal` (OOM). With Ninja, `GEOS_PARALLEL_COMPILE_JOBS`/`GEOS_PARALLEL_LINK_JOBS` cap pools.
- The code is compiled as C++20 (`BLT_CXX_STD` in `src/CMakeLists.txt`).
- Unit tests need `GEOS_ENABLE_TESTS=ON` **and** BLT's `ENABLE_TESTS=ON` (gtest, ctest; skill `geos-unit-test`).

## Key CMake options (`src/cmake/GeosOptions.cmake`)
| Option | Default | Note |
|---|---|---|
| `CMAKE_BUILD_TYPE` | - | `Debug` forces `GEOS_ENABLE_BOUNDS_CHECK=ON` and warnings-as-errors OFF |
| `GEOS_ENABLE_TESTS` | ON | unit-test folders; also needs BLT `ENABLE_TESTS` (ON by default) |
| `GEOS_ENABLE_BOUNDS_CHECK` | OFF | LvArray bounds checks; CI uses ON for most CPU jobs |
| `GEOS_ENABLE_FPE` | ON | trap FP exceptions (skill `geos-debug`) |
| `GEOS_ENABLE_{FLUIDFLOW,SOLIDMECHANICS,MULTIPHYSICS,SURFACEGENERATION,WAVEPROPAGATION,INDUCEDSEISMICITY,SIMPLEPDE}` | ON | physics packages; MULTIPHYSICS needs flow, solids, simplePDE, surfaceGeneration |
| `ENABLE_XML_UPDATES`, `GEOS_INSTALL_SCHEMA` | ON | schema regeneration (skill `geos-xml-schema`) |
| `ENABLE_WARNINGS_AS_ERRORS` | ON (OFF for Debug) | set in `src/CMakeLists.txt`; CI forces ON for every job |
| `GEOS_BUILD_SHARED_LIBS` / `GEOS_BUILD_OBJ_LIBS` | ON / OFF | library kind |

## Install
`make install` copies to `CMAKE_INSTALL_PREFIX` (`bin/geosx`, libs, headers). Running from `<builddir>/bin/geosx`
is enough for development (skill `geos-run-case`).

## This machine
- Build dir `build-DTU-release` (Unix Makefiles, Release; see its `cmake_cmd`): host-config `host-configs/DTU.cmake`,
  install prefix `GEOS/install`. Binary `build-DTU-release/bin/geosx`. 22 cores, 60 GB RAM: `make -j 16` is safe.
- `DTU.cmake` (TPLs `../thirdPartyLibs/install-DTU-release`) and `DTU_d.cmake` (TPLs `../thirdPartyLibs/install`) differ
  only in `GEOS_TPL_DIR`; build type comes from `-bt`. Both: GCC + OpenMPI, OpenMP, MKL from `/opt/intel/oneapi`,
  `GEOS_ENABLE_TESTS OFF` + `ENABLE_TESTS OFF`, `ENABLE_XML_UPDATES OFF` (no schema regeneration), `ENABLE_DOCS OFF`,
  `ENABLE_MATHPRESSO OFF`, `CMAKE_VERBOSE_MAKEFILE ON` (logs are long: pipe to a file).
  Their Release flags add `-Wno-error=array-bounds,dangling-reference,maybe-uninitialized`: such warnings pass
  here but fail CI (skill `geos-ci`).
- `ENABLE_XML OFF` and `GEOSX_BUILD_OBJ_LIBS ON` in them are not read by GEOS CMake (no-ops).
- `CMAKE_SKIP_INSTALL_RULES ON` is a plain `set()` in a `-C` file, so it has no effect: `make install` exists and
  `build-DTU-release/install_manifest.txt` shows past installs.
- `.vscode/tasks.json` (git-ignored) runs `config-build.py` with `DTU.cmake`/`-bt Release -ip install` or
  `DTU_d.cmake`/`-bt Debug -ip installDebug` (dir `build-DTU_d-debug`, not created yet), then `make -j12` and `make install`.
- Verified here: `config-build.py --help`, `make help`, `make -n geosx`, option defaults and `-D`/`-C FORCE` precedence
  (scratch CMake project). Not run here: any compile, Ninja.
