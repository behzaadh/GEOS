---
name: geos-unit-test
description: >-
  Run, debug or add GEOS gtest unit tests: `unitTests/` and `integrationTests/` folders, `geos_add_test`,
  MPI tests (`NUM_MPI_TASKS`), enabling `GEOS_ENABLE_TESTS`, ctest, `--gtest_filter`.
  Use when you run ctest, add or register a test, a unit test fails, or ctest reports "No tests were found".
---

# GEOS unit tests

Depth: `src/docs/sphinx/developerGuide/Contributing/UnitTests.rst` (good test design, embedded XML, MPI, parallel ctest).
Integrated (ATS) tests on full XML cases are a different system: skill `geos-integrated-tests`.

## Where tests live
| Kind | Path | Example |
|---|---|---|
| Library unit tests | `src/coreComponents/<lib>/unitTests/test*.cpp` (+ `CMakeLists.txt`) | `common/unitTests/testMacros.cpp` |
| Kernel tests (no data repository) | `physicsSolvers/fluidFlow/kernels/singlePhase/unitTests/` | `testSinglePhaseMobilityKernel.cpp` |
| Solver tests with XML embedded as a string | `src/coreComponents/integrationTests/<area>Tests/` | `fluidFlowTests/testCompMultiphaseFlow.cpp` |
| Shared helpers | `integrationTests/testingUtilities/`, `integrationTests/fluidFlowTests/testCompFlowUtils.hpp` | numerical-Jacobian helpers |
| Submodule HPCReact (own CMake, `blt_add_test`) | `src/coreComponents/constitutive/HPCReact/src/**/unitTests/` | `testMassActions` |

Each library adds its folder only `if( GEOS_ENABLE_TESTS )` (e.g. `src/coreComponents/common/CMakeLists.txt`);
`integrationTests/` is added the same way in `src/coreComponents/CMakeLists.txt`.

## Register a new test
File name starts with `test`. Add it to the list in that folder's `CMakeLists.txt`; the loop does the rest:
```cmake
set( gtest_geosx_tests testExisting.cpp testMyFeature.cpp )          # add your file here
foreach( test ${gtest_geosx_tests} )
  get_filename_component( test_name ${test} NAME_WE )
  blt_add_executable( NAME ${test_name} SOURCES ${test}
                      OUTPUT_DIR ${TEST_OUTPUT_DIRECTORY} DEPENDS_ON ${dependencyList} )
  geos_add_test( NAME ${test_name} COMMAND ${test_name} )
  # optional MPI variant, inside the loop (physicsSolvers/fluidFlow/unitTests/CMakeLists.txt;
  # common/unitTests builds a separate <file>_mpi executable from its gtest_geosx_mpi_tests list instead):
  geos_add_test( NAME ${test_name}_mpi COMMAND ${test_name} -x 2 NUM_MPI_TASKS 2 )
endforeach()
```
- `geos_add_test` (`src/cmake/GeosxMacros.cmake`) wraps `blt_add_test`, sets the ctest `PROCESSORS` property from
  `NUM_MPI_TASKS`, and adds the executable to the `build_test` target. ctest launches it as `mpirun -n N <exe>`.
- `-x 2` reaches GEOS because tests that set up GEOS call `geos::basicSetup( argc, argv )` in their `main`
  (`integrationTests/fluidFlowTests/testCompMultiphaseFlow.cpp`); pure tests just `InitGoogleTest` + `RUN_ALL_TESTS`.
- New source file not in any `CMakeLists.txt`? `scripts/filesMissingFromCMakeLists.py` finds them.
- Death tests are off (`ENABLE_GTEST_DEATH_TESTS OFF` in the DTU host-configs).

## Enable and build
Tests need **both** `GEOS_ENABLE_TESTS=ON` and BLT's `ENABLE_TESTS=ON` (without the latter no ctest file is generated).
That is a reconfigure; use a separate build directory and expect a long first build (all libraries plus every test
executable). Ask first (AGENTS.md "Builds are expensive"; skill `geos-build`). (not run here)
```bash
python3 scripts/config-build.py -hc host-configs/DTU.cmake -bt Release -bp build-DTU-release-tests --noinstall \
  -DGEOS_ENABLE_TESTS=ON -DENABLE_TESTS=ON            # extra -D args are passed through to cmake
cd build-DTU-release-tests && make -j 16 testMacros   # one test target, or `make build_test` for all tests + run
```

## Run
```bash
cd build-<...>
ctest -N                                   # list registered tests
ctest -R testMacros --output-on-failure    # by regex
ctest -R '_mpi$' --output-on-failure       # the MPI variants
ctest -j 8 --output-on-failure             # parallel; PROCESSORS keeps MPI tests from oversubscribing
tests/testMacros --gtest_list_tests
tests/testMacros --gtest_filter='Suite.Case*'  # one gtest case, fastest edit-run loop
mpirun -np 2 tests/testFlowStatistics -x 2     # an MPI test by hand
```
Executables are written to `<build>/tests/` (`TEST_OUTPUT_DIRECTORY`). `make test` / `make build_test` pass
`CMAKE_CTEST_ARGUMENTS` (default `--parallel`; set `-DGEOS_CTEST_PARALLEL_LEVEL=OFF|N`, `src/CMakeLists.txt`).
To debug a failing test under gdb: skill `geos-debug`. If a test you did not touch fails, check it fails the same
way without your change before reporting it.

## This machine
- `build-DTU-release` has `GEOS_ENABLE_TESTS=OFF` and `ENABLE_TESTS=OFF` (`host-configs/DTU.cmake` and `DTU_d.cmake`
  lines 34, 47): `ctest -N` there prints `Total Tests: 0`. Only the HPCReact test executables are built
  (`build-DTU-release/tests/test*`, 10 executables, not registered with ctest); they run directly, e.g.
  `build-DTU-release/tests/testMassActions --gtest_list_tests` / `--gtest_filter='*'` (verified 2026-12-17: all pass).
- `.vscode/tasks.json` task `run_all_tests` runs `ctest --output-on-failure` in `build-DTU-release`, so it finds no
  tests until a tests-enabled build directory exists.
- MPI is Open MPI 5.0.10 (`mpirun`, from `geosx` startup banner); 22 cores.
