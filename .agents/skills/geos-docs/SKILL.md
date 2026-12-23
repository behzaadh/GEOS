---
name: geos-docs
description: >-
  GEOS documentation: the Sphinx user/developer guides (src/conf.py, src/index.rst, src/docs/sphinx, docs/ folders
  next to the code), literalinclude of inputFiles with SPHINX markers, the schema-generated datastructure tables,
  Doxygen API docs and the CI "Check documentation" job (testDoxygenCheck) and ReadTheDocs build. Use when you
  change .rst files or doxygen comments, document a new solver, model or XML attribute, "build the docs", or a
  documentation CI job failed.
---

# GEOS documentation

Depth: `src/docs/sphinx/developerGuide/Contributing/Sphinx.rst`, `.../Contributing/Doxygen.rst` (what must be documented).

## Where the docs live
| Content | Where |
|---|---|
| Sphinx root: config, top toctree | `src/conf.py`, `src/index.rst` |
| Guides | `src/docs/sphinx/{QuickStart.rst,tutorials,basicExamples,advancedExamples,userGuide,developerGuide,buildGuide}` |
| Solver docs | `src/coreComponents/physicsSolvers/PhysicsSolvers.rst` (toctree), `SolutionStrategy.rst`, `<family>/docs/*.rst` |
| Constitutive docs | `src/coreComponents/constitutive/docs/` (`Constitutive.rst`, `compositional/`, `solid/`), `constitutiveDrivers/docs/` |
| Other components | `src/coreComponents/<lib>/docs/` (fileIO uses `doc/`); wired in `src/docs/sphinx/userGuide/Index.rst` |
| XML reference tables | `src/docs/sphinx/datastructure/` (generated, git-ignored) |
| Doxygen config | `src/docs/doxygen/Doxyfile.in`, `CMakeLists.txt`, `GeosxConfig.hpp` |

A new `.rst` must be in a toctree or Sphinx warns, and warnings fail the build.

## Writing rules that bite
- Show inputs from real files, never pasted copies: in the XML put `<!-- SPHINX_FOO -->` ... `<!-- SPHINX_FOO_END -->`
  (or `START_SPHINX_INCLUDE_*`/`END_SPHINX_INCLUDE_*`), then
  ```rst
  .. literalinclude:: ../../../../../inputFiles/poromechanics/PoroElastic_Terzaghi_direct.xml
    :language: xml
    :start-after: <!-- SPHINX_POROELASTIC_SOLVER -->
    :end-before: <!-- SPHINX_POROELASTIC_SOLVER_END -->
  ```
  (`src/docs/sphinx/basicExamples/poromechanics/Example.rst`). Renaming or deleting a marker breaks the docs.
- Attribute tables: `.. include:: /docs/sphinx/datastructure/<CatalogName>.rst` (and `<CatalogName>_other.rst`);
  never write attribute tables by hand. They come from the schema, so regenerate it first (`geos-xml-schema`).
- Doxygen: every class, public/protected member, free function, alias and macro in the `INPUT` dirs of
  `Doxyfile.in` needs a comment (`WARN_IF_UNDOCUMENTED = YES`). `INPUT` covers `common`, `dataRepository`, `fileIO`,
  `linearAlgebra`, `mesh`, `finiteElement/{elementFormulations,kernelInterface}`, `finiteVolume`, `functions`, `fieldSpecification`, `discretizationMethods`,
  `events`, `mainInterface` and a few solver headers; not `constitutive` or most of `physicsSolvers`.

## Build and check
```bash
# 1. datastructure tables (fast; any python3); -o src/docs/sphinx is what Sphinx reads
python3 scripts/SchemaToRSTDocumentation.py -s src/coreComponents/schema/schema.xsd -o src/docs/sphinx
# 2. Sphinx in a venv with src/docs/sphinx/requirements.txt; conf.py expects cwd = src   (not run here)
cd src && python -m sphinx -b html -W --keep-going . ../build-docs/html
# CMake way (Sphinx.rst): make geosx_docs   -> <build>/html/docs/sphinx   (not run here)
# 3. Doxygen check as in CI, in a build configured with ENABLE_DOCS=ON and doxygen found   (not run here)
ctest -R testDoxygenCheck --output-on-failure
```
- Step 1 writes 593 files (checked into a scratch `-o`); output under `src/docs/sphinx/datastructure` is git-ignored.
- `geosx_docs` exists only if Sphinx is found **and** `ENABLE_XML_UPDATES` is ON (`src/CMakeLists.txt`); it depends on
  `geosx_build_datastructure_tables`. `ENABLE_DOCS` only adds `src/docs`, which adds `doxygen/` if doxygen is found
  (target `geosx_doxygen`, ctest `testDoxygenCheck`, which fails if doxygen prints any line to stderr).
- `uml::` diagrams need java and `/tmp/plantuml.jar` (`conf.py`); `math` needs LaTeX (`imgmath`). The RTD image
  installs both (`.readthedocs.yml`).

## In CI
| Check | Runs | Fails on |
|---|---|---|
| GitHub job "Check documentation" (`.github/workflows/ci_tests.yml`) | `scripts/ci_build_and_test_in_container.sh --test-documentation` -> `ctest -R testDoxygenCheck` | any Doxygen warning |
| ReadTheDocs build (PR status check) | `.readthedocs.yml`: tables via `SchemaToRSTDocumentation.py`, then Sphinx with `fail_on_warning: true`, plus PDF | any Sphinx warning |
Reading RTD logs: search "WARNING:"/"ERROR" in the raw log (`Sphinx.rst`); ignore the doxygen noise there. CI in general: `geos-ci`.

## This machine
- Sphinx is not installed: `python3 -m sphinx` (system 3.14) and `~/.venvs/geos-tools` both say "No module named
  sphinx". Do not pip-install into either without asking; a separate docs venv is the clean choice.
- `doxygen` and `sphinx-build` are not on PATH; `build-DTU-release` has `ENABLE_DOCS=OFF`, `ENABLE_XML_UPDATES=OFF`,
  `SPHINX_EXECUTABLE-NOTFOUND`, and a cached `DOXYGEN_EXECUTABLE` `../thirdPartyLibs/install-DTU-release/doxygen/bin/doxygen`
  that does not exist (the `doxygen/` folder is empty). `java` is at `/usr/bin/java`.
