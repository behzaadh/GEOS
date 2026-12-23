---
name: geos-xml-schema
description: >-
  GEOS XML input files and the generated XML schema: top-level blocks, <Included> files, parameters/units
  preprocessing, regenerating schema.xsd / schema.xsd.other and the documentation tables, validating
  (geosx -v, xmllint) and formatting XML. Use when you write or change an XML input, add or rename an input
  attribute or a catalog name, "regenerate the schema", "validate the input", or a CI XML validation failed.
---

# GEOS XML input and schema

Depth: `src/coreComponents/fileIO/doc/InputXMLFiles.rst` (validation, schema, units, includes, parameters),
`src/docs/sphinx/developerGuide/KeyComponents/XML.rst` (catalog names, registration, wrappers -> attributes),
`src/docs/sphinx/developerGuide/Contributing/InputFiles.rst` (`_base`/`_smoke` split, `.ats` registration).

## Input file structure
Root `<Problem>`; its children (from `ProblemType` in `src/coreComponents/schema/schema.xsd`):

| Block | Holds | Owning skill |
|---|---|---|
| `Solvers` | physics solvers (+ `NonlinearSolverParameters`, `LinearSolverParameters`) | `geos-physics`, `geos-solver-dev` |
| `Mesh`, `Geometry` | `InternalMesh`/`VTKMesh`/`InternalWellbore`; boxes, cylinders, planes for sets | `geos-core` |
| `Events` | `PeriodicEvent`/`SoloEvent`/`HaltEvent`, `maxTime`, targets like `/Solvers/<name>` | `geos-core` |
| `NumericalMethods` | finite-volume / finite-element discretizations | `geos-solver-dev` |
| `ElementRegions`, `Constitutive` | regions with `materialList`; fluid, solid, relperm, ... models | `geos-constitutive` |
| `FieldSpecifications`, `Functions` | initial/boundary conditions, sources; `TableFunction`, ... | `geos-core` |
| `Outputs`, `Tasks` | VTK, Restart, TimeHistory, Silo; statistics, PVT/Relperm/Triaxial drivers | `geos-run-case` |
| `Included`, `Parameters`, `ExternalDataSource`, `ParticleRegions`, `Benchmarks` | includes, preprocessor parameters, other | below |

The XML tag is the class `catalogName()`; attributes are wrappers registered with an input flag (`XML.rst`).
Unknown attributes fail at load: `XML Node at '/Problem/Solvers/SinglePhaseFVM' contains unused attribute 'bogusAttr'`.

## Includes, parameters, units
- `<Included><File name="./x_base.xml"/></Included>`: paths relative to the including file, nesting allowed;
  geosx inserts the content itself (`src/coreComponents/dataRepository/xmlWrapper.hpp`).
- `<Parameters>`, `$name$`, units `1.2[cm]` and backtick math are **preprocessor only**. `geosx` does not expand
  them: `forceDt="$dt$"` fails with `Input string validation failed ... Expected format: ... real number`.
- Preprocessor = `geos-xml-tools` (geosPythonPackages, installed by `scripts/setupPythonEnvironment.bash` via
  target `geosx_python_tools` into `<build>/bin/preprocess_xml`, `format_xml`; it links `geosx_preprocessed`).
  `scripts/automatic_xml_preprocess.sh` is that `geosx_preprocessed` wrapper; `scripts/pygeosx_preprocess.py` the pygeosx variant.
```bash
preprocess_xml -i input.xml -c input.xml.processed -s src/coreComponents/schema/schema.xsd   # (not run here)
geosx_preprocessed -i input.xml -p dt 20                                                     # (not run here)
```

## Schema: generated, never hand-edited
`geosx -s <file>.xsd` writes `<file>.xsd` (input attributes) **and** `<file>.xsd.other` (non-input fields, used by
the docs tables), in under a second. With `ENABLE_XML_UPDATES` ON (default in `src/cmake/GeosOptions.cmake`;
needs MPI, no CUDA/HIP), `src/CMakeLists.txt` adds to `all`:

| Target | Does |
|---|---|
| `geosx_generate_schema` | `geosx -s src/coreComponents/schema/schema.xsd` (writes into the source tree) |
| `geosx_build_datastructure_tables` | `python3 scripts/SchemaToRSTDocumentation.py -s <schema.xsd> -o src/docs/sphinx` -> `src/docs/sphinx/datastructure/` (git-ignored; `geos-docs`) |
| `geosx_validate_all_xml_files` | `scripts/validateXMLFiles.bash <schema.xsd> examples inputFiles` (xmllint) |

Commit both regenerated schema files with the C++ change that alters attributes. The schema depends on the
build's options: a build without a TPL drops the types it provides (see "This machine").
`scripts/rebuildSchemaDocumentation.sh` is outdated (LLNL `toss_3` config, `module load`, wrong path to
`SchemaToRSTDocumentation.py`): do not use it.

## Validate
```bash
build-DTU-release/bin/geosx -i inputFiles/singlePhaseFlow/3D_10x10x10_compressible_smoke.xml -v   # loads only: rc 0, <1 s
bash scripts/validateXMLFiles.bash $PWD/src/coreComponents/schema/schema.xsd $PWD/inputFiles/<dir>   # needs xmllint
```
`-v` runs the real parser (includes, catalog lookups, value formats) and exits 1 on errors. xmllint checks raw
files against the schema and writes `xml_validation_results.log` in the current directory. `validateXMLFiles.bash`
`cd`s into each directory, so pass **absolute** paths (relative ones break the schema path); without xmllint it
prints "xmllint is required" and exits **0**, so a zero exit proves nothing. Running cases: `geos-run-case`.

## Format and helper scripts
| Script | Purpose / state |
|---|---|
| `format_xml` (geos-xml-tools); target `geosx_format_all_xml_files` -> `scripts/formatXMLFiles.bash -g` | formatter for committed XML (`geos-style`) |
| `scripts/xml_formatter.py` | module imported by `convertWellSchema.py`; its CLI fails (`NameError: command_line_parsers`) and its output differs from committed files |
| `scripts/convertWellSchema.py --xsd <schema> -s <file>` | migrates well inputs (`CompositionalMultiphaseWell`/`SinglePhaseWell`, `WellControls`, `estimateWellSolution`); rewrites in place by default |
| `scripts/checkParameterCase.py -r <root>` | lists attributes not camelCase / elements not PascalCase; hard-codes the stale path `src/coreComponents/fileIO/schema/schema.xsd`, so it fails as is |

## This machine
- `build-DTU-release`: `ENABLE_XML_UPDATES=OFF` (`host-configs/DTU.cmake`), so the three targets above do not
  exist; `ENABLE_MATHPRESSO=OFF`. `DTU.cmake` also sets `ENABLE_XML`, which no GEOS CMake file reads.
- `geosx -s` from this build (checked 2026-12-17) vs committed: `schema.xsd` differs only by the missing
  `SymbolicFunction` and `CompositeFunction` (mathpresso); `schema.xsd.other` also gains fields the committed one
  lacks (thermal K-value fluids, `SinglePhaseMixedMFD`, `MixedMimetic`, ...), i.e. it is stale. Regenerate into a
  scratch dir and diff; never copy a mathpresso-less schema over the committed one.
  To add only your change (done 2026-12-22): generate with a binary from before (`old.xsd`) and after (`new.xsd`) the change,
  then `git merge-file -p <committed>.xsd old.xsd new.xsd > merged.xsd`, same for `.other`; check that no line is removed.
- No `xmllint`, `preprocess_xml` or `format_xml`; system `python3` (3.14) has `lxml`, `~/.venvs/geos-tools` does not.
