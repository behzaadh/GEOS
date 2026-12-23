---
name: geos-style
description: >-
  GEOS code style and code rules: uncrustify (src/uncrustify.cfg, *_uncrustify_check targets), scripts/check_code_rules.sh,
  naming, header guards, const, copyright header, XML formatting, circular dependency check.
  Use before you push C++ or XML changes, when CI "Check code style" or "check_code_rules" failed, or you need a naming
  or formatting convention.
---

# Code style and code rules

Depth: `src/docs/sphinx/developerGuide/Contributing/CodeStyle.rst`, `CodeRules.rst` -> `CodingPractices.rst`
(memory, views, const, tolerances, globals) and `CodeGeosFeatures.rst` (GEOS types, containers, LvArray math).

## Uncrustify (CI job "Check code style")
Config `src/uncrustify.cfg`; executable from the TPLs (`UNCRUSTIFY_EXECUTABLE`, version 0.70.1; skill `geos-tpl`).
CI runs `ctest -R testUncrustifyCheck` = `make coreComponents_uncrustify_check main_uncrustify_check`.
| Target (build dir) | Does |
|---|---|
| `uncrustify_check` | all prefixes: `coreComponents_`, `main_`, `lvarray_`, `pygeosx_` (if enabled) |
| `coreComponents_uncrustify_check`, `main_uncrustify_check` | what CI checks (all of `src/coreComponents` incl. LvArray, minus paths matching `cmake` and `constitutive/HPCReact`) |
| `*_uncrustify_style`, `uncrustify_style` | **rewrite files in place**: do not run; they touch files you did not change |

Check only what you changed (helper in this skill; never modifies files; exit 0 pass, 1 fail, 2 usage/missing):
```bash
.agents/skills/geos-style/scripts/check_changed_style.sh            # since merge-base with origin/develop, incl. staged/unstaged/untracked
.agents/skills/geos-style/scripts/check_changed_style.sh -r HEAD~3   # other base
.agents/skills/geos-style/scripts/check_changed_style.sh src/main/main.cpp
U=$(sed -n 's/^UNCRUSTIFY_EXECUTABLE:PATH=//p' build-DTU-release/CMakeCache.txt)
$U -c src/uncrustify.cfg --replace --no-backup <file-you-changed>   # fix one file
```
`scripts/uncrustifyChangedFiles.bash` only echoes its argument and the changed files; it does not run uncrustify.

## Code rules (CI job `check_code_rules`)
`scripts/check_code_rules.sh` (run from the repo root, ~2 s, read-only) fails on `std::vector`, `std::map`,
`std::unordered_map` followed by `<` or `(` in `.hpp/.cpp/.template` files under `src/coreComponents/{codingUtilities,
common,dataRepository,constitutive,denseLinearAlgebra,discretizationMethods,events,fieldSpecification,fileIO,
finiteElement,finiteVolume,functions,linearAlgebra,mainInterface,mesh,physicsSolvers}` (a few wrapper files excluded).
Comments count too. Use `stdVector`, `stdMap`, `stdUnorderedMap` (`common/StdContainerWrappers.hpp`), `array1d`,
`map`/`unordered_map` (`common/DataTypes.hpp`); in kernels, LvArray containers (skill `geos-kernels-portability`).

## Conventions (CodeStyle.rst)
| Item | Rule |
|---|---|
| Files | `PascalCase.hpp` / `.cpp`, one class per pair; no names differing only by case |
| Classes, types | `PascalCase`; functions, variables `camelCase`; members `m_camelCase`; namespaces lower camel |
| Header guard | `GEOS_<PATH>_<FILE>_HPP_`, e.g. `GEOS_DATAREPOSITORY_GROUP_HPP_` (`dataRepository/Group.hpp`) |
| const | east const (`real64 const & x`); const member functions unless they modify; const + non-const accessors |
| Format | Allman braces, 2 spaces, no tabs, `f( a, b )` spaces inside parentheses; uncrustify decides |
| Copyright | every source starts with the SPDX LGPL-2.1-only block: copy it from `src/main/main.cpp` |

`scripts/copyrightPrepender.py -t <dir>` only lists files; without `-t` it edits files. Its header string has a
trailing space after `Chevron`, so it flags every current file: do not use it to modify files.

## XML input formatting
- `make geosx_format_all_xml_files` installs the geosPythonPackages tools (`geosx_python_tools`, needs network) into
  `<build>/bin/format_xml`, then `scripts/formatXMLFiles.bash -g` rewrites all git-tracked XML in `src/` and
  `examples/`. Prefer formatting only the files you changed: `<build>/bin/format_xml <file.xml>` (not run here).
- `scripts/xml_formatter.py` cannot run standalone (`NameError: command_line_parsers`).
- Schema/attribute rules: skill `geos-xml-schema`.

## Circular dependencies (informational, not in CI)
`scripts/circular_dependencies.sh` greps `#include`s between core components and writes `dependency_matrix.txt` and
`circular_dependencies.txt` into the current directory. It is a substring heuristic: on `develop` it already reports
9 pairs (e.g. `constitutive & mesh`). Compare before and after your change; run it from a scratch dir with a `src`
link (it deletes the scratch dir; `2>/dev/null` hides "virtualElement: No such file"):
```bash
R=$(git rev-parse --show-toplevel); D="$R/../scratch-circ"; mkdir -p "$D" \
  && (cd "$D" && ln -sfn "$R/src" src && bash "$R/scripts/circular_dependencies.sh" 2>/dev/null | tail -12); rm -rf "$D"
```

## This machine
- uncrustify: `/home/bhos/LearningCode/thirdPartyLibs/install-DTU-release/uncrustify/bin/uncrustify` (in
  `build-DTU-release/CMakeCache.txt`).
- `develop` (= `origin/develop`) has 13 files failing uncrustify from the two latest fork commits (Thermal K-value,
  thermal poromechanics): `check_changed_style.sh -r HEAD~2` lists them. Fix them only if asked.
- Verified here: `make -n uncrustify_check`, `check_changed_style.sh` (pass, fail, untracked file, subdir-relative
  path, missing file, bad ref, missing uncrustify),
  `check_code_rules.sh` (no violations), `circular_dependencies.sh` in a scratch dir, `copyrightPrepender.py -t src/main`.
  Not run here: any `*_style` target, `geosx_format_all_xml_files`, `format_xml`.
