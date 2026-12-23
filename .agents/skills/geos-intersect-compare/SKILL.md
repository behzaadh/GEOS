---
name: geos-intersect-compare
description: >-
  The developer's local, git-ignored workflow in localTests/ for comparing GEOS with Intersect (IX) / Eclipse:
  case folders, Intersect inputs and results, geos_to_intersect.py (GEOS VTU + well CSV -> IX binary
  UNRST/SMSPEC so both open side by side), intersect_to_geos_vtu.py (IX RESQML grid -> GEOS VTU), the helper
  scripts, manuals and the python venv. Use when you "compare with Intersect/Eclipse/IX", convert GEOS results
  for IX, build a GEOS mesh from an IX case, or work in a localTests case.
---

# Compare GEOS with Intersect (localTests)

Everything here is **local to this machine**: `localTests/` (about 2 GB) is git-ignored (`/localTests*/` in
`.gitignore`), not on any remote, and belongs to the developer (`AGENTS.md`). Never commit, move or delete it;
write conversion tests to a scratch copy. Run GEOS cases with `geos-run-case` (they can take hours).

## Layout (`localTests/`)
| Path | What |
|---|---|
| `CLEAN_CASE/` | Intersect field case: `.afi` (case), `*.ixf` (fluids, rocks, wells, completions, ...), RESQML grid/properties `*.epc` + `*.h5`, `*_TRAJECTORY.csv` |
| `CLEAN_CASE_GEOS/` | `intersect_to_geos_vtu.py` and `CLEAN_CASE.vtu` (its docstring example converts `../CLEAN_CASE`) |
| `HE_1D_3Comp_NoStress_Well/` | the complete 1D thermal 3-component + well comparison (below) |
| `HE_3Comp_OverP_Well_Plastic/`, `HE_3Comp_Thermal_OverP_Well_Plastic/` | GEOS XML + `Include/` only, no results yet |
| `HE_3Comp_Thermal_Well_NoStress_OverP/` (and `_old/`) | GEOS XML, `Include/`, logs `*.PRT`, statistics and well CSVs, `wellPressureHistory_*.hdf5` |
| `geos_to_intersect.py` | shared converter GEOS -> IX results |
| `Manuals/` | `EclipseTechnicalDescription.pdf`, `FileFormatsReferenceManual.pdf`, `IntersectTechnicalDescription.pdf`, `IntersectUserGuide.pdf` |
| `Chalk model manuals/` | papers/manuals on chalk constitutive models (VISAGE, Reservoir Geomechanics, ...) |

A GEOS case folder: `<case>.xml` + `Include/` (`constitutiveFile.xml`, `elementRegionFile.xml`,
`fieldSpecificationsFile.xml`, `functionFile.xml`, `Mesh/*.vtu`, `PVT/kv_*.txt` K-value tables, `Table/`);
`*.PRT` here are GEOS logs (redirected stdout), not IX print files. In `HE_1D_3Comp_NoStress_Well/`:
`1D_3COMP_THERMAL/` = IX run (`.afi`, `.ixf`, binary `UNRST/RSSPEC/SMSPEC/UNSMRY/INIT/INSPEC`, `.GSG`, grid_results CSVs),
`1D_3COMP_THERMAL_FORMATTED/` = formatted copy (`FUNRST`, `FSMSPEC`, ...), `1D_3COMP_THERMAL_GEOS/` = converter output,
`vtkHE_1D_3Comp_NoStress_Well(.pvd)` GEOS VTK, `compositionalMultiphaseWell_rates/Inj_Well_Controls.csv`, `csv_results/`.

## geos_to_intersect.py
Copies the IX case folder with identical inputs, renames the case to the output folder name, and regenerates only
`<name>.UNRST/.RSSPEC/.UNSMRY/.SMSPEC` from GEOS, so IX/Petrel tools show GEOS results on the IX grid.
```bash
cd localTests/<GEOS case>                       # writes <GEOS case>/<ix folder>_GEOS unless -o
$PY ../geos_to_intersect.py <case>.xml <ix folder>/ [-o OUT] [--overwrite] [--ix-grid G.EGRID|.vtu] \
    [--time-tol-days 0.5] [--time-offset-days 0] [--match-tol 0.05] [--neighbours 8]
```
- GEOS side needs: the `.pvd` next to the XML (from `<VTK name=...>`), `CellElementRegion` arrays pressure,
  temperature, `phaseVolumeFraction`, `elementCenter` (others optional: viscosity, density, relperm, pc,
  compositions, porosity), and `<well>.csv` from `writeCSV="1"` for well vectors. A fluid with `componentNames` and
  `phaseNames`; phases must map to oil/gas/water (`liquid`, `vapour`, `aqueous` accepted).
- IX side needs exactly one `*.UNRST` plus `.RSSPEC .SMSPEC .UNSMRY .INIT .INSPEC`; cell centres from `.EGRID`, `.GSG` or `--ix-grid`.
- Cell matching: by x,y,z centres after picking the y/z sign convention; within `match-tol` x cell spacing = same
  cell, otherwise interpolated (linear in 1D, inverse-distance with `--neighbours` in 3D) and reported.
- Units written: bar, degC, cP. Omitted, not faked: `RS`, `RV`, `BGAS`, `BOIL`, region/in-place/group vectors.
- Ends with a self-check (finite values, RSSPEC pointers) and a GEOS-vs-IX min..max table for PRESSURE, TEMP,
  SOIL, SWAT, SGAS; log in `<out>/geos_to_intersect.log`. `--overwrite` only deletes folders ending in `_GEOS`.

## Other helpers
| Script | Does | Needs |
|---|---|---|
| `CLEAN_CASE_GEOS/intersect_to_geos_vtu.py <.afi\|folder\|files> -o X.vtu` | RESQML IJK grid + properties -> GEOS `VTKMesh` VTU, SI units, `PERM`, `PORO_NTG`, I/J/K indices, inactive/pinched cells removed; `.ixf` property edits not applied | numpy, h5py |
| `HE_1D_3Comp_NoStress_Well/export_pvd_to_csv.py [region]` | one CSV per PVD step into `csv_results/` (writes into the case) | numpy, vtk, **pandas** |
| `HE_1D_3Comp_NoStress_Well/Include/Table/create_GEOS_input_box.py --csv F` | Petrel CSV -> headerless GEOS table files | stdlib |
IX/Eclipse file formats: `Manuals/FileFormatsReferenceManual.pdf`. Judging agreement: `geos-verify`.

## This machine
- `~/.venvs/geos-tools` holds numpy 2.5.4, vtk 9.7.1, h5py 3.16.0, matplotlib (no pandas, no lxml), installed for
  Python 3.12, but its `bin/python` links to `/usr/bin/python3`, which is now 3.14: `~/.venvs/geos-tools/bin/python`
  fails with `No module named 'numpy'`. Working interpreter (checked 2026-12-17):
  ```bash
  PY="env PYTHONPATH=$HOME/.venvs/geos-tools/lib/python3.12/site-packages /usr/bin/python3.12 -B"
  $PY localTests/geos_to_intersect.py --help
  ```
  Tell the developer before recreating the venv. `-B` avoids writing `__pycache__` into `localTests/`.
- Converting a scratch copy of `HE_1D_3Comp_NoStress_Well` took <1 s: 200/200 cells matched, 34 restart steps,
  429 of 809 summary vectors written, 6 warnings (RS/RV/BGAS/BOIL omitted, positive water pc, summary times interpolated).
