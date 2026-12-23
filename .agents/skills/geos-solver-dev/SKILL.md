---
name: geos-solver-dev
description: >-
  How to add or change a GEOS physics solver: PhysicsSolverBase virtuals and the Newton loop, DofManager and
  matrix/vector types, kernel files and generated kernel instantiations (kernelSpecs.json + .cpp.template),
  Jacobian derivative conventions, residual norms, registration, fields, XML keys, log levels, well coupling, MGR
  hooks, and the done checklist. Use when you add a solver, change assembly/residual/Jacobian/Newton code, add a
  solver input attribute or field, couple wells, or add an MGR strategy.
---

# Developing a physics solver

Read first: `src/docs/sphinx/developerGuide/KeyComponents/AddingNewSolver.rst` (walks through `LaplaceFEM` in
`physicsSolvers/simplePDE/`), `physicsSolvers/SolutionStrategy.rst`, `linearAlgebra/docs/DofManager.rst`,
`finiteElement/kernelInterface/kernelInterface.rst`. Solver map: skill `geos-physics`. Data repository, fields,
lifecycle: `geos-core`. Kernel portability rules: `geos-kernels-portability`. Models: `geos-constitutive`.

## The Newton loop (`physicsSolvers/PhysicsSolverBase.{hpp,cpp}`)

`execute` -> `solverStep` -> `nonlinearImplicitStep` (or `explicitStep`) -> `solveNonlinearSystem`, with dt cuts
on failure. Override, in call order:

| Virtual | Job |
|---|---|
| `registerDataOnMesh( meshBodies )` | `registerField< fields::... >( getName() )` on target sub-regions |
| `postInputInitialization()`, `initializePreSubGroups()` | Validate input, set MGR strategy (coupled: `setMGRStrategy()`), find constitutive names |
| `setConstitutiveNames( subRegion )` | `setConstitutiveName< MultiFluidBase >( subRegion, key, "..." )` |
| `implicitStepSetup( time_n, dt, domain )` | Save `_n` fields, update state at the start of the step |
| `setupDofs( domain, dofManager )` | `dofManager.addField( key, FieldLocation::Elem, numDof, getMeshTargets() )`; TPFA coupling `addCoupling( key, fluxApprox )`, FEM/other `addCoupling( key, key, DofManager::Connector::Elem )` |
| `setupSystem(...)`, `setSparsityPattern(...)` | Usually inherited; coupled solvers add coupling blocks |
| `assembleSystem( time, dt, domain, dofManager, localMatrix, localRhs )` | Launch accumulation and flux kernels |
| `applyBoundaryConditions(...)` | Dirichlet, source flux, aquifers (`FieldSpecificationManager`) |
| `calculateResidualNorm(...)` | Returns the norm compared with `newtonTol` |
| `solveLinearSystem(...)` | Inherited (uses `LinearSolverParameters`) |
| `checkSystemSolution`, `scalingForSystemSolution` | Reject/limit updates (e.g. `maxCompFractionChange`) |
| `applySystemSolution( dofManager, localSolution, scalingFactor, dt, domain )` | `dofManager.addVectorToField(...)`, then sync ghosts |
| `updateState( domain )` | Re-evaluate constitutive models and derived fields |
| `resetStateToBeginningOfStep( domain )` | Restore `_n` values after a failed step |
| `implicitStepComplete( time, dt, domain )` | Copy state to `_n`, save converged values, statistics |

Members: `m_dofManager`, `m_localMatrix` (`CRSMatrix< real64, globalIndex >`), `m_matrix` (`ParallelMatrix`),
`m_rhs`, `m_solution` (`ParallelVector`). Kernels write through `CRSMatrixView< real64, globalIndex const >` and
`arrayView1d< real64 >` with `localRow = dofNumber - rankOffset` (`dofManager.rankOffset()`).

## Kernels

Layout per family: `physicsSolvers/<family>/kernels/<sub>/` (e.g. `fluidFlow/kernels/compositional/`:
`AccumulationKernel.hpp`, `FluxComputeKernel.hpp`, `ThermalFluxComputeKernel.hpp`, `ResidualNormKernel.hpp`,
`SolutionCheckKernel.hpp`, `FluidUpdateKernel.hpp`...). Pattern: a kernel class with `StackVariables`
(`localRow`, `localJacobian[numEqn][numDof]`), `setup`, `computeAccumulation`/`computeFlux`, `complete`, and a static
`launch< POLICY >( ... )` that runs `forAll`. A `*KernelFactory` builds it from solver data.

- Compile-time sizes: dispatch runtime counts with `KernelLaunchSelectors.hpp`
  (`physicsSolvers/KernelLaunchSelectors.hpp`: `kernelLaunchSelectorCompSwitch`, `kernelLaunchSelectorCompThermSwitch`,
  `kernelLaunchSelectorThermalSwitch`; compositional wrappers in `kernels/compositional/KernelLaunchSelectors.hpp`).
- Constitutive type dispatch: `constitutiveUpdatePassThru` / `MultiFluidSelector` (skill `geos-constitutive`).
- FEM solvers use `finiteElement/kernelInterface/` (`ImplicitKernelBase`, `SparsityKernelBase`) and
  `finiteElement::regionBasedKernelApplication` (skill `geos-kernels-portability`).
- Generated instantiations: heavy templates (fluid type x component count) are compiled from
  `<Name>.cpp.template` files (next to the family `CMakeLists.txt` or in `kernels/`) listed in `kernelTemplateFileList`
  of the family `CMakeLists.txt`, expanded by `generateKernels(...)` (`src/cmake/GeosxMacros.cmake`) from
  `kernelSpecs.json` (`fluidFlow/`, `solidMechanics/`, `multiphysics/`, `constitutiveDrivers/`). Placeholders such as
  `@FLUID_TYPE@`, `@NCOMP@`, `@NAME@` (flow) or `@SUBREGION_TYPE@`, `@CONSTITUTIVE_TYPE@`, `@FE_TYPE@` (mechanics) are
  substituted; NCOMP is expanded at configure time up to `GEOS_MAX_FLUID_COMPONENTS` (`GeosComponentOptions.cmake`,
  3..20), limited per fluid by `NCOMP_BOUNDS`. A new fluid type must be added to every relevant `FLUID_TYPE` list (and
  `NCOMP_BOUNDS` if its component count is bounded) or you get undefined symbols at link time (commit `b06bb6e` added
  the K-value thermal fluids to both `fluidFlow/` and `constitutiveDrivers/` JSON files).
  After editing a `kernelSpecs.json`, re-run `cmake .` in the build dir: the JSON is not a configure dependency.

## Jacobian conventions

- Derivative arrays carry the derivative index last: `dPhaseDens[ip][Deriv::dP]`, `[Deriv::dT]`, `[Deriv::dC + ic]`
  with `using Deriv = constitutive::multifluid::DerivativeOffset;` (`dP=0`, `dT=1`, `dC=2`; `Layouts.hpp`).
  Fluid derivatives are w.r.t. component fractions; convert to component densities with `applyChainRule(...)`
  (`codingUtilities/Utilities.hpp`) and `dCompFrac_dCompDens`.
- Local names: `d<Quantity>_d<Var>`, e.g. `dPoreVolume_dPres`, `dCompAmount_dC`, `dPhaseAmount_dP`.
- Column order in `localJacobian`: pressure, then components, then temperature (compositional;
  see `AccumulationKernel.hpp` and `ThermalAccumulationKernel.hpp`).
- Multi-column outputs must be arrays of the right shape: commit `0c2dc2e` fixed
  `ThermalMultiphasePoromechanics.hpp` by declaring `real64 dEnergyIncrement_dComponents[1][maxNumComponents]{}`
  so `BilinearFormUtilities::compute` fills every component column; it also replaced `=` by `+=` for phase sums in
  `wells/kernels/PerforationFluxKernels.hpp`. Accumulate over phases; never overwrite.
- Verify with finite differences: `integrationTests/fluidFlowTests/testCompFlowUtils.hpp` (`fillNumericalJacobian`,
  `testCompositionNumericalDerivatives`) and `TEST_F( ..., jacobianNumericalCheck_flux )` in
  `testThermalKValueCompMultiphaseFlow.cpp`.

## Residual norms

`NonlinearSolverParameters normType` = `Linfinity` | `L2` (`physicsSolverBaseKernels::NormType`,
`PhysicsSolverBaseKernels.hpp`: `ResidualNormKernelBase`, `LinfResidualNormHelper`, `L2ResidualNormHelper`).
Each family has a `ResidualNormKernel` (and thermal one) that normalizes by a reference (pore volume, energy).
Log with `GEOS_LOG_LEVEL_RANK_0( logInfo::ResidualNorm, ... )`.

## Registration, fields, inputs, logs

- Catalog: `static string catalogName() { return "MySolver"; }`, `getCatalogName()` override, and in the `.cpp`
  `REGISTER_CATALOG_ENTRY( PhysicsSolverBase, MySolver, string const &, Group * const )`; add the files to
  `<family>Solvers_headers` / `<family>Solvers_sources` in the family `CMakeLists.txt` (e.g. `fluidFlowSolvers_sources`).
  Templated coupled solvers instantiate explicitly (`template class MultiphasePoromechanics<>;`) and register a
  `typedef` of each instantiation.
- Fields: `DECLARE_FIELD` in `<Family>Fields.hpp` (skill `geos-core`).
- Inputs: key in `viewKeyStruct` + `registerWrapper( ... ).setApplyDefaultValue(...).setInputFlag(...).setDescription(...)`
  in the constructor (pattern in skill `geos-core`), then regenerate the schema (skill `geos-xml-schema`).
- Log levels: struct in the family `LogLevelsInfo.hpp` (e.g. `fluidFlow/LogLevelsInfo.hpp`: `CFL`, `Crossflow`;
  `wells/LogLevelsInfo.hpp`: `WellControl`), `addLogLevel< logInfo::X >()` in the constructor.

## Wells and coupling

`CoupledReservoirAndWellsBase< RESERVOIR_SOLVER, WellManager >` (`multiphysics/`) adds perforation coupling:
override `addCouplingSparsityPattern` and `assembleCouplingTerms` (see `CompositionalMultiphaseReservoirAndWells.cpp`,
`SinglePhaseReservoirAndWells.cpp`), kernels in `CoupledReservoirAndWellKernels.hpp`,
`CoupledReservoirAndSinglePhaseWellKernels.hpp`, and `fluidFlow/wells/kernels/PerforationFluxKernels.hpp`.
Well equations/constraints: `fluidFlow/wells/` (`CompositionalMultiphaseWell`, `WellControls`,
`Well*Constraint`, `WellSolverBase`). Generic coupling: `CoupledSolver` (`fullyCoupledSolverStep`,
`sequentiallyCoupledSolverStep`, `mapSolutionBetweenSolvers`).

### Thermal compositional wells (`isThermal="1"`) pitfalls
- **Keep `isThermal="0"` isolated:** With `WellManager isThermal="0"`, wells have no temperature DOF and keep fixed
  injection temperature at perforations while the reservoir can still be thermal. Gate thermal-well fixes strictly on
  `isThermal()` / `m_isThermal` / `m_assembleWellEnergy` and leave shared isothermal well paths unchanged.
- **Scale `(P, C, Q, T)` consistently:** Never damp well `temperature` with a separate local `temperatureScalingFactor`
  while applying a different global `scalingFactor` to `pressure`, `globalCompDensity`, and `connectionRate`. In dead-end
  or crossflow-blocked segments (`enableCrossflow="0"`, `perfRate = 0`), `(dC, dT)` are tightly coupled through `VOL`;
  asymmetric damping breaks the Newton tangent and wipes all component densities to `0.0`.
- **Guard against `m_minScalingFactor` clamping & missing base checks:** `SolutionCheckKernel` does not reject
  `totalDens <= 0` when chopping is enabled, and `ThermalSolutionCheckKernel` does not override `compute()` (so
  `newTemp < 273.15 K` is not enforced there). In `CompositionalMultiphaseWell::checkWellSystemSolution` (gated on
  `m_isThermal && isWellOpen()`, skipping `CLOSED` segments and shut wells which have `P = 0, C = 0`), explicitly
  reject non-positive/non-finite pressure, zero/non-finite post-chop total density, `newTemp < 273.15 K`, or clamped
  temperature jumps exceeding `m_maxRelativeTempChange` / `m_maxAbsoluteTempChange` (with a `1 + 1e-12` rounding
  tolerance). In `scalingForLocalSystemSolution`, cap negative `dT` to `0.5 * (T - 273.15 K)` (default
  `m_maxRelativeTempChange = 0.5` otherwise scales large negative `dT` below `273.15 K`) and cap negative total
  component-density updates to `0.5 * prevTotalDens` (default `m_maxCompFracChange = 1.0` otherwise scales a
  single-component pure-CO2 segment straight to `newTotalDens == 0` and triggers false `Solution check failed` cuts).
- **Shut-to-open thermal well rate initialization:** `RateInitializationKernel` multiplies `constraintVal` by *reservoir*
  `totalDens`/`phaseDens` even when `useSurfaceConditions="1"`, overshooting initial `connRate` by ~60–500x when a shut
  injector opens (causing `Rwell ~ 100–500` on iter 0 and Newton divergence). For `isThermal() && useSurfaceConditions()`,
  `CompositionalMultiphaseWell::initializeWell` instead computes `initConnRate` from `getMultiFluidSeparator()` on the
  top-element rank and broadcasts it across ranks.
- **Avoid pure-CO2 Peng-Robinson spinodal crossings in thermal wells:** With `KValueFlashModel` (`kv_CO2_vapour > 1`) and
  `CompositionalDensity`/`CompositionalEnthalpy` (`SelectedRoot::MAXIMUM` for `VAPOUR`, matching IX
  `EQUATION_OF_STATE_PHASE`), pure CO2 below `(Pc = 7.39 MPa, Tc = 304.2 K)` has a discontinuous 1-root liquid ↔ 3-root
  vapor jump and `dZ/dP -> inf` at the spinodal. Because GEOS thermal wells have no wellbore-to-rock heat conduction,
  keeping an injector open on a tiny trickle during depletion creates an adiabatic dead leg that cools straight into that
  spinodal; keep injectors shut (`rate = 0` or `status = 0`) during depletion, and avoid ramping `Inj_temperature` slowly
  through `300–304 K` while injector BHP is below `7.4 MPa`.
- **Consistent well residual norms:** In `WellManager::calculateResidualNorm`, a shut well must not zero out the norms
  of open wells visited before it. This is fixed for `isThermal="1"` only; the `else if( !isThermal() )` branch still
  resets the norm for `isThermal="0"` (known bug, kept until a separate agreed fix). In
  `ThermalCompositionalMultiphaseWellKernels::ResidualNormKernel`, `ENERGYBAL` is normalized by
  `max(|storage energy|, massFlowScale * |h_mix|)`, where `massFlowScale = max(dt * |m_connRate_n|, constraint mass scale)`
  and the constraint mass scale is the one `MASSBAL` uses (`dt * |constraintValue| * density`; `MASSBAL` itself uses
  `max(constraint mass scale, V * rho)` and no `m_connRate_n`). Normalizing by storage energy or lagged `m_connRate_n`
  alone under-normalizes `ENERGYBAL` on large scheduled rate ramps and makes line search reject good Newton steps.
  Caveat: for producers the constraint mass scale is surface rate times *reservoir* density, which overstates gas mass
  flow by roughly the gas expansion factor, so the well mass and energy tolerances are looser than `newtonTol` suggests.
- **Top-injector Dirichlet BC & derivatives:** Top injector element (`!isProducer && globalWellElementIndex == 0`)
  enforces `T_top - T_inj(time) = 0` on `ENERGYBAL`: skip well-side energy fluxes into that row (both
  `FaceBasedAssemblyKernel` and perforation flux), normalize that row by `|T_inj|`, keep `d(mass, vol)/dT` in other
  rows, and keep reservoir-side `d(R_res_energy)/d(T_well)` (`skipWellSideTempDeriv = (ke == TAG::WELL && !m_assembleWellEnergy)`).
  Always zero `dTotalMassDens_dT` before phase accumulation in `TotalMassDensityKernel::compute`.

## Adding an MGR strategy (commit `0c2dc2e` touched exactly these)

1. Header `linearAlgebra/interfaces/hypre/mgrStrategies/<Name>.hpp`: class deriving `MGRStrategyBase< nLevels >`,
   labels per level, `m_levelFRelaxType[...]`, `setup(...)`. Add it to the headers in `linearAlgebra/CMakeLists.txt`.
2. Enum value (lowerCamel, e.g. `thermalMultiphasePoromechanicsReservoirFVM`) + string in `MGR::StrategyType` /
   `ENUM_STRINGS` (`linearAlgebra/utilities/LinearSolverParameters.hpp`).
3. `#include` + `case ...: setStrategy< Name >( ... )` in `HypreMGR.cpp` (`createMGR`); in `hypredrive.cpp` the include,
   `GEOS_HYPREDRIVE_MGR_CASE( enumName, Name )` and the label helpers (`strategyUses*Label`, `getSpecialization`);
   test in `linearAlgebra/unitTests/testHypredrive.cpp`.
4. Select it in the solver: `linearSolverParameters.mgr.strategy = ...` (single solver: constructor or
   `initializePreSubGroups`; coupled: `setMGRStrategy()`, e.g. `MultiphasePoromechanics.cpp`,
   `CompositionalMultiphaseReservoirAndWells.cpp`). DOF ordering in `setupDofs` must match the strategy labels.

## Worked example: commit `b06bb6e` (thermal K-value flow + wells)

Constitutive: `constitutive/fluid/multifluid/compositional/**`, `MultiFluidSelector.hpp`, unit tests in
`constitutive/unitTests/`. Solver: `fluidFlow/kernelSpecs.json`, `kernels/compositional/ThermalSolutionCheckKernel.hpp`,
`GlobalComponentFractionKernel.hpp`. Wells: `wells/CompositionalMultiphaseWell.cpp`, `WellManager.hpp`,
`WellInjectionConstraint.*`, `wells/kernels/*`. Coupling: `multiphysics/CoupledReservoirAndWellKernels.hpp`,
`CompositionalMultiphaseReservoirAndWells.cpp`. MGR: `mgrStrategies/ThermalCompositionalMultiphaseReservoirFVM.hpp`,
`hypredrive.cpp`, `linearAlgebra/unitTests/testHypredrive.cpp`. Tests: `integrationTests/fluidFlowTests/`,
`integrationTests/wellsTests/` (+ their `CMakeLists.txt`). Schema: `schema/schema.xsd`. Docs:
`constitutive/docs/compositional/*.rst`, `fileIO/doc/LogCsvOutputs.rst`.

## Checklist before saying done

- [ ] Builds (skill `geos-build`; target only); unit/integration tests for the Jacobian (skill `geos-unit-test`).
- [ ] An `inputFiles/<physics>/*.xml` case + `.ats` entry for new features (skill `geos-integrated-tests`);
      changed results need rebaselining and a `BASELINE_NOTES.md` entry with the `.integrated_tests.yaml` change.
- [ ] Schema regenerated for new/renamed attributes (skill `geos-xml-schema`); RST docs updated (skill `geos-docs`).
- [ ] Code rules and uncrustify (skill `geos-style`); kernels follow `geos-kernels-portability`.
- [ ] Evidence collected per skill `geos-verify`.
