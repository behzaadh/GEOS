---
name: geos-physics
description: >-
  Map of the GEOS physics solvers: each family's solver classes and XML tags, primary variables, discretization,
  coupling (CoupledSolver, poromechanics, reservoir+wells, thermal), the constitutive models each needs, example
  inputs, MGR strategies and the GEOS_ENABLE_<FAMILY> toggles. Use when you ask which solver models a physics,
  where a solver lives, how two solvers couple, which preconditioner a solver picks, or which inputFiles folder to copy.
---

# GEOS physics solver map

Source: `src/coreComponents/physicsSolvers/<family>/`. User docs: `physicsSolvers/PhysicsSolvers.rst` (index),
`SolutionStrategy.rst`, `fluidFlow/docs/*.rst`, `fluidFlow/wells/docs/`, `multiphysics/docs/Poromechanics.rst`,
`solidMechanics/docs/`, `solidMechanics/contact/docs/`, `linearAlgebra/docs/LinearSolvers.rst`.
The XML tag is `catalogName()`; the authoritative list is the `SolversType` element in `schema/schema.xsd`.
To add or change a solver use skill `geos-solver-dev`; for models skill `geos-constitutive`.

## Families

| Family (folder, CMake toggle) | XML tag -> class | Unknowns | Discretization |
|---|---|---|---|
| Single-phase flow `fluidFlow/` (`GEOS_ENABLE_FLUIDFLOW`) | `SinglePhaseFVM`, `SinglePhaseProppantFVM` (typedef `SinglePhaseFVMProppant`) | cell pressure (+temperature if `isThermal`) | FVM TPFA (`TwoPointFluxApproximation`) |
| | `SinglePhaseHybridFVM` | cell + face pressure | hybrid mimetic (`HybridMimeticDiscretization`, `finiteVolume/mimeticInnerProducts/`) |
| | `SinglePhaseMixedMFD` | cell pressure + face mass flux | mixed mimetic (`coreComponents/mixedMimetic/`) |
| | `SinglePhaseReactiveTransport` | pressure + species | FVM |
| Compositional flow `fluidFlow/` | `CompositionalMultiphaseFVM` | pressure, global comp. densities (`formulationType`: `ComponentDensities`/`OverallComposition`), temperature if `isThermal` | FVM TPFA |
| | `CompositionalMultiphaseHybridFVM` | + face pressure | hybrid mimetic |
| | `ImmiscibleMultiphaseFlow` | pressure + phase saturations | FVM |
| | `ReactiveCompositionalMultiphaseOBL` | operator-based linearization | FVM |
| | `ProppantTransport` (`proppantTransport/`) | proppant concentration | FVM |
| Wells `fluidFlow/wells/` | `WellManager` with children `CompositionalMultiphaseWell` / `SinglePhaseWell` (each with constraint children, e.g. `MaximumBHPConstraint`, `InjectionVolumeRateConstraint`) | well-element pressure, comp. densities, connection rate (+temperature) | 1D segments (`WellElementSubRegion`) |
| Solid mechanics `solidMechanics/` (`GEOS_ENABLE_SOLIDMECHANICS`) | `SolidMechanicsLagrangianFEM` (`timeIntegrationOption`: `QuasiStatic`, `ImplicitDynamic`, `ExplicitDynamic`) | nodal displacement | FEM (`finiteElement/`; VEM via `FiniteElementSpace useVirtualElements`) |
| | `SolidMechanics_MPM` (`SolidMechanicsMPM`) | particle/grid | MPM |
| Contact `solidMechanics/contact/` | `SolidMechanicsLagrangeContact`, `SolidMechanicsLagrangeContactBubbleStab`, `SolidMechanicsAugmentedLagrangianContact`, `SolidMechanicsEmbeddedFractures` | + tractions / jumps | FEM + Lagrange multipliers or EFEM |
| Fracture generation `surfaceGeneration/` | `SurfaceGenerator`, `EmbeddedSurfaceGenerator` | topology change | |
| Wave propagation `wavePropagation/{sem,dg}` | `AcousticSEM`, `AcousticFirstOrderSEM`, `AcousticVTISEM`, `ElasticSEM`, `ElasticFirstOrderSEM`, `AcousticElasticSEM`, `AcousticDG` | pressure / displacement (explicit) | spectral elements, DG |
| Induced seismicity `inducedSeismicity/` | `SeismicityRate`, `ImplicitQuasiDynamicEQ`, `ExplicitQuasiDynamicEQ`, `ImplicitSpringSlider`, `ExplicitSpringSlider` | slip rate, state | rate-and-state |
| Simple PDE `simplePDE/` | `LaplaceFEM`, `PhaseFieldDamageFEM` | scalar / damage | FEM |

## Coupled solvers (`multiphysics/`, `GEOS_ENABLE_MULTIPHYSICS`)

All derive from `CoupledSolver< SOLVERS... >` (`multiphysics/CoupledSolver.hpp`). Each sub-solver is named by an
attribute `<prefix>SolverName`, prefix from `coupledSolverAttributePrefix()`: `flowSolverName`, `solidSolverName`,
`wellSolverName`, `damageSolverName`, `poromechanicsSolverName`, `reservoirAndWellsSolverName`.
`NonlinearSolverParameters couplingType="FullyImplicit|Sequential"` picks
`fullyCoupledSolverStep` or `sequentiallyCoupledSolverStep` (fixed-stress for poromechanics).
Composite tags are built by `catalogName()`: `<Inner>` + `Reservoir` or `<Inner>` + `Poromechanics`.

| XML tag | Class (template) | Couples |
|---|---|---|
| `SinglePhasePoromechanics`, `MultiphasePoromechanics` | `SinglePhasePoromechanics<>`, `MultiphasePoromechanics<>` : `PoromechanicsSolver` | flow + `SolidMechanicsLagrangianFEM`; `isThermal`, `stabilizationType` (`None`/`Global`/`Local`) |
| `SinglePhaseReservoir`, `CompositionalMultiphaseReservoir` | `SinglePhaseReservoirAndWells<>`, `CompositionalMultiphaseReservoirAndWells<>` : `CoupledReservoirAndWellsBase` | flow + `WellManager` |
| `SinglePhasePoromechanicsReservoir`, `MultiphasePoromechanicsReservoir` | `*ReservoirAndWells< *Poromechanics<> >` | wells around a poromechanics solver (`poromechanicsSolverName`, `wellSolverName`) |
| `SinglePhaseReservoirPoromechanics`, `CompositionalMultiphaseReservoirPoromechanics` | `*Poromechanics< *ReservoirAndWells<> >` | poromechanics whose flow is reservoir+wells (`solidSolverName`, `reservoirAndWellsSolverName`) |
| `*PoromechanicsConformingFractures[ALM]`, `*ReservoirPoromechanicsConformingFractures[ALM]`, `SinglePhasePoromechanicsConformingFracturesReservoir`, `SinglePhasePoromechanicsEmbeddedFractures` | contact variants | poromechanics + fractures |
| `Hydrofracture`, `PhaseFieldFracture`, `PhaseFieldPoromechanics`, `FlowProppantTransport`, `OneWayCoupledFractureFlowContactMechanics` | | fracturing |

Initialization tasks (`<Tasks>`, see `multiphysics/docs/Initialization.rst`): `<CoupledTag>Initialization`, e.g.
`SinglePhasePoromechanicsInitialization`, `CompositionalMultiphaseReservoirPoromechanicsInitialization`,
`SolidMechanicsLagrangianFEMInitialization`. Thermal is a flag (`isThermal`), not a separate tag; wells may stay
isothermal (`WellManager isThermal="0"`) with a thermal reservoir (developer commit `b06bb6e`). Thermal multiphase
poromechanics with wells (both tag orders) selects MGR `ThermalMultiphasePoromechanicsReservoirFVM` (commit `0c2dc2e`).

## Constitutive models needed

Flow solvers find models in each region's `materialList` via `setConstitutiveName< T >` (e.g.
`CompositionalMultiphaseBase.cpp`). Required bases:

| Solver | Models (base class) |
|---|---|
| Single-phase | `SingleFluidBase`, `CoupledSolidBase` (porosity + solid), `PermeabilityBase`; thermal: `SinglePhaseThermalConductivityBase`, `SolidInternalEnergy` |
| Compositional | `MultiFluidBase`, `RelativePermeabilityBase`, `CoupledSolidBase`, `PermeabilityBase`; optional `CapillaryPressureBase`, `DiffusionBase`, `DispersionBase`; thermal: `MultiPhaseThermalConductivityBase`, `SolidInternalEnergy` |
| Solid mechanics | `SolidBase` (elastic, plastic, damage...) |
| Poromechanics | `PorousSolid< ... >` (`porousMaterialNames`) + flow models |
| Contact | `FrictionBase` (`constitutive/contact/`) |

## Example inputs (`inputFiles/`)

`singlePhaseFlow`, `singlePhaseWell`, `compositionalMultiphaseFlow`, `compositionalMultiphaseWell`
(e.g. `dome_kvalue_base.xml`: `CompositionalMultiphaseReservoir` + `CompositionalMultiphaseFVM` + `WellManager`),
`thermalMultiphaseFlow`, `immiscibleMultiphaseFlow`, `singlePhaseReactiveTransport`, `proppant`, `solidMechanics`,
`lagrangianContactMechanics`, `efemFractureMechanics`, `poromechanics`, `poromechanicsFractures`, `thermoPoromechanics`,
`thermoPoromechanicsFractures`, `hydraulicFracturing`, `surfaceGeneration`, `phaseField`, `wavePropagation`,
`inducedSeismicity`, `simplePDE`, `materialPointMethod`, `wellbore`, `multiscalePreconditioner`. Integration tests
in C++ with inline XML: `src/coreComponents/integrationTests/{fluidFlowTests,wellsTests,...}`.
Run them with skill `geos-run-case`; ATS tests with `geos-integrated-tests`.

## Linear solvers and MGR

`LinearSolverParameters` (`physicsSolvers/LinearSolverParameters.cpp`, enums in
`linearAlgebra/utilities/LinearSolverParameters.hpp`): `solverType` = `direct`, `cg`, `gmres`, `fgmres`,
`bicgstab`, `richardson`, `preconditioner`; `preconditionerType` = `none`, `jacobi`, `l1jacobi`, `fgs`, `sgs`,
`l1sgs`, `chebyshev`, `iluk`, `ilut`, `ick`, `ict`, `amg`, `mgr`, `block`, `direct`, `bgs`, `multiscale`.

With `mgr` the solver picks the strategy in code (`mgr.strategy = LinearSolverParameters::MGR::StrategyType::...`),
not in XML: single solvers in their constructor or `initializePreSubGroups`; coupled solvers in `setMGRStrategy()`,
called from `postInputInitialization` (`PoromechanicsSolver`, `CoupledReservoirAndWellsBase`). Strategies, one header each in
`linearAlgebra/interfaces/hypre/mgrStrategies/`:

| Area | Strategies |
|---|---|
| Single-phase | `SinglePhaseReservoirFVM`, `ThermalSinglePhaseReservoirFVM`, `SinglePhaseHybridFVM`, `SinglePhaseMixedMFD`, `SinglePhaseReservoirHybridFVM` |
| SP poromechanics | `SinglePhasePoromechanics`, `ThermalSinglePhasePoromechanics`, `HybridSinglePhasePoromechanics`, `SinglePhasePoromechanicsEmbeddedFractures`, `SinglePhasePoromechanicsConformingFractures`, `SinglePhasePoromechanicsConformingFracturesALM`, `SinglePhasePoromechanicsConformingFracturesALMReservoirFVM`, `SinglePhasePoromechanicsReservoirFVM`, `ThermalSinglePhasePoromechanicsReservoirFVM` |
| Compositional | `CompositionalMultiphaseFVM`, `CompositionalMultiphaseHybridFVM`, `CompositionalMultiphaseReservoirFVM`, `CompositionalMultiphaseReservoirHybridFVM`, `ThermalCompositionalMultiphaseFVM`, `ThermalCompositionalMultiphaseReservoirFVM`, `ImmiscibleMultiphaseFVM`, `ReactiveCompositionalMultiphaseOBL` |
| MP poromechanics | `MultiphasePoromechanics`, `MultiphasePoromechanicsReservoirFVM`, `ThermalMultiphasePoromechanics`, `ThermalMultiphasePoromechanicsReservoirFVM` |
| Mechanics | `Hydrofracture`, `LagrangianContactMechanics`, `AugmentedLagrangianContactMechanics`, `LagrangianContactMechanicsBubbleStabilization`, `SolidMechanicsEmbeddedFractures` |

Strategy is dispatched in `interfaces/hypre/HypreMGR.cpp` (`setStrategy< ... >`) and, with hypredrive,
`interfaces/hypre/hypredrive.cpp`. Adding one: see skill `geos-solver-dev`.

## Build toggles

`src/cmake/GeosOptions.cmake`: `GEOS_ENABLE_FLUIDFLOW`, `GEOS_ENABLE_INDUCEDSEISMICITY`, `GEOS_ENABLE_MULTIPHYSICS`,
`GEOS_ENABLE_SIMPLEPDE`, `GEOS_ENABLE_SOLIDMECHANICS`, `GEOS_ENABLE_SURFACEGENERATION`, `GEOS_ENABLE_WAVEPROPAGATION`
(all `ON`); used in `physicsSolvers/CMakeLists.txt`. Set in a host-config (skill
`geos-build`); a disabled family's tags vanish from the schema.
