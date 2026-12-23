---
name: geos-constitutive
description: >-
  GEOS constitutive models (src/coreComponents/constitutive): ConstitutiveBase and the KernelWrapper/update pattern,
  type dispatch via constitutiveUpdatePassThru and ConstitutivePassThru lists, multiphase/single-phase fluids
  (CO2-brine, black oil, compositional/K-value, thermal), relperm, capillary pressure, permeability, porosity, solids,
  thermal conductivity, contact, table-based models, derivative layouts, unit tests and constitutive drivers.
  Use when you add or change a model, its XML inputs or derivatives, or test a model standalone (PVTDriver etc.).
---

# Constitutive models

Read: `constitutive/docs/constitutiveDeveloperGuide.rst` (design), `constitutive/docs/*.rst` (each model),
`constitutive/docs/compositional/*.rst` (`Models.rst`, `KValueFlash.rst`, `Density.rst`, `Enthalpy.rst`,
`Viscosity.rst`), `constitutive/docs/solid/*.rst`, `constitutiveDrivers/docs/*.rst`. Which solver needs which base
class: skill `geos-physics`. Kernel rules: skill `geos-kernels-portability`.

## Pattern

| Piece | Where / name |
|---|---|
| Base | `ConstitutiveBase` (a `Group`, catalogued with `REGISTER_CATALOG_ENTRY( ConstitutiveBase, X, string const &, Group * const )`) |
| Owner | `ConstitutiveManager` under `DomainPartition`; regions list models in `materialList`; each sub-region gets a clone (`deliverClone`) sized by `allocateConstitutiveData( parent, numQuadraturePoints )` |
| Data | `array2d/3d...` members, first index element `k`, second quadrature point `q`; registered with `registerField< fields::... >( &m_x )` (e.g. `MultiFluidBase.cpp`) |
| Device view | `using KernelWrapper = XUpdate;` + `KernelWrapper createKernelWrapper()` returning a small class holding `ArrayView`s with `GEOS_HOST_DEVICE` `compute(...)` and `update( k, q, ... )` (e.g. `BrooksCoreyRelativePermeabilityUpdate`, `ElasticIsotropicUpdates`, `CompositionalMultiphaseFluidUpdates`) |
| Converged state | `saveConvergedState()` (e.g. `_n` values, plastic strain) |
| Fields | `*Fields.hpp` with `DECLARE_FIELD` (`SolidFields.hpp`, `RelativePermeabilityFields.hpp`, `MultiFluidFields.hpp`...) |

Solver side: `getConstitutiveModel< MultiFluidBase >( subRegion, name )`, then dispatch to the concrete type and run
a kernel with the wrapper: `constitutiveUpdatePassThru( fluid, [&]( auto & castedFluid ) { auto w = castedFluid.createKernelWrapper(); ... } );`.

## Adding a model, in order

1. `X.hpp/.cpp` in the kind's folder: derive the kind's base, `static string catalogName()`, `getCatalogName()`,
   `viewKeyStruct` + `registerWrapper` inputs, `postInputInitialization()` checks, `KernelWrapper`/`createKernelWrapper()`.
2. `REGISTER_CATALOG_ENTRY( ConstitutiveBase, X, string const &, Group * const )` in the `.cpp`; files in
   `constitutive_headers` / `constitutive_sources` (`constitutive/CMakeLists.txt`).
3. Dispatch list (next section); generated instantiations (`kernelSpecs.json`) for template fluids.
4. Unit test with numerical derivatives; driver or `inputFiles/` case (section "Testing a model").
5. Regenerate the schema (skill `geos-xml-schema`); RST in `constitutive/docs/` + its index (skill `geos-docs`).

## Dispatch lists: adding a model means adding it here

The concrete type must be in the right list or it compiles but aborts at run time ("The constitutive model was not dispatched...").
Children before parents (dynamic_cast order matters; see comment in `ConstitutivePassThru.hpp`).

| Base | List |
|---|---|
| `MultiFluidBase` | `fluid/multifluid/MultiFluidSelector.hpp` (both const and non-const `constitutiveUpdatePassThru`); `constitutiveComponentUpdatePassThru` adds the component count |
| `SingleFluidBase`, slurry, particle, reactive | `fluid/singlefluid/{SingleFluid,SlurryFluid,ParticleFluid}Selector.hpp`, `fluid/reactivefluid/ReactiveFluidSelector.hpp` |
| `RelativePermeabilityBase`, `CapillaryPressureBase` | `relativePermeability/RelativePermeabilitySelector.hpp`, `capillaryPressure/CapillaryPressureSelector.hpp` |
| Thermal conductivity, diffusion, dispersion | `thermalConductivity/{MultiPhase,SinglePhase}ThermalConductivitySelector.hpp`, `diffusion/DiffusionSelector.hpp`, `dispersion/DispersionSelector.hpp` |
| Contact | `contact/FrictionSelector.hpp`, `contact/HydraulicApertureRelationSelector.hpp` |
| `SolidBase`, `PorousSolidBase`, `CompressibleSolidBase`, `CoupledSolidBase`, `DamageBase`, `FrictionBase`... | `ConstitutivePassThru.hpp` (`struct ConstitutivePassThru< Base >`, also `ConstitutivePassThruMPM`, `ConstitutivePassThruTriaxialDriver`). A new `PorousSolid< SOLID, PERM >` also needs `REGISTER_CATALOG_ENTRY` in `solid/PorousSolid.cpp` and entries in `physicsSolvers/multiphysics/kernelSpecs.json` (`PoromechanicsKernels`, `ThermoPoromechanicsKernels`) and `physicsSolvers/solidMechanics/kernelSpecs.json` (`SolidMechanicsFixedStressThermoPoromechanicsKernels`, used by the `*PoromechanicsInitialization` step even in fully coupled runs) |

Also add template fluids to `kernelSpecs.json` `FLUID_TYPE` lists in `physicsSolvers/fluidFlow/` and
`constitutiveDrivers/` (generated instantiations; skill `geos-solver-dev`), and sources to `constitutive/CMakeLists.txt`
(a `.cpp` not listed there is never compiled: e.g. `fluid/multifluid/reactive/ReactiveBrineFluid.cpp` is absent from the
build, so `ReactiveBrine` is not in the schema).

## Model families (XML tag = catalog name; full list: `ConstitutiveType` in `schema/schema.xsd`)

| Kind | Folder | Tags |
|---|---|---|
| Multiphase fluid | `fluid/multifluid/` | `DeadOilFluid`, `BlackOilFluid` (`blackOil/`), `CO2BrinePhillipsFluid`, `CO2BrineEzrokhiFluid`, `CO2BrinePhillips/EzrokhiThermalFluid` (`CO2Brine/`), `InvariantImmiscibleFluid` (`constant/`), `CompositionalTwoPhaseFluid`, `CompositionalTwoPhaseFluidLohrenzBrayClark`, `CompositionalTwoPhaseFluidPhillipsBrine`, `CompositionalThreePhaseFluidLohrenzBrayClark`, `CompositionalTwoPhaseKValueFluidLohrenzBrayClark`, `CompositionalTwoPhaseKValueFluidPhillipsBrine`, `CompositionalTwoPhaseKValueThermalFluidLohrenzBrayClark`, `CompositionalTwoPhaseKValueThermalFluidPhillipsBrine`, `CompositionalThreePhaseKValueThermalFluidLohrenzBrayClark` |
| Two-phase immiscible | `fluid/twophaseimmisciblefluid/` | `TwoPhaseImmiscibleFluid` |
| Single-phase fluid | `fluid/singlefluid/`, `fluid/reactivefluid/` | `CompressibleSinglePhaseFluid`, `ThermalCompressibleSinglePhaseFluid`, `ProppantSlurryFluid`, `ParticleFluid`, `ReactiveCompressibleSinglePhaseFluid`, `ReactiveThermalCompressibleSinglePhaseFluid` (HPCReact submodule) |
| Rel. perm | `relativePermeability/` | `BrooksCorey*`, `VanGenuchten*`, `TableRelativePermeability`, `TableRelativePermeabilityHysteresis` (`KilloughHysteresis`) |
| Cap. pressure | `capillaryPressure/` | `BrooksCoreyCapillaryPressure`, `VanGenuchtenCapillaryPressure`, `JFunctionCapillaryPressure`, `TableCapillaryPressure` |
| Permeability | `permeability/` | `ConstantPermeability`, `CarmanKozenyPermeability`, `PressurePermeability`, `ExponentialDecayPermeability`, `SlipDependentPermeability`, `WillisRichardsPermeability`, `ParallelPlatesPermeability`, `DamagePermeability`, `ProppantPermeability`, `PorosityMultiplierPermeability` (k = k0·m(φ,φ0), updated only in fully coupled `PorousSolid` poromechanics by `PoromechanicsSolver::updateMatrixPermeabilityFromPorosity`; a poromechanics solver whose `assembleSystem` does not call it must override `updatesMatrixPermeabilityFromPorosity()` to return false, which makes the model an input error; k0 is stored only at the first `initializeState()`) |
| Porosity | `solid/porosity/` | `BiotPorosity`, `PressurePorosity`, `ProppantPorosity`, `ReactivePorosity` |
| Solid | `solid/` | `ElasticIsotropic`, `ElasticTransverseIsotropic`, `ElasticOrthotropic`, `ElasticIsotropicPressureDependent`, `DruckerPrager`, `ExtendedDruckerPrager`, `ModifiedCamClay`, `DelftEgg`, `PerfectlyPlastic`, `Visco*` (`DuvautLionsSolid`), `Damage*`, `CeramicDamage`, `SolidInternalEnergy` |
| Coupled solid | `solid/CoupledSolid.hpp` | `CoupledSolid< SOLID, PORO, PERM >`: `Porous<Solid>[<Perm>]` (`PorousSolid`), `CompressibleSolid<Perm>`, `ReactiveSolid<Perm>`, `PorousDamage*`, `ProppantSolidProppantPermeability` |
| Thermal conductivity | `thermalConductivity/` | `SinglePhaseThermalConductivity`, `MultiPhaseConstantThermalConductivity`, `MultiPhaseVolumeWeightedThermalConductivity` |
| Contact | `contact/` | `Coulomb`, `FrictionlessContact`, `RateAndStateFrictionAgingLaw/SlipLaw`, `BartonBandis`, `HydraulicApertureTable` |
| Other | `diffusion/`, `dispersion/`, `NullModel.hpp` | `ConstantDiffusion`, `LinearIsotropicDispersion`, `NullModel` |

Compositional fluids are `CompositionalMultiphaseFluid< FLASH, PhaseModel< Density, Viscosity[, Enthalpy] >... >`
aliases (`compositional/CompositionalMultiphaseFluid.hpp`); the tag is built by `catalogName()` from the flash,
thermal infix and viscosity names. Parts: `compositional/models/` (`NegativeTwoPhaseFlashModel`, `KValueFlashModel< 2|3 >`,
`ImmiscibleWaterFlashModel`, `CompositionalDensity`, `CompositionalEnthalpy`, `LohrenzBrayClarkViscosity`,
`PhillipsBrine*`), `compositional/parameters/` (XML inputs, e.g. `KValueFlashParameters`: `kValueTables`,
`waterKValueModel`), `compositional/functions/` (`RachfordRice.hpp`, `NegativeTwoPhaseFlash_impl.hpp`,
`CubicEOSPhaseModel.hpp`, `SoreideWhitsonEOSPhaseModel.hpp`, `WaterSaturationPressure.hpp`, `PressureTemperatureTable.hpp`).
There is no PVTPackage-based fluid in this checkout (only `ENABLE_PVTPackage` in host-configs).

## Derivatives (multiphase fluids)

`MultiFluidBase` stores `PhaseProp`/`PhaseComp`/`FluidProp` (`MultiFluidVar`) with `.value` and `.derivs`, e.g.
`m_phaseDensity.value( k, q, ip )`, `m_phaseDensity.derivs( k, q, ip, idof )`. `idof` follows
`multifluid::DerivativeOffset` (`fluid/multifluid/Layouts.hpp`): `dP = 0`, `dT = 1`, `dC = 2` (+ component),
derivatives w.r.t. **component fractions** (solvers chain-rule to densities). Compile-time variant
`DerivativeOffsetC< NC, IS_THERMAL >` (`nDer`). Single-phase and reactive fluids have their own `Layouts`
(`SingleFluidLayouts.hpp`, `ReactiveFluidLayouts.hpp`). Internal energy of absent phases is zeroed with
zero derivatives (commit `0c2dc2e`, `MultiFluidBase.hpp`).
Quadrature points: models are evaluated at `q = 0` and copied with `copyQuadraturePoint( k, qSrc, qDst )`
(`MultiFluidBase::KernelWrapper`, `RelativePermeabilityBase`, `CapillaryPressureBase`; used in
`physicsSolvers/fluidFlow/kernels/compositional/{FluidUpdateKernel_impl,RelativePermeabilityUpdateKernel,CapillaryPressureUpdateKernel}.hpp`).

## Table-based inputs

Models read `TableFunction`s by name via `FunctionManager::getInstance().getGroup< TableFunction >( name )`
(e.g. `TableRelativePermeability::wettingNonWettingRelPermTableNames`, `TableCapillaryPressure`,
`HydraulicApertureTable`, K-value `kValueTables`) and evaluate them on device with `TableFunction::KernelWrapper`.
Developer example (commit `b06bb6e`): `parameters/WaterPropertyTables.{hpp,cpp}` (`waterDensityTable`,
`waterViscosityTable`) and `HeatCapacityCoefficients` (`waterEnthalpyTable`) are 2D (P, T) tables looked up by
`functions/PressureTemperatureTable.hpp`; corrections applied with analytical derivatives in `CompositionalDensity`,
`CompositionalEnthalpy`, `LohrenzBrayClarkViscosity_Impl.hpp`. Generate the tables (needs Python package `iapws`):
```bash
python3 scripts/generateWaterPropertyTables.py --outdir tables --prefix water --tref 298.15
```

## Testing a model

- Unit tests: `constitutive/unitTests/` (gtest; fixture `FluidModelTest.hpp` with `testNumericalDerivatives`,
  e.g. `testMultiFluidKValueThermal.cpp`, `testWaterPropertyTables.cpp`, `testRachfordRice.cpp`,
  `testKValueFlashModel.cpp`), plus `relativePermeability/unitTests/`, `capillaryPressure/unitTests/`, `solid/unitTests/`. Register new
  files in the folder `CMakeLists.txt`; run with skill `geos-unit-test`.
- Drivers (`constitutiveDrivers/`, run as `Tasks` from XML, no mesh): `PVTDriver` (`fluid`, `feedComposition`,
  `pressureControl`, `temperatureControl`), `RelpermDriver` (`relperm`), `TriaxialDriver` (`material`, `mode`,
  `axialControl`, `radialControl`). Inputs and baselines: `inputFiles/constitutiveDriver/` (`testPVT_*.xml`,
  `testRelperm_*.xml`, `testTriaxial_*.xml`, `constitutiveDriver.ats`). Docs: `constitutiveDrivers/docs/PVTDriver.rst`.
- New XML attributes: regenerate the schema (skill `geos-xml-schema`) and update the model's RST.
