---
name: geos-core
description: >-
  The GEOS core infrastructure: data repository (Group, Wrapper, viewKeyStruct, input/restart/plot flags), object
  catalog, mesh hierarchy and field registration, events, functions/tables, field specifications (BCs, sources,
  initial conditions), the ProblemManager lifecycle, logging and error macros. Use when you register data, add an
  XML attribute or child, loop over the mesh, read a field, add a BC/function/event, or need to know when code runs.
---

# GEOS core infrastructure

Sources: `src/coreComponents/{dataRepository,mesh,events,functions,fieldSpecification,mainInterface,common}`.
Depth: `developerGuide/KeyComponents/WorkingWithData.rst`, `XML.rst`, and the per-library docs
`dataRepository/docs/*.rst` (Group, Wrapper, ObjectCatalog, LogLevel), `mesh/docs/meshDeveloperGuide.rst`,
`events/docs/EventManager.rst`, `functions/docs/FunctionManager.rst`, `fieldSpecification/docs/FieldSpecification.rst`.

## Data repository (`dataRepository/`)

Everything is a tree of `Group`s (nodes, map XML elements) holding `Wrapper<T>`s (data, map XML attributes).

| API (`Group.hpp`, `Wrapper.hpp`) | Use |
|---|---|
| `Group( string const & name, Group * const parent )` | Constructor every catalogued class forwards to |
| `registerWrapper( viewKeyStruct::xString(), &m_x )` | Expose member `m_x` (input, restart, output) |
| `registerWrapper< T >( key )` | Wrapper owns the data (mesh fields) |
| `registerGroup< T >( name )` | Create a fixed child group |
| `virtual Group * createChild( childKey, childName )` | Create children from XML elements (via catalog) |
| `getGroup< T >( key )`, `getWrapper< T >( key )`, `getReference< T >( key )` | Lookup (errors if missing) |
| `forSubGroups< T... >( lambda )` | Iterate typed children |
| `addLogLevel< logInfo::X >()` | Declare a log-level category (constructor only) |

Wrapper setters chain (`Wrapper.hpp`): `setInputFlag`, `setDescription`, `setApplyDefaultValue`,
`setDefaultValue`, `setRestartFlags`, `setPlotLevel`, `setSizedFromParent`, `setRegisteringObjects`, `setDimLabels`.
Real example, `events/EventManager.cpp`:
```cpp
registerWrapper( viewKeyStruct::maxTimeString(), &m_maxTime ).
  setApplyDefaultValue( 10000 * units::YearSeconds ). // 10000 years
  setInputFlag( InputFlags::OPTIONAL ).
  setDescription( "Maximum simulation time for the global event loop. Disabled by default." );
```
Keys live in a nested `struct viewKeyStruct { static constexpr char const * maxTimeString() { return "maxTime"; } };`
The string is the XML attribute name; changing it changes the schema (skill `geos-xml-schema`).

| Enum | Values | File |
|---|---|---|
| `InputFlags` | `FALSE`, `OPTIONAL`, `OPTIONAL_NONUNIQUE`, `REQUIRED`, `REQUIRED_NONUNIQUE`, `PROBLEM_ROOT` (`INVALID` internal) | `InputFlags.hpp` |
| `RestartFlags` | `NO_WRITE`, `WRITE`, `WRITE_AND_READ` | `RestartFlags.hpp` |
| `PlotLevel` | `LEVEL_0`..`LEVEL_3`, `NOPLOT` (output when `plotLevel >= n`) | `RestartFlags.hpp` |

## Object catalog (`dataRepository/ObjectCatalog.hpp`)

XML tag -> C++ class. Each class has `static string catalogName()` (the XML tag) and one line in its `.cpp`:
```cpp
REGISTER_CATALOG_ENTRY( PhysicsSolverBase, CompositionalMultiphaseFVM, string const &, Group * const )
```
Parents call `CatalogInterface<...>::factory( name, ... )` in `createChild`. Base classes expose
`getCatalog()`. Bases seen in practice: `PhysicsSolverBase`, `ConstitutiveBase`, `TaskBase`, `OutputBase`,
`EventBase`, `FunctionBase`, `FieldSpecification`, `MeshGeneratorBase`, `SimpleGeometricObjectBase`,
`WellConstraintBase`. A class whose `.cpp` is not in the library's `CMakeLists.txt` (`<lib>_sources`) is silently
absent from the catalog and the schema.

## Problem tree and lifecycle

`ProblemManager` (`mainInterface/ProblemManager.cpp`) registers: `DomainPartition`, `FieldSpecificationManager`,
`EventManager`, `NumericalMethodsManager`, `GeometricObjectManager`, `MeshManager`, `OutputManager`,
`PhysicsSolverManager`, `TasksManager`, `FunctionManager`, `ExternalDataSourceManager`.
`ConstitutiveManager` lives under `DomainPartition` (`getConstitutiveManager()`).

`src/main/main.cpp` -> `GeosxState` (`mainInterface/GeosxState.cpp`):

| Step | Calls | Hook you override |
|---|---|---|
| `initializeDataRepository()` | `parseCommandLineInput`, `parseInputFile` (XML -> `processInputFileRecursive`) | `createChild`, constructor wrappers |
| ... then `ProblemManager::problemSetup()`: | `postInputInitializationRecursive` | `postInputInitialization()` (validate input, resolve names) |
| | `generateMesh`, `applyNumericalMethods` | (`initialize_postMeshGeneration()` call is commented out) |
| | `registerDataOnMeshRecursive` | `registerDataOnMesh( meshBodies )` (fields) |
| | `initialize()` | `initializePreSubGroups()`, `initializePostSubGroups()` |
| | `importFields` | |
| `applyInitialConditions()` | `validateBoundaryConditions`, `FieldSpecificationManager::applyInitialConditions`, then `initializePostInitialConditions()` | `initializePostInitialConditionsPreSubGroups/PostSubGroups()` |
| restart only (after ICs) | `readRestartOverwrite` (`loadFromConduit`, `postRestartInitializationRecursive`) | `postRestartInitialization()` |
| `run()` | `ProblemManager::runSimulation` -> `EventManager::run` | `ExecutableGroup::execute` |

`-s/--schema` (skill `geos-xml-schema`) stops after `generateDocumentation`; `-v/--validate-input` runs setup and
initial conditions, then skips the event loop.

## Mesh (`mesh/`)

`DomainPartition` -> `MeshBody` (`getMeshBody`) -> `MeshLevel` (`getBaseDiscretization()`, `getMeshLevel`) ->
`NodeManager`, `EdgeManager`, `FaceManager`, `ElementRegionManager` (`getElemManager()`) -> regions
(`CellElementRegion`, `SurfaceElementRegion`, `WellElementRegion`) -> sub-regions (`CellElementSubRegion`,
`FaceElementSubRegion`, `EmbeddedSurfaceSubRegion`, `WellElementSubRegion`). All managers derive from
`ObjectManagerBase` (`ghostRank()`, sets, `size()`). Maps: `subRegion.nodeList()`, `nodeManager.referencePosition()`.

Fields are trait structs from `DECLARE_FIELD( NAME, KEY, TYPE, DEFAULT, PLOTLEVEL, RESTARTFLAG, DESCRIPTION )`
(`mesh/MeshFields.hpp`), declared in `*Fields.hpp` files (e.g. `physicsSolvers/fluidFlow/FlowSolverBaseFields.hpp`):
```cpp
DECLARE_FIELD( pressure, "pressure", array1d< real64 >, 0, LEVEL_0, WRITE_AND_READ, "Pressure" );
```
Register and read (`FlowSolverBase.cpp`, `CompositionalMultiphaseBase.cpp`):
```cpp
forDiscretizationOnMeshTargets( meshBodies, [&]( string const &, MeshLevel & mesh, string_array const & regionNames )
{
  mesh.getElemManager().forElementSubRegions< ElementSubRegionBase >( regionNames,
    [&]( localIndex const, ElementSubRegionBase & subRegion )
  { subRegion.registerField< flow::pressure >( getName() ); } );
} );
arrayView1d< real64 const > const pres = subRegion.getField< flow::pressure >();
```
Field keys are the names used by `FieldSpecification fieldName=`, VTK output and restart.

## Events (`events/`)

`EventManager` (`maxTime`, `maxCycle`, `minTime`) owns `PeriodicEvent` (`timeFrequency`, `cycleFrequency`,
`targetExactTimestep`, `function`, `threshold`), `SoloEvent`, `HaltEvent`. `target="/Solvers/name"` points to an
`ExecutableGroup`; `PhysicsSolverBase::execute` sub-steps and calls `solverStep`. `forceDt`/`maxEventDt` limit dt;
solvers propose dt through `getTimestepRequest`. Tasks (`events/tasks/TasksManager`, `TaskBase`) are event targets too.

## Functions (`functions/`)

`FunctionManager::getInstance().getGroup< TableFunction >( name )`. Classes: `TableFunction`
(`interpolation="linear|nearest|upper|lower"`, enum `InterpolationType::Linear`...), `MultivariableTableFunction`, `SymbolicFunction`,
`CompositeFunction`. In kernels use `TableFunction::KernelWrapper` from `createKernelWrapper()` (device-safe),
never `evaluate()`. Constitutive tables (e.g. water property tables) reference `TableFunction`s by name.

## Field specifications (`fieldSpecification/`)

XML tag -> class: `FieldSpecification`, `Dirichlet`, `SourceFlux`, `Traction`, `Aquifer`, `HydrostaticEquilibrium`
(`EquilibriumInitialCondition`), `PML`. `initialCondition="1"` entries are applied by
`FieldSpecificationManager::applyInitialConditions`; others by solvers in `applyBoundaryConditions` via
`FieldSpecificationManager::getInstance().apply( time, mesh, fieldName, lambda )` / `applyFieldValue< POLICY >`.
`validateBoundaryConditions` warns about BCs that hit nothing.

## Logging and errors (`common/logger/`, `dataRepository/LogLevelsInfo.hpp`)

| Macro | Use |
|---|---|
| `GEOS_LOG_RANK_0( msg )`, `GEOS_LOG_RANK( msg )`, `GEOS_LOG( msg )` | Plain output; `GEOS_FMT( "{}", x )` formats |
| `GEOS_LOG_LEVEL_RANK_0( logInfo::Convergence, msg )` | Output gated by the group's `logLevel` |
| `GEOS_ERROR_IF( cond, msg )`, `GEOS_ERROR( msg )`, `GEOS_ERROR_IF_NE( a, b )` | Abort (bugs, impossible states) |
| `GEOS_THROW_IF( cond, msg, ExceptionType )`, `GEOS_THROW_IF_NE( a, b, Type )` | Input errors (`InputError`) |
| `GEOS_WARNING_IF( cond, msg )` | Non-fatal |
| `GEOS_ASSERT( cond )`, `GEOS_ASSERT_EQ( a, b )` | Debug builds only |

Log-level categories are structs with `getMinLogLevel()` and `getDescription()` (e.g. `physicsSolvers/LogLevelsInfo.hpp`:
`Convergence`, `LinearSolver`, `NonlinearSolver`, `TimeStep`, `Fields`); register with `addLogLevel< >()` so the
schema documents them. Units: `common/Units.hpp` (`units::YearSeconds`). Name the input in errors with
`getDataContext()` / `getWrapperDataContext( key )`.
