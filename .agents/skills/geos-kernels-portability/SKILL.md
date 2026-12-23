---
name: geos-kernels-portability
description: >-
  Writing portable GEOS compute kernels for CPU and GPU: LvArray containers and views, DataTypes aliases, RAJA
  policies and forAll, GEOS_HOST_DEVICE and related macros, reductions, atomics, stack arrays, tensorOps, CHAI
  memory movement, the finite-element kernel framework, forbidden host containers (check_code_rules.sh), and common
  pitfalls. Use when you write or review a kernel or lambda, see a device-compile error, an illegal memory access,
  or a code-rules CI failure.
---

# Portable kernels (LvArray + RAJA + CHAI)

Rules: `src/docs/sphinx/developerGuide/Contributing/CodingPractices.rst` (views, lifetimes, allocations) and
`CodeGeosFeatures.rst` ("Array Types", "``std`` Standard Library Usage", "Logging in RAJA Kernels", "Parallelism":
no nested kernels, CHAI memory, RAJA reductions). LvArray: `developerGuide/KeyComponents/LvArray.rst`, sources in
`src/coreComponents/LvArray/src/` (submodule; do not edit). Kernel structure for solvers: skill `geos-solver-dev`.

## Types (`common/DataTypes.hpp`)

| Kind | Aliases | Use |
|---|---|---|
| Scalars | `real64`, `integer`, `localIndex`, `globalIndex`, `string` | Never `int`/`double` for mesh indices |
| Owning | `array1d< T >`, `array2d< T, PERM >`, `array3d`, `ArrayOfArrays`, `ArrayOfSets`, `SortedArray` | Host-side allocation/resize only |
| View | `arrayView1d< T >`, `arrayView2d< T, USD >`, `ArrayOfArraysView`, `SortedArrayView` | Capture in kernels **by value**; `T const` for read-only |
| Slice | `arraySlice1d< T, USD >`, `arraySlice2d` | Function arguments inside kernels (`a[ei]` of a 2D view) |
| Stack | `stackArray1d< T, MAXSIZE >`, `stackArray2d`, `StackArray`; plain `real64 x[N]{}`, `real64 const (&x)[N]` | Per-thread scratch with compile-time size |

Conversions: `array.toView()`, `array.toViewConst()`, `view.toSliceConst()`; element accessors across regions
(`ElementRegionManager::ElementViewAccessor`) become kernel-capturable with `toNestedView()` / `toNestedViewConst()`.
Layouts/strides: `common/DataLayouts.hpp` (`compflow::USD_PHASE`, `nodes::REFERENCE_POSITION_PERM`...). A view must
never outlive its array (`CodingPractices.rst`, "View Lifetime Management").

## Policies and launch (`common/GEOS_RAJA_Interface.hpp`)

| Policy | Reduce | Atomic | Memory space |
|---|---|---|---|
| `serialPolicy` | `serialReduce` | `serialAtomic` | `hostMemorySpace` |
| `parallelHostPolicy` (OpenMP or serial) | `parallelHostReduce` | `parallelHostAtomic` | `parallelHostMemorySpace` |
| `parallelDevicePolicy< BLOCK_SIZE = default >` (CUDA/HIP, else host) | `parallelDeviceReduce` | `parallelDeviceAtomic` | `parallelDeviceMemorySpace` |

Generic helpers: `ReducePolicy< POLICY >`, `AtomicPolicy< POLICY >`. Launch:
```cpp
arrayView1d< real64 const > const pres = subRegion.getField< fields::flow::pressure >();
arrayView1d< real64 > const out = ...;
RAJA::ReduceSum< parallelDeviceReduce, localIndex > count( 0 );
forAll< parallelDevicePolicy<> >( subRegion.size(), [=] GEOS_HOST_DEVICE ( localIndex const ei )
{
  out[ei] = 2.0 * pres[ei];
  if( pres[ei] < 0.0 ) { count += 1; }
} );
localIndex const n = count.get();                       // then MpiWrapper::sum( n ) for a global value
```
Scatter to shared entries (nodes, matrix rows touched by several elements):
`RAJA::atomicAdd< parallelDeviceAtomic >( &rhs[dof], value );` (e.g. `ExplicitSmallStrain_impl.hpp`) or
`localMatrix.addToRow< parallelDeviceAtomic >( ... )` / `addToRowBinarySearchUnsorted< ... >`.

## Macros (`common/GeosxMacros.hpp`)

`GEOS_HOST_DEVICE` (`__host__ __device__` on GPU builds, empty otherwise), `GEOS_HOST`, `GEOS_DEVICE`,
`GEOS_FORCE_INLINE`, `GEOS_DEVICE_COMPILE` (defined while compiling device code), `GEOS_UNUSED_VAR`,
`GEOS_UNUSED_PARAM`, `GEOS_DEBUG_VAR`. Every function called from a kernel, and every member of a kernel wrapper
class, needs `GEOS_HOST_DEVICE` (usually with `inline`/`GEOS_FORCE_INLINE`). Timing: `GEOS_MARK_FUNCTION`
(`common/TimingMacros.hpp`, skill `geos-performance`).

## Math in kernels

`LvArray::tensorOps` (`LvArray/src/tensorOps.hpp`, definitions in `genericTensorOps.hpp`): fixed-size ops like `tensorOps::scale< 3, 3 >( A, s )`,
`scaledCopy< 3, 3 >`, `add< 3, 3 >`, index-named products `Ri_eq_AijBj`, `Rij_eq_AikBkj`, `AiBi`...; `LvArray::math`
(`math.hpp`: `sqrt`, `abs`, `max`, `min`, `exp` usable on device). Chain rule helpers: `applyChainRule` in
`codingUtilities/Utilities.hpp`. Dense small systems: `denseLinearAlgebra/`.

## Memory (CHAI/Umpire)

Capturing a view in a `parallelDevicePolicy` lambda moves its data to the device automatically; `T const` views do
not mark the data dirty on device. Explicit: `array.move( parallelDeviceMemorySpace )`, `array.move( hostMemorySpace )`,
or `view.move( LvArray::MemorySpace::host, false /*touch*/ )` (e.g. `AcousticWaveEquationSEM.cpp`). Reading on the
host after a device kernel without a host move/capture gives stale data. Never call CUDA/HIP APIs directly.

## Finite-element kernel framework (`finiteElement/kernelInterface/`)

`KernelBase< SUBREGION_TYPE, CONSTITUTIVE_TYPE, FE_TYPE, ... >` -> `ImplicitKernelBase` -> `SparsityKernelBase`
(+ `InterfaceKernelBase` for face elements). A kernel provides `StackVariables`, `setup( k, stack )`,
`quadraturePointKernel( k, q, stack )`, `complete( k, stack )`; `KernelBase::kernelLaunch< POLICY >` runs them in
`forAll`. `KernelFactory::createKernel` builds per sub-region; `finiteElement::regionBasedKernelApplication< POLICY,
CONSTITUTIVE_BASE, SUBREGION_TYPE >( mesh, regionNames, discretizationName, constitutiveName, factory )` loops
regions and dispatches FE + constitutive types (example: `simplePDE/LaplaceFEM.cpp`, docs `kernelInterface.rst`); an
overload `regionBasedKernelApplication< POLICY, DISPATCH_TYPE_LIST >` uses generated type lists
(`KernelDispatchTypeList.hpp.template`, skill `geos-solver-dev`).
`fillSparsity` (in `SparsityKernelBase.hpp`) builds the pattern.

## Forbidden host containers (CI job `check_code_rules`)

`scripts/check_code_rules.sh` rejects `std::vector`, `std::map`, `std::unordered_map` followed by `<` or `(` in
`.hpp/.cpp/.hpp.template/.cpp.template` files under `src/coreComponents/{codingUtilities,common,dataRepository,constitutive,
denseLinearAlgebra,discretizationMethods,events,fieldSpecification,fileIO,finiteElement,finiteVolume,functions,
linearAlgebra,mainInterface,mesh,physicsSolvers}` (excluded: `*Datatype.hpp`, `StdContainerWrappers.hpp`, `MpiWrapper.cpp`,
`BufferOps*.hpp`, `hdf5_interface`). Run from the repo root: `bash scripts/check_code_rules.sh` (prints
"No code rule violations found" or the offending lines, exit 1). Use `stdVector`, `stdArray`, `stdMap`/`stdUnorderedMap`
(`common/StdContainerWrappers.hpp`) or `map`/`unordered_map` (`DataTypes.hpp`) on the host; their bounds checks follow
`GEOS_ENABLE_BOUNDS_CHECK`. Inside kernels no std container works at all (host memory, allocation, no device code):
use views or stack arrays. Run the script per skill `geos-style`.

## Pitfalls

| Symptom | Cause / fix |
|---|---|
| Illegal memory access, crash only on GPU | Lambda inside a member function used `m_x` -> captured `this` (host pointer). Copy to a local view first: `auto const x = m_x.toView();` |
| "calling a __host__ function from a __host__ __device__ function" | Missing `GEOS_HOST_DEVICE` on a called function or wrapper method |
| Wrong results only on GPU | Host read without `move` back; `+=` race without atomics; view of a resized array (resize invalidates views) |
| Kernel crash on device with virtual call | Do not call virtuals through base pointers on device; dispatch to the concrete type on host (`constitutiveUpdatePassThru`, `final` wrapper classes) |
| Abort with no output on AMD | Device `GEOS_ERROR` traps without `printf` on HIP (CUDA prints block/thread then traps); see `common/logger/Logger.hpp` |
| Huge stack / slow kernel | Stack arrays sized by `MAXSIZE` templates (e.g. `maxNumComponents`); dispatch compile-time sizes with `KernelLaunchSelectors.hpp` |
| Logging in a kernel | Debug only, never on `develop`; `GEOS_FMT` crashes on CUDA builds (`CodeGeosFeatures.rst`, "Logging in RAJA Kernels") |
| Nested `forAll` | Not allowed; use inner `for` loops |

Validate GPU-relevant changes on a GPU build or CI (skills `geos-build`, `geos-ci`); a CPU build compiles
`GEOS_HOST_DEVICE` away and hides most of these errors.
