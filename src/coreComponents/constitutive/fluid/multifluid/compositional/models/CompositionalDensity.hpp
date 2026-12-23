/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2024 TotalEnergies
 * Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2023-2024 Chevron
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file CompositionalDensity.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_MODELS_COMPOSITIONALDENSITY_HPP_
#define GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_MODELS_COMPOSITIONALDENSITY_HPP_

#include "FunctionBase.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/EquationOfState.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/PhaseType.hpp"

#include "constitutive/fluid/multifluid/MultiFluidUtils.hpp"
#include "constitutive/fluid/multifluid/MultiFluidConstants.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/CompositionalProperties.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/CubicEOSPhaseModel.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/SoreideWhitsonEOSPhaseModel.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/PressureTemperatureTable.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

class CompositionalDensityUpdate final : public FunctionBaseUpdate
{
public:
  using SelectedRoot = CubicEOSPhaseModel< PengRobinsonEOS >::SelectedRoot;

  CompositionalDensityUpdate( arrayView1d< real64 const > const & volumeShift,
                              EquationOfStateType const equationOfState,
                              SelectedRoot const selectedRoot,
                              integer const waterIndex,
                              PressureTemperatureTable const & waterDensityTable )
    : m_componentDimensionalVolumeShift( volumeShift ),
    m_equationOfState( equationOfState ),
    m_selectedRoot( selectedRoot ),
    m_waterIndex( waterIndex ),
    m_waterDensityTable( waterDensityTable )
  {}

  void move( LvArray::MemorySpace const space, bool const touch ) override
  {
    m_waterDensityTable.move( space, touch );
  }

  template< integer USD1, integer USD2 >
  GEOS_HOST_DEVICE
  void compute( ComponentProperties::KernelWrapper const & componentProperties,
                real64 const & pressure,
                real64 const & temperature,
                arraySlice1d< real64 const, USD1 > const & phaseComposition,
                real64 & molarDensity,
                arraySlice1d< real64, USD2 > const & dMolarDensity,
                real64 & massDensity,
                arraySlice1d< real64, USD2 > const & dMassDensity,
                bool useMass ) const;

  template< integer USD1, integer USD2 >
  GEOS_HOST_DEVICE
  static void
  computeCompressibilityFactor( integer const numComps,
                                real64 const & pressure,
                                real64 const & temperature,
                                arraySlice1d< real64 const, USD1 > const & composition,
                                ComponentProperties::KernelWrapper const & componentProperties,
                                EquationOfStateType const equationOfState,
                                real64 const & salinity,
                                real64 & compressibilityFactor,
                                arraySlice1d< real64, USD2 > const & compressibilityFactorDerivs,
                                SelectedRoot const selectedRoot = SelectedRoot::AUTO );

  /**
   * @brief Map phase type to the cubic-EOS root used for density (and enthalpy).
   * @details Vapour uses the light (largest-Z) root; oil and aqueous use the dense (smallest-Z) root.
   *          This must match CompositionalEnthalpy so that U = H - P/ρ is thermodynamically consistent.
   */
  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  static SelectedRoot selectedRootFromPhaseType( PhaseType const phaseType )
  {
    return phaseType == PhaseType::VAPOUR ? SelectedRoot::MAXIMUM : SelectedRoot::MINIMUM;
  }

private:
  /**
   * @brief Replace the equation-of-state molar volume of pure water in the mixture by the tabulated value
   * @details The molar volume becomes v + x_w (v_table - v_pure_water), so that pure water recovers the table
   *          exactly. The density and its derivatives are updated accordingly.
   */
  template< integer USD1, integer USD2 >
  GEOS_HOST_DEVICE
  void addWaterTableCorrection( ComponentProperties::KernelWrapper const & componentProperties,
                                real64 const & pressure,
                                real64 const & temperature,
                                arraySlice1d< real64 const, USD1 > const & phaseComposition,
                                real64 & molarDensity,
                                arraySlice1d< real64, USD2 > const & dMolarDensity ) const;

  arrayView1d< real64 const > m_componentDimensionalVolumeShift;
  EquationOfStateType const m_equationOfState;
  SelectedRoot const m_selectedRoot;

  /// Index of the water component whose density comes from the table, or -1
  integer const m_waterIndex{-1};
  PressureTemperatureTable m_waterDensityTable;
};

class CompositionalDensity : public FunctionBase
{
public:
  CompositionalDensity( string const & name,
                        ComponentProperties const & componentProperties,
                        integer const phaseIndex,
                        ModelParameters const & modelParameters );

  static string catalogName() { return "CompositionalDensity"; }

  virtual FunctionType functionType() const override
  {
    return FunctionType::DENSITY;
  }

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = CompositionalDensityUpdate;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const;

  // Create parameters unique to this model
  static std::unique_ptr< ModelParameters > createParameters( std::unique_ptr< ModelParameters > parameters );

private:
  static void calculateDimensionalVolumeShift( ComponentProperties const & componentProperties,
                                               EquationOfStateType const & equationOfState,
                                               arraySlice1d< real64 > componentDimensionalVolumeShift );

private:
  array1d< real64 > m_componentDimensionalVolumeShift;
  EquationOfStateType m_equationOfState;
  CompositionalDensityUpdate::SelectedRoot m_selectedRoot{ CompositionalDensityUpdate::SelectedRoot::AUTO };
  integer m_waterIndex{-1};
  string m_waterDensityTableName;
};

template< integer USD1, integer USD2 >
GEOS_HOST_DEVICE
void CompositionalDensityUpdate::compute(
  ComponentProperties::KernelWrapper const & componentProperties,
  real64 const & pressure,
  real64 const & temperature,
  arraySlice1d< real64 const, USD1 > const & phaseComposition,
  real64 & molarDensity,
  arraySlice1d< real64, USD2 > const & dMolarDensity,
  real64 & massDensity,
  arraySlice1d< real64, USD2 > const & dMassDensity,
  bool useMass ) const
{
  GEOS_UNUSED_VAR( useMass );

  integer const numComps = componentProperties.m_componentMolarWeight.size();
  integer const numDofs = 2 + numComps;

  real64 compressibilityFactor = 0.0;
  stackArray1d< real64, 2+MultiFluidConstants::MAX_NUM_COMPONENTS > tempDerivs( numDofs );

  computeCompressibilityFactor( numComps,
                                pressure,
                                temperature,
                                phaseComposition,
                                componentProperties,
                                m_equationOfState,
                                0.0,
                                compressibilityFactor,
                                tempDerivs.toSlice(),
                                m_selectedRoot );

  CompositionalProperties::computeMolarDensity( numComps,
                                                pressure,
                                                temperature,
                                                phaseComposition,
                                                m_componentDimensionalVolumeShift.toSliceConst(),
                                                compressibilityFactor,
                                                tempDerivs.toSlice(),
                                                molarDensity,
                                                dMolarDensity );

  if( 0 <= m_waterIndex )
  {
    addWaterTableCorrection( componentProperties, pressure, temperature, phaseComposition, molarDensity, dMolarDensity );
  }

  CompositionalProperties::computeMassDensity( numComps,
                                               phaseComposition,
                                               componentProperties.m_componentMolarWeight.toSliceConst(),
                                               molarDensity,
                                               dMolarDensity.toSliceConst(),
                                               massDensity,
                                               dMassDensity );
}

template< integer USD1, integer USD2 >
GEOS_HOST_DEVICE
void CompositionalDensityUpdate::addWaterTableCorrection(
  ComponentProperties::KernelWrapper const & componentProperties,
  real64 const & pressure,
  real64 const & temperature,
  arraySlice1d< real64 const, USD1 > const & phaseComposition,
  real64 & molarDensity,
  arraySlice1d< real64, USD2 > const & dMolarDensity ) const
{
  using Deriv = multifluid::DerivativeOffset;
  constexpr real64 epsilon = MultiFluidConstants::epsilon;

  integer const numComps = componentProperties.m_componentMolarWeight.size();
  integer const numDofs = 2 + numComps;
  integer const iw = m_waterIndex;

  if( molarDensity < epsilon )
  {
    return;
  }

  // Pure water from the equation of state, with the same volume shift as the mixture
  stackArray1d< real64, MultiFluidConstants::MAX_NUM_COMPONENTS > pureComposition( numComps );
  LvArray::forValuesInSlice( pureComposition.toSlice(), []( real64 & v ){ v = 0.0; } );
  pureComposition[iw] = 1.0;

  real64 pureCompressibility = 0.0;
  stackArray1d< real64, 2+MultiFluidConstants::MAX_NUM_COMPONENTS > pureCompressibilityDerivs( numDofs );
  computeCompressibilityFactor( numComps,
                                pressure,
                                temperature,
                                pureComposition.toSliceConst(),
                                componentProperties,
                                m_equationOfState,
                                0.0,
                                pureCompressibility,
                                pureCompressibilityDerivs.toSlice(),
                                m_selectedRoot );

  real64 pureMolarDensity = 0.0;
  stackArray1d< real64, 2+MultiFluidConstants::MAX_NUM_COMPONENTS > dPureMolarDensity( numDofs );
  CompositionalProperties::computeMolarDensity( numComps,
                                                pressure,
                                                temperature,
                                                pureComposition.toSliceConst(),
                                                m_componentDimensionalVolumeShift.toSliceConst(),
                                                pureCompressibility,
                                                pureCompressibilityDerivs.toSlice(),
                                                pureMolarDensity,
                                                dPureMolarDensity.toSlice() );
  if( pureMolarDensity < epsilon )
  {
    return;
  }

  // The table gives the mass density, so convert it to a molar volume
  real64 const waterMolarWeight = componentProperties.m_componentMolarWeight[iw];
  real64 dTableDensity_dP = 0.0;
  real64 dTableDensity_dT = 0.0;
  real64 const tableDensity = m_waterDensityTable.compute( pressure, temperature, dTableDensity_dP, dTableDensity_dT );
  if( tableDensity < epsilon )
  {
    return;
  }
  real64 const tableVolume = waterMolarWeight / tableDensity;
  real64 const dTableVolume_dP = -tableVolume * dTableDensity_dP / tableDensity;
  real64 const dTableVolume_dT = -tableVolume * dTableDensity_dT / tableDensity;

  real64 const pureVolume = 1.0 / pureMolarDensity;
  real64 const dPureVolume_dP = -dPureMolarDensity[Deriv::dP] * pureVolume * pureVolume;
  real64 const dPureVolume_dT = -dPureMolarDensity[Deriv::dT] * pureVolume * pureVolume;

  real64 const waterFraction = phaseComposition[iw];
  real64 const volumeDifference = tableVolume - pureVolume;
  real64 const volume = 1.0 / molarDensity + waterFraction * volumeDifference;
  if( volume < epsilon )
  {
    return;
  }

  // Derivatives of the corrected molar volume
  for( integer dof = 0; dof < numDofs; ++dof )
  {
    dMolarDensity[dof] = -dMolarDensity[dof] / (molarDensity * molarDensity);
  }
  dMolarDensity[Deriv::dP] += waterFraction * (dTableVolume_dP - dPureVolume_dP);
  dMolarDensity[Deriv::dT] += waterFraction * (dTableVolume_dT - dPureVolume_dT);
  dMolarDensity[Deriv::dC+iw] += volumeDifference;

  molarDensity = 1.0 / volume;
  for( integer dof = 0; dof < numDofs; ++dof )
  {
    dMolarDensity[dof] *= -molarDensity * molarDensity;
  }
}

template< integer USD1, integer USD2 >
GEOS_HOST_DEVICE
void CompositionalDensityUpdate::computeCompressibilityFactor( integer const numComps,
                                                               real64 const & pressure,
                                                               real64 const & temperature,
                                                               arraySlice1d< real64 const, USD1 > const & composition,
                                                               ComponentProperties::KernelWrapper const & componentProperties,
                                                               EquationOfStateType const equationOfState,
                                                               real64 const & salinity,
                                                               real64 & compressibilityFactor,
                                                               arraySlice1d< real64, USD2 > const & compressibilityFactorDerivs,
                                                               SelectedRoot const selectedRoot )
{
  // SelectedRoot is nested per CubicEOSPhaseModel instantiation; values match across EOS types.
  integer const selectedRootValue = static_cast< integer >( selectedRoot );

  if( equationOfState == EquationOfStateType::PengRobinson )
  {
    CubicEOSPhaseModel< PengRobinsonEOS >::
    computeCompressibilityFactorAndDerivs( numComps,
                                           pressure,
                                           temperature,
                                           composition,
                                           componentProperties,
                                           compressibilityFactor,
                                           compressibilityFactorDerivs,
                                           selectedRoot );
  }
  else if( equationOfState == EquationOfStateType::SoaveRedlichKwong )
  {
    using SRKRoot = typename CubicEOSPhaseModel< SoaveRedlichKwongEOS >::SelectedRoot;
    CubicEOSPhaseModel< SoaveRedlichKwongEOS >::
    computeCompressibilityFactorAndDerivs( numComps,
                                           pressure,
                                           temperature,
                                           composition,
                                           componentProperties,
                                           compressibilityFactor,
                                           compressibilityFactorDerivs,
                                           static_cast< SRKRoot >( selectedRootValue ) );
  }
  else if( equationOfState == EquationOfStateType::SoreideWhitson )
  {
    using SWRoot = typename SoreideWhitsonEOSPhaseModel< PengRobinsonEOS >::CubicModel::SelectedRoot;
    SoreideWhitsonEOSPhaseModel< PengRobinsonEOS >::
    computeCompressibilityFactorAndDerivs( numComps,
                                           pressure,
                                           temperature,
                                           composition,
                                           componentProperties,
                                           salinity,
                                           compressibilityFactor,
                                           compressibilityFactorDerivs,
                                           static_cast< SWRoot >( selectedRootValue ) );
  }
}

} // end namespace compositional

} // end namespace constitutive

} // end namespace geos

#endif //GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_MODELS_COMPOSITIONALDENSITY_HPP_
