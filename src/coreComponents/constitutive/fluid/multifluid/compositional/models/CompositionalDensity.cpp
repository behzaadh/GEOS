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
 * @file CompositionalDensity.cpp
 */

#include "CompositionalDensity.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/WaterPropertyTables.hpp"
#include "functions/FunctionManager.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{
CompositionalDensity::CompositionalDensity( string const & name,
                                            ComponentProperties const & componentProperties,
                                            integer const phaseIndex,
                                            ModelParameters const & modelParameters )
  : FunctionBase( name, componentProperties )
{
  EquationOfState const * equationOfState = modelParameters.get< EquationOfState >();
  string const eosName = equationOfState->m_equationsOfStateNames[phaseIndex];
  m_equationOfState = EnumStrings< EquationOfStateType >::fromString( eosName );

  // Prefer the phase-labeled cubic root (same rule as CompositionalEnthalpy) when phase
  // types are available. Unit tests that skip post-input init keep AUTO.
  if( phaseIndex >= 0 && static_cast< localIndex >( phaseIndex ) < equationOfState->m_phaseTypes.size() )
  {
    m_selectedRoot = CompositionalDensityUpdate::selectedRootFromPhaseType(
      equationOfState->m_phaseTypes[phaseIndex] );
  }

  // Calculate the dimensional volume shift
  m_componentDimensionalVolumeShift.resize( componentProperties.getNumberOfComponents());
  calculateDimensionalVolumeShift( componentProperties,
                                   m_equationOfState,
                                   m_componentDimensionalVolumeShift );

  // The tabulated water density only applies to the aqueous phase
  WaterPropertyTables const * waterTables = modelParameters.get< WaterPropertyTables >();
  if( waterTables != nullptr && !waterTables->m_waterDensityTableName.empty() && waterTables->isAqueousPhase( phaseIndex ) )
  {
    m_waterIndex = WaterPropertyTables::findWaterIndex( componentProperties );
    m_waterDensityTableName = waterTables->m_waterDensityTableName;
  }
}

CompositionalDensity::KernelWrapper
CompositionalDensity::createKernelWrapper() const
{
  PressureTemperatureTable waterDensityTable;
  if( 0 <= m_waterIndex )
  {
    TableFunction const * const table = FunctionManager::getInstance().getGroupPointer< TableFunction >( m_waterDensityTableName );
    GEOS_ERROR_IF( table == nullptr, GEOS_FMT( "{}: table function {} not found.", m_functionName, m_waterDensityTableName ) );
    waterDensityTable = PressureTemperatureTable( *table );
  }
  return KernelWrapper( m_componentDimensionalVolumeShift, m_equationOfState, m_selectedRoot, m_waterIndex, waterDensityTable );
}

std::unique_ptr< ModelParameters >
CompositionalDensity::createParameters( std::unique_ptr< ModelParameters > parameters )
{
  return WaterPropertyTables::create( EquationOfState::create( std::move( parameters ) ) );
}

void CompositionalDensity::calculateDimensionalVolumeShift( ComponentProperties const & componentProperties,
                                                            EquationOfStateType const & equationOfState,
                                                            arraySlice1d< real64 > componentDimensionalVolumeShift )
{
  if( equationOfState == EquationOfStateType::PengRobinson )
  {
    CubicEOSPhaseModel< PengRobinsonEOS >::calculateDimensionalVolumeShift( componentProperties,
                                                                            componentDimensionalVolumeShift );
  }
  else if( equationOfState == EquationOfStateType::SoaveRedlichKwong )
  {
    CubicEOSPhaseModel< SoaveRedlichKwongEOS >::calculateDimensionalVolumeShift( componentProperties,
                                                                                 componentDimensionalVolumeShift );
  }
}

} // namespace compositional

} // namespace constitutive

} // namespace geos
