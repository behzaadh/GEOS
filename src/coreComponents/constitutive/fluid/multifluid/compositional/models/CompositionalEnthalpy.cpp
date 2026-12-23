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
 * @file CompositionalEnthalpy.cpp
 */

#include "CompositionalEnthalpy.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/ComponentType.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/HeatCapacityCoefficients.hpp"
#include "functions/FunctionManager.hpp"
#include "common/PhysicsConstants.hpp"

namespace geos
{
namespace constitutive
{
namespace compositional
{

CompositionalEnthalpyUpdate::CompositionalEnthalpyUpdate( integer const phaseIndex,
                                                          integer const vapourIndex,
                                                          PhaseType const phaseType,
                                                          EquationOfStateType const equationOfState,
                                                          real64 const refTemperature,
                                                          arrayView2d< real64 const > const & referenceEnthalpy,
                                                          arrayView2d< real64 const > const & coefficients,
                                                          integer const waterIndex,
                                                          TableFunction::KernelWrapper const & waterEnthalpyTable,
                                                          integer const pressureIndex,
                                                          integer const temperatureIndex ):
  m_phaseIndex( phaseIndex ),
  m_vapourIndex( vapourIndex ),
  m_phaseType( phaseType ),
  m_equationOfState( equationOfState ),
  m_refTemperature( refTemperature ),
  m_referenceEnthalpy( referenceEnthalpy ),
  m_coefficients( coefficients ),
  m_waterIndex( waterIndex ),
  m_waterEnthalpyTable( waterEnthalpyTable ),
  m_pressureIndex( pressureIndex ),
  m_temperatureIndex( temperatureIndex )
{}

CompositionalEnthalpy::CompositionalEnthalpy( string const & name,
                                              ComponentProperties const & componentProperties,
                                              integer const phaseIndex,
                                              ModelParameters const & modelParameters ):
  FunctionBase( name, componentProperties ),
  m_phaseIndex( phaseIndex ),
  m_heatCapacityCoefficients ( modelParameters.get< HeatCapacityCoefficients >() )
{
  EquationOfState const * equationOfState = modelParameters.get< EquationOfState >();
  string const eosName = equationOfState->m_equationsOfStateNames[phaseIndex];
  m_equationOfState = EnumStrings< EquationOfStateType >::fromString( eosName );

  integer const numPhases = m_heatCapacityCoefficients->m_phaseTypes.size();
  GEOS_ERROR_IF( numPhases <= phaseIndex,
                 GEOS_FMT( "{}: heat-capacity phase types are not initialized (size {}, phase index {}). "
                           "This usually means CompositionalEnthalpy was constructed before "
                           "HeatCapacityCoefficients::postInputInitialization().",
                           name, numPhases, phaseIndex ) );

  m_phaseType = static_cast< PhaseType >( m_heatCapacityCoefficients->m_phaseTypes[phaseIndex] );
  for( integer ip = 0; ip < numPhases; ip++ )
  {
    if( isPhaseType( m_heatCapacityCoefficients->m_phaseTypes[ip], PhaseType::VAPOUR ) )
    {
      m_vapourIndex = ip;
    }
  }

  // The tabulated water enthalpy only applies to the aqueous phase
  if( !m_heatCapacityCoefficients->m_waterEnthalpyTableName.empty() && m_phaseType == PhaseType::AQUEOUS )
  {
    arrayView1d< integer const > const componentTypes = m_componentProperties.getComponentType();
    for( integer ic = 0; ic < componentTypes.size() && m_waterIndex < 0; ++ic )
    {
      if( isComponentType( componentTypes[ic], ComponentType::Water ) )
      {
        m_waterIndex = ic;
      }
    }
  }
}

CompositionalEnthalpy::KernelWrapper
CompositionalEnthalpy::createKernelWrapper() const
{
  TableFunction::KernelWrapper waterEnthalpyTable;
  integer pressureIndex = 0;
  integer temperatureIndex = 1;
  if( 0 <= m_waterIndex )
  {
    TableFunction const * const table =
      FunctionManager::getInstance().getGroupPointer< TableFunction >( m_heatCapacityCoefficients->m_waterEnthalpyTableName );
    GEOS_ERROR_IF( table == nullptr,
                   GEOS_FMT( "{}: table function {} not found.", m_functionName, m_heatCapacityCoefficients->m_waterEnthalpyTableName ) );
    waterEnthalpyTable = table->createKernelWrapper();
    string_array const & inputVarNames = table->getWrapper< string_array >( dataRepository::keys::inputVarNames ).reference();
    if( inputVarNames.size() == 2 && inputVarNames[0] == "temperature" )
    {
      pressureIndex = 1;
      temperatureIndex = 0;
    }
  }

  return KernelWrapper( m_phaseIndex,
                        m_vapourIndex,
                        m_phaseType,
                        m_equationOfState,
                        m_heatCapacityCoefficients->m_referenceTemperature,
                        m_heatCapacityCoefficients->m_referenceEnthalpy.toViewConst(),
                        m_heatCapacityCoefficients->m_coefficients.toViewConst(),
                        m_waterIndex,
                        waterEnthalpyTable,
                        pressureIndex,
                        temperatureIndex );
}

std::unique_ptr< ModelParameters >
CompositionalEnthalpy::createParameters( std::unique_ptr< ModelParameters > parameters )
{
  auto params = EquationOfState::create( std::move( parameters ) );
  params = HeatCapacityCoefficients::create( std::move( params ) );
  return params;
}

} // namespace compositional
} // namespace constitutive
} // namespace geos
