/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2024 Total, S.A
 * Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2018-2024 Chevron
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file WaterPropertyTables.cpp
 */

#include "WaterPropertyTables.hpp"
#include "ComponentProperties.hpp"
#include "ComponentType.hpp"
#include "constitutive/fluid/multifluid/MultiFluidBase.hpp"
#include "dataRepository/InputFlags.hpp"
#include "functions/FunctionManager.hpp"
#include "functions/TableFunction.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

WaterPropertyTables::WaterPropertyTables( std::unique_ptr< ModelParameters > parameters ):
  ModelParameters( std::move( parameters ) )
{}

std::unique_ptr< ModelParameters > WaterPropertyTables::create( std::unique_ptr< ModelParameters > parameters )
{
  if( parameters && parameters->get< WaterPropertyTables >() != nullptr )
  {
    return parameters;
  }
  return std::make_unique< WaterPropertyTables >( std::move( parameters ) );
}

integer WaterPropertyTables::findWaterIndex( ComponentProperties const & componentProperties )
{
  arrayView1d< integer const > const componentTypes = componentProperties.getComponentType();
  for( integer ic = 0; ic < componentTypes.size(); ++ic )
  {
    if( isComponentType( componentTypes[ic], ComponentType::Water ) )
    {
      return ic;
    }
  }
  return -1;
}

void WaterPropertyTables::registerParametersImpl( MultiFluidBase * fluid )
{
  fluid->registerWrapper( viewKeyStruct::waterDensityTableString(), &m_waterDensityTableName ).
    setInputFlag( dataRepository::InputFlags::OPTIONAL ).
    setDescription( "Name of a 2D table function of pressure [Pa] and temperature [K] giving the mass density [kg/m3] "
                    "of liquid water. When set, it replaces the equation-of-state density of the water component "
                    "in the aqueous phase." );

  fluid->registerWrapper( viewKeyStruct::waterViscosityTableString(), &m_waterViscosityTableName ).
    setInputFlag( dataRepository::InputFlags::OPTIONAL ).
    setDescription( "Name of a 2D table function of pressure [Pa] and temperature [K] giving the viscosity [Pa.s] "
                    "of liquid water. It is blended into the aqueous phase viscosity by the water mole fraction. "
                    "It requires the water density table." );
}

void WaterPropertyTables::postInputInitializationImpl( MultiFluidBase const * fluid,
                                                       ComponentProperties const & componentProperties )
{
  integer const numPhases = fluid->numFluidPhases();
  string_array const & phaseNames = fluid->phaseNames();
  m_phaseTypes.resize( numPhases );
  bool hasAqueous = false;
  for( integer ip = 0; ip < numPhases; ++ip )
  {
    m_phaseTypes[ip] = getPhaseTypeFromName( phaseNames[ip] );
    hasAqueous = hasAqueous || m_phaseTypes[ip] == PhaseType::AQUEOUS;
  }

  if( m_waterDensityTableName.empty() && m_waterViscosityTableName.empty() )
  {
    return;
  }

  GEOS_THROW_IF( findWaterIndex( componentProperties ) < 0,
                 GEOS_FMT( "{}: the water property tables require a water component named H2O.", fluid->getFullName() ),
                 InputError, fluid->getDataContext() );
  GEOS_THROW_IF( !hasAqueous,
                 GEOS_FMT( "{}: the water property tables require an aqueous phase.", fluid->getFullName() ),
                 InputError, fluid->getDataContext() );
  GEOS_THROW_IF( m_waterDensityTableName.empty(),
                 GEOS_FMT( "{}: '{}' requires '{}'.", fluid->getFullName(),
                           viewKeyStruct::waterViscosityTableString(), viewKeyStruct::waterDensityTableString() ),
                 InputError, fluid->getDataContext() );

  for( string const & tableName : {m_waterDensityTableName, m_waterViscosityTableName} )
  {
    if( tableName.empty() )
    {
      continue;
    }
    TableFunction * const table = FunctionManager::getInstance().getGroupPointer< TableFunction >( tableName );
    GEOS_THROW_IF( table == nullptr,
                   GEOS_FMT( "{}: table function {} not found.", fluid->getFullName(), tableName ),
                   InputError, fluid->getDataContext() );
    table->initializeFunction();
    GEOS_THROW_IF_NE_MSG( table->numDimensions(), 2,
                          GEOS_FMT( "{}: table function {} must have two dimensions (pressure and temperature).",
                                    fluid->getFullName(), tableName ),
                          InputError, fluid->getDataContext() );
  }
}

} // end namespace compositional

} // end namespace constitutive

} // end namespace geos
