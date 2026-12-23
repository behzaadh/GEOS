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
 * @file testWaterPropertyTables.cpp
 */

// Source includes
#include "codingUtilities/UnitTestUtilities.hpp"
#include "constitutive/fluid/multifluid/compositional/models/CompositionalDensity.hpp"
#include "constitutive/fluid/multifluid/compositional/models/LohrenzBrayClarkViscosity.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/CriticalVolume.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/EquationOfState.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/WaterPropertyTables.hpp"

#include "TestFluid.hpp"
#include "TestFluidUtilities.hpp"

#include "functions/FunctionManager.hpp"
#include "functions/TableFunction.hpp"
#include "common/Units.hpp"

#include <conduit.hpp>

using namespace geos::constitutive::compositional;

namespace geos
{
namespace testing
{

// Aqueous-phase water density and viscosity taken from (pressure, temperature) tables
class WaterPropertyTablesTest : public ::testing::Test
{
  static constexpr integer numComps = 6;
  static constexpr integer numDofs = numComps + 2;
  static constexpr integer waterIndex = 2;
  static constexpr integer liquidPhase = 0;
  static constexpr integer aqueousPhase = 2;
  static constexpr real64 relTol = 1.0e-8;
  static constexpr real64 absTol = 1.0e-10;
  using Deriv = geos::constitutive::multifluid::DerivativeOffset;

  // Tables are linear in P and T so that interpolation is exact
  static real64 tableDensity( real64 const p, real64 const t )
  {
    return 1020.0 + 1.0e-7 * (p - 1.0e7) - 0.5 * (t - 300.0);
  }

  static real64 tableViscosity( real64 const p, real64 const t )
  {
    return 1.0e-3 - 5.0e-6 * (t - 300.0) + 1.0e-12 * (p - 1.0e7);
  }

public:
  WaterPropertyTablesTest()
    : m_parent( "parent", m_node ),
    m_fluid( TestFluid< numComps >::create( {Fluid::CO2, Fluid::N2, Fluid::H2O, Fluid::CH4, Fluid::H2S, Fluid::C5H12} ) )
  {
    m_functionManager = std::make_unique< FunctionManager >( "FunctionManager", &m_parent );

    array1d< real64_array > coordinates( 2 );
    for( real64 const p : {1.0e6, 5.0e6, 2.0e7, 5.0e7} )
    {
      coordinates[0].emplace_back( p );
    }
    for( real64 const t : {280.0, 320.0, 400.0} )
    {
      coordinates[1].emplace_back( t );
    }
    createTable( "waterDensityTestTable", coordinates, tableDensity );
    createTable( "waterViscosityTestTable", coordinates, tableViscosity );

    ComponentProperties const & componentProperties = m_fluid->getComponentProperties();
    m_parameters = CompositionalDensity::createParameters( std::make_unique< ModelParameters >() );
    m_parameters = LohrenzBrayClarkViscosity::createParameters( std::move( m_parameters ) );

    auto * equationOfState = const_cast< EquationOfState * >(m_parameters->get< EquationOfState >());
    for( integer ip = 0; ip < 3; ++ip )
    {
      equationOfState->m_equationsOfStateNames.emplace_back( "PengRobinson" );
    }
    auto * criticalVolume = const_cast< CriticalVolume * >(m_parameters->get< CriticalVolume >());
    criticalVolume->m_componentCriticalVolume.resize( numComps );
    TestFluid< numComps >::populateArray( criticalVolume->m_componentCriticalVolume, m_fluid->criticalVolume );

    m_tables = const_cast< WaterPropertyTables * >(m_parameters->get< WaterPropertyTables >());
    m_tables->m_phaseTypes.resize( 3 );
    m_tables->m_phaseTypes[0] = PhaseType::LIQUID;
    m_tables->m_phaseTypes[1] = PhaseType::VAPOUR;
    m_tables->m_phaseTypes[2] = PhaseType::AQUEOUS;

    // Models created before the table names are set do not use the tables
    m_baseDensity = std::make_unique< CompositionalDensity >( "baseDensity", componentProperties, aqueousPhase, *m_parameters );
    m_baseViscosity = std::make_unique< LohrenzBrayClarkViscosity >( "baseViscosity", componentProperties, aqueousPhase, *m_parameters );
    m_baseLiquidDensity = std::make_unique< CompositionalDensity >( "baseLiquidDensity", componentProperties, liquidPhase, *m_parameters );
    m_baseLiquidViscosity = std::make_unique< LohrenzBrayClarkViscosity >( "baseLiquidViscosity", componentProperties, liquidPhase, *m_parameters );

    m_tables->m_waterDensityTableName = "waterDensityTestTable";
    m_tables->m_waterViscosityTableName = "waterViscosityTestTable";
    m_density = std::make_unique< CompositionalDensity >( "density", componentProperties, aqueousPhase, *m_parameters );
    m_viscosity = std::make_unique< LohrenzBrayClarkViscosity >( "viscosity", componentProperties, aqueousPhase, *m_parameters );
    m_liquidDensity = std::make_unique< CompositionalDensity >( "liquidDensity", componentProperties, liquidPhase, *m_parameters );
    m_liquidViscosity = std::make_unique< LohrenzBrayClarkViscosity >( "liquidViscosity", componentProperties, liquidPhase, *m_parameters );
  }

  struct Result
  {
    Result(): dMolarDensity( numDofs ), dMassDensity( numDofs ), dViscosity( numDofs ) {}

    real64 molarDensity{};
    real64 massDensity{};
    real64 viscosity{};
    stackArray1d< real64, numDofs > dMolarDensity;
    stackArray1d< real64, numDofs > dMassDensity;
    stackArray1d< real64, numDofs > dViscosity;
  };

  Result evaluate( CompositionalDensity const & density,
                   LohrenzBrayClarkViscosity const & viscosity,
                   real64 const pressure,
                   real64 const temperature,
                   arraySlice1d< real64 const > const & composition ) const
  {
    Result result;
    auto componentProperties = m_fluid->createKernelWrapper();
    density.createKernelWrapper().compute( componentProperties, pressure, temperature, composition,
                                           result.molarDensity, result.dMolarDensity.toSlice(),
                                           result.massDensity, result.dMassDensity.toSlice(), false );
    viscosity.createKernelWrapper().compute( componentProperties, pressure, temperature, composition,
                                             result.massDensity, result.dMassDensity.toSliceConst(),
                                             result.viscosity, result.dViscosity.toSlice(), false );
    return result;
  }

  void testPureWater()
  {
    stackArray1d< real64, numComps > composition( numComps );
    LvArray::forValuesInSlice( composition.toSlice(), []( real64 & v ){ v = 0.0; } );
    composition[waterIndex] = 1.0;
    real64 const pressure = 1.2e7;
    real64 const temperature = 355.0;

    Result const result = evaluate( *m_density, *m_viscosity, pressure, temperature, composition.toSliceConst() );
    checkRelativeError( result.massDensity, tableDensity( pressure, temperature ), relTol, absTol );
    checkRelativeError( result.dMassDensity[Deriv::dP], 1.0e-7, relTol, absTol );
    checkRelativeError( result.dMassDensity[Deriv::dT], -0.5, relTol, absTol );
    checkRelativeError( result.viscosity, tableViscosity( pressure, temperature ), relTol, absTol );
  }

  void testMixture()
  {
    stackArray1d< real64, numComps > composition;
    TestFluid< numComps >::createArray( composition, Feed< numComps >{0.01, 0.002, 0.9, 0.05, 0.03, 0.008} );
    stackArray1d< real64, numComps > pure( numComps );
    LvArray::forValuesInSlice( pure.toSlice(), []( real64 & v ){ v = 0.0; } );
    pure[waterIndex] = 1.0;
    real64 const pressure = 3.0e7;
    real64 const temperature = 340.0;
    real64 const waterFraction = composition[waterIndex];
    real64 const waterMolarWeight = m_fluid->molecularWeight[waterIndex];

    Result const base = evaluate( *m_baseDensity, *m_baseViscosity, pressure, temperature, composition.toSliceConst() );
    Result const basePure = evaluate( *m_baseDensity, *m_baseViscosity, pressure, temperature, pure.toSliceConst() );
    Result const result = evaluate( *m_density, *m_viscosity, pressure, temperature, composition.toSliceConst() );

    // Molar volume correction
    real64 const tableVolume = waterMolarWeight / tableDensity( pressure, temperature );
    real64 const expectedVolume = 1.0 / base.molarDensity + waterFraction * (tableVolume - 1.0 / basePure.molarDensity);
    checkRelativeError( result.molarDensity, 1.0 / expectedVolume, relTol, absTol );

    // Viscosity blending uses the pure-water LBC viscosity at the tabulated water density
    real64 const pureTableDensity = tableDensity( pressure, temperature );
    real64 const pureTableViscosity = tableViscosity( pressure, temperature );
    auto componentProperties = m_fluid->createKernelWrapper();
    auto baseViscosityKernel = m_baseViscosity->createKernelWrapper();
    Result baseAtResultDensity;
    baseViscosityKernel.compute( componentProperties, pressure, temperature, composition.toSliceConst(),
                                 result.massDensity, result.dMassDensity.toSliceConst(),
                                 baseAtResultDensity.viscosity, baseAtResultDensity.dViscosity.toSlice(), false );
    Result purePhase;
    stackArray1d< real64, numDofs > noDensityDerivs( numDofs );
    LvArray::forValuesInSlice( noDensityDerivs.toSlice(), []( real64 & v ){ v = 0.0; } );
    baseViscosityKernel.compute( componentProperties, pressure, temperature, pure.toSliceConst(),
                                 pureTableDensity, noDensityDerivs.toSliceConst(),
                                 purePhase.viscosity, purePhase.dViscosity.toSlice(), false );
    real64 const expectedViscosity = baseAtResultDensity.viscosity * pow( pureTableViscosity / purePhase.viscosity, waterFraction );
    checkRelativeError( result.viscosity, expectedViscosity, relTol, absTol );

    // Phases other than the aqueous phase are unchanged
    Result const liquidBase = evaluate( *m_baseLiquidDensity, *m_baseLiquidViscosity, pressure, temperature, composition.toSliceConst() );
    Result const liquidTable = evaluate( *m_liquidDensity, *m_liquidViscosity, pressure, temperature, composition.toSliceConst() );
    checkRelativeError( liquidTable.molarDensity, liquidBase.molarDensity, relTol, absTol );
    checkRelativeError( liquidTable.viscosity, liquidBase.viscosity, relTol, absTol );
  }

  void testDerivatives()
  {
    stackArray1d< real64, numComps > composition;
    TestFluid< numComps >::createArray( composition, Feed< numComps >{0.01, 0.002, 0.9, 0.05, 0.03, 0.008} );
    real64 const pressure = 3.0e7;
    real64 const temperature = 340.0;
    Result const result = evaluate( *m_density, *m_viscosity, pressure, temperature, composition.toSliceConst() );

    auto const check = [&]( real64 const x, real64 const dx, auto const getValue, auto const analytical, auto const perturb )
    {
      internal::testNumericalDerivative( x, dx, analytical, [&]( real64 const v ){
        stackArray1d< real64, numComps > z( numComps );
        for( integer ic = 0; ic < numComps; ++ic )
        {
          z[ic] = composition[ic];
        }
        real64 p = pressure;
        real64 t = temperature;
        perturb( v, p, t, z );
        Result const r = evaluate( *m_density, *m_viscosity, p, t, z.toSliceConst() );
        return getValue( r );
      } );
    };

    auto const molarDensity = []( Result const & r ){ return r.molarDensity; };
    auto const massDensity = []( Result const & r ){ return r.massDensity; };
    auto const viscosity = []( Result const & r ){ return r.viscosity; };
    auto const perturbP = []( real64 const v, real64 & p, real64 &, auto & ){ p = v; };
    auto const perturbT = []( real64 const v, real64 &, real64 & t, auto & ){ t = v; };

    check( pressure, 1.0e-4 * pressure, molarDensity, result.dMolarDensity[Deriv::dP], perturbP );
    check( pressure, 1.0e-4 * pressure, massDensity, result.dMassDensity[Deriv::dP], perturbP );
    check( pressure, 1.0e-4 * pressure, viscosity, result.dViscosity[Deriv::dP], perturbP );
    check( temperature, 1.0e-5 * temperature, molarDensity, result.dMolarDensity[Deriv::dT], perturbT );
    check( temperature, 1.0e-5 * temperature, massDensity, result.dMassDensity[Deriv::dT], perturbT );
    check( temperature, 1.0e-5 * temperature, viscosity, result.dViscosity[Deriv::dT], perturbT );
    for( integer ic = 0; ic < numComps; ++ic )
    {
      auto const perturbC = [ic]( real64 const v, real64 &, real64 &, auto & z ){ z[ic] += v; };
      check( 0.0, 1.0e-6, molarDensity, result.dMolarDensity[Deriv::dC+ic], perturbC );
      check( 0.0, 1.0e-6, massDensity, result.dMassDensity[Deriv::dC+ic], perturbC );
      check( 0.0, 1.0e-6, viscosity, result.dViscosity[Deriv::dC+ic], perturbC );
    }
  }

private:
  template< typename FUNC >
  void createTable( string const & name, array1d< real64_array > const & coordinates, FUNC const & func )
  {
    real64_array values;
    for( real64 const t : coordinates[1] )
    {
      for( real64 const p : coordinates[0] )
      {
        values.emplace_back( func( p, t ) );
      }
    }
    auto * table = dynamicCast< TableFunction * >( FunctionManager::getInstance().createChild( "TableFunction", name ) );
    table->setInputVarNames( {"pressure", "temperature"} );
    table->setTableCoordinates( coordinates, {units::Pressure, units::Temperature} );
    table->setTableValues( values, units::Dimensionless );
    table->setInterpolationMethod( TableFunction::InterpolationType::Linear );
    table->initializeFunction();
  }

  conduit::Node m_node;
  dataRepository::Group m_parent;
  std::unique_ptr< FunctionManager > m_functionManager{};
  std::unique_ptr< TestFluid< numComps > > m_fluid{};
  std::unique_ptr< ModelParameters > m_parameters{};
  WaterPropertyTables * m_tables{};
  std::unique_ptr< CompositionalDensity > m_baseDensity{};
  std::unique_ptr< LohrenzBrayClarkViscosity > m_baseViscosity{};
  std::unique_ptr< CompositionalDensity > m_baseLiquidDensity{};
  std::unique_ptr< LohrenzBrayClarkViscosity > m_baseLiquidViscosity{};
  std::unique_ptr< CompositionalDensity > m_density{};
  std::unique_ptr< LohrenzBrayClarkViscosity > m_viscosity{};
  std::unique_ptr< CompositionalDensity > m_liquidDensity{};
  std::unique_ptr< LohrenzBrayClarkViscosity > m_liquidViscosity{};
};

TEST_F( WaterPropertyTablesTest, pureWaterRecoversTables )
{
  testPureWater();
}

TEST_F( WaterPropertyTablesTest, mixtureCorrection )
{
  testMixture();
}

TEST_F( WaterPropertyTablesTest, derivatives )
{
  testDerivatives();
}

} // testing

} // geos
