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
 * @file WaterPropertyTables.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_PARAMETERS_WATERPROPERTYTABLES_HPP_
#define GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_PARAMETERS_WATERPROPERTYTABLES_HPP_

#include "ModelParameters.hpp"
#include "PhaseType.hpp"
#include "common/DataTypes.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

/**
 * @brief Optional (pressure, temperature) tables of liquid water properties which replace the
 * equation-of-state water contribution in the aqueous phase.
 */
class WaterPropertyTables : public ModelParameters
{
public:
  WaterPropertyTables( std::unique_ptr< ModelParameters > parameters );
  ~WaterPropertyTables() override = default;

  static std::unique_ptr< ModelParameters > create( std::unique_ptr< ModelParameters > parameters );

  /**
   * @brief Find the water component
   * @param[in] componentProperties the component properties
   * @return the index of the first water component, or -1 if there is none
   */
  static integer findWaterIndex( ComponentProperties const & componentProperties );

  /**
   * @brief Check if the table applies to a phase
   * @param[in] phaseIndex the phase index
   * @return true if the phase is aqueous
   */
  bool isAqueousPhase( integer const phaseIndex ) const
  {
    return 0 <= phaseIndex && phaseIndex < m_phaseTypes.size() && m_phaseTypes[phaseIndex] == PhaseType::AQUEOUS;
  }

  struct viewKeyStruct
  {
    static constexpr char const * waterDensityTableString() { return "waterDensityTable"; }
    static constexpr char const * waterViscosityTableString() { return "waterViscosityTable"; }
  };

  /// Name of the table of the mass density [kg/m3] of liquid water
  string m_waterDensityTableName;

  /// Name of the table of the viscosity [Pa.s] of liquid water
  string m_waterViscosityTableName;

  array1d< PhaseType > m_phaseTypes;

protected:
  void registerParametersImpl( MultiFluidBase * fluid ) override;

  void postInputInitializationImpl( MultiFluidBase const * fluid, ComponentProperties const & componentProperties ) override;
};

} // end namespace compositional

} // end namespace constitutive

} // end namespace geos

#endif //GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_PARAMETERS_WATERPROPERTYTABLES_HPP_
