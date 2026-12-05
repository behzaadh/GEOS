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
 * @file PressureTemperatureTable.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_PRESSURETEMPERATURETABLE_HPP_
#define GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_PRESSURETEMPERATURETABLE_HPP_

#include "common/DataTypes.hpp"
#include "functions/TableFunction.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

/**
 * @brief Kernel wrapper evaluating a 2D table function of pressure and temperature, whatever the order of its inputs
 */
class PressureTemperatureTable
{
public:
  PressureTemperatureTable() = default;

  /**
   * @brief Constructor
   * @param[in] table the 2D table function, with input variables named "pressure" and "temperature"
   */
  explicit PressureTemperatureTable( TableFunction const & table ):
    m_table( table.createKernelWrapper() )
  {
    string_array const & inputVarNames = table.getWrapper< string_array >( dataRepository::keys::inputVarNames ).reference();
    if( inputVarNames.size() == 2 && inputVarNames[0] == "temperature" )
    {
      m_pressureIndex = 1;
      m_temperatureIndex = 0;
    }
  }

  /**
   * @brief Interpolate in the table
   * @param[in] pressure the pressure [Pa]
   * @param[in] temperature the temperature [K]
   * @param[out] dValue_dP the derivative of the value with respect to pressure
   * @param[out] dValue_dT the derivative of the value with respect to temperature
   * @return the interpolated value
   */
  GEOS_HOST_DEVICE
  real64 compute( real64 const pressure,
                  real64 const temperature,
                  real64 & dValue_dP,
                  real64 & dValue_dT ) const
  {
    real64 input[2]{};
    input[m_pressureIndex] = pressure;
    input[m_temperatureIndex] = temperature;
    real64 derivatives[2]{};
    real64 const value = m_table.compute( input, derivatives );
    dValue_dP = derivatives[m_pressureIndex];
    dValue_dT = derivatives[m_temperatureIndex];
    return value;
  }

  void move( LvArray::MemorySpace const space, bool const touch )
  {
    m_table.move( space, touch );
  }

private:
  TableFunction::KernelWrapper m_table;
  integer m_pressureIndex{0};
  integer m_temperatureIndex{1};
};

} // namespace compositional

} // namespace constitutive

} // namespace geos

#endif //GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_PRESSURETEMPERATURETABLE_HPP_
