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
 * @file PorosityMultiplierPermeability.hpp
 */

#ifndef GEOS_CONSTITUTIVE_PERMEABILITY_POROSITYMULTIPLIERPERMEABILITY_HPP_
#define GEOS_CONSTITUTIVE_PERMEABILITY_POROSITYMULTIPLIERPERMEABILITY_HPP_

#include "constitutive/permeability/PermeabilityBase.hpp"


namespace geos
{
namespace constitutive
{

/**
 * @brief Porosity-permeability relation used to compute the permeability multiplier k/k0.
 */
enum class PorosityMultiplierModel : integer
{
  KozenyCarman,     ///< k/k0 = [ phi^3 / (1-phi)^2 ] / [ phi0^3 / (1-phi0)^2 ]
  KozenyPoiseuille, ///< k/k0 = ( 1 + dPhi/phi0 )^3 / ( 1 + dPhi ), with dPhi = phi - phi0
  PolynomialLaw     ///< k/k0 = ( phi/phi0 )^p
};

/// Strings for PorosityMultiplierModel
ENUM_STRINGS( PorosityMultiplierModel,
              "KozenyCarman",
              "KozenyPoiseuille",
              "PolynomialLaw" );

/**
 * @brief Kernel wrapper of the porosity-multiplier permeability.
 *
 * The permeability is the initial permeability k0 times a scalar multiplier m(phi, phi0),
 * applied equally to the three diagonal components. phi is the current matrix porosity
 * (in poromechanics: the strain-dependent Biot porosity averaged over the quadrature points)
 * and phi0 is the porosity at the start of the simulation.
 */
class PorosityMultiplierPermeabilityUpdate : public PermeabilityBaseUpdate
{
public:

  PorosityMultiplierPermeabilityUpdate( arrayView3d< real64 > const & permeability,
                                        arrayView3d< real64 > const & dPerm_dPressure,
                                        arrayView3d< real64 > const & permeabilityMultiplier,
                                        arrayView2d< real64 const > const & initialPermeability,
                                        PorosityMultiplierModel const model,
                                        real64 const exponent,
                                        real64 const minMultiplier,
                                        real64 const maxMultiplier )
    : PermeabilityBaseUpdate( permeability, dPerm_dPressure ),
    m_permeabilityMultiplier( permeabilityMultiplier ),
    m_initialPermeability( initialPermeability ),
    m_model( model ),
    m_exponent( exponent ),
    m_minMultiplier( minMultiplier ),
    m_maxMultiplier( maxMultiplier )
  {}

  /**
   * @brief Compute the permeability multiplier and its derivative with respect to porosity
   * @param[in] porosity current porosity
   * @param[in] initialPorosity porosity at the start of the simulation
   * @param[out] multiplier the permeability multiplier k/k0
   * @param[out] dMultiplier_dPorosity derivative of the multiplier with respect to porosity
   */
  GEOS_HOST_DEVICE
  void computeMultiplier( real64 const porosity,
                          real64 const initialPorosity,
                          real64 & multiplier,
                          real64 & dMultiplier_dPorosity ) const;

  /**
   * @brief Update the permeability of element k from the current and initial porosities
   * @param[in] k element index
   * @param[in] porosity current porosity (element average)
   * @param[in] initialPorosity initial porosity (element average)
   * @param[in] dPorosity_dPressure derivative of the porosity with respect to pressure (element average)
   */
  GEOS_HOST_DEVICE
  void updateFromPorosity( localIndex const k,
                           real64 const porosity,
                           real64 const initialPorosity,
                           real64 const dPorosity_dPressure ) const
  {
    real64 multiplier = 1.0;
    real64 dMultiplier_dPorosity = 0.0;
    computeMultiplier( porosity, initialPorosity, multiplier, dMultiplier_dPorosity );

    for( integer i = 0; i < 3; ++i )
    {
      m_permeability[k][0][i] = m_initialPermeability[k][i] * multiplier;
      m_dPerm_dPressure[k][0][i] = m_initialPermeability[k][i] * dMultiplier_dPorosity * dPorosity_dPressure;
      m_permeabilityMultiplier[k][0][i] = multiplier;
    }
  }

private:

  /// Permeability multiplier k/k0
  arrayView3d< real64 > m_permeabilityMultiplier;

  /// Permeability at the start of the simulation (k0)
  arrayView2d< real64 const > m_initialPermeability;

  /// Porosity-permeability relation
  PorosityMultiplierModel m_model;

  /// Exponent of the polynomial law
  real64 m_exponent;

  /// Lower bound of the multiplier
  real64 m_minMultiplier;

  /// Upper bound of the multiplier
  real64 m_maxMultiplier;
};


/**
 * @brief Matrix permeability updated from the porosity change: k = k0 * m(phi, phi0).
 *
 * In fully coupled poromechanics (PorousSolid), the update is driven by the strain-dependent porosity computed
 * by the poromechanics kernel. Poromechanics solvers that do not do this update (sequential coupling, solvers with
 * fractures) reject this model. Without a poromechanics solver, the permeability stays at its initial value.
 */
class PorosityMultiplierPermeability : public PermeabilityBase
{
public:

  PorosityMultiplierPermeability( string const & name, dataRepository::Group * const parent );

  std::unique_ptr< ConstitutiveBase > deliverClone( string const & name,
                                                    dataRepository::Group * const parent ) const override;

  static string catalogName() { return "PorosityMultiplierPermeability"; }

  virtual string getCatalogName() const override { return catalogName(); }

  virtual void allocateConstitutiveData( dataRepository::Group & parent,
                                         localIndex const numPts ) override;

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = PorosityMultiplierPermeabilityUpdate;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const
  {
    return KernelWrapper( m_permeability,
                          m_dPerm_dPressure,
                          m_permeabilityMultiplier,
                          m_initialPermeability.toViewConst(),
                          m_model,
                          m_exponent,
                          m_minMultiplier,
                          m_maxMultiplier );
  }

  struct viewKeyStruct : public PermeabilityBase::viewKeyStruct
  {
    static constexpr char const * permeabilityComponentsString() { return "permeabilityComponents"; }
    static constexpr char const * multiplierModelString() { return "multiplierModel"; }
    static constexpr char const * exponentString() { return "exponent"; }
    static constexpr char const * minMultiplierString() { return "minMultiplier"; }
    static constexpr char const * maxMultiplierString() { return "maxMultiplier"; }
    static constexpr char const * initialPermeabilityString() { return "initialPermeability"; }
  };

  /**
   * @brief Store the initial permeability k0 the first time it is called, and reset the permeability to k0
   *
   * Later calls (re-initialization during the simulation) keep k0.
   */
  virtual void initializeState() const override final;

protected:

  virtual void postInputInitialization() override;

private:

  /// Default xx, yy and zz components of the permeability (used where no field is given)
  R1Tensor m_permeabilityComponents;

  /// Porosity-permeability relation
  PorosityMultiplierModel m_model;

  /// Exponent of the polynomial law
  real64 m_exponent;

  /// Lower bound of the multiplier
  real64 m_minMultiplier;

  /// Upper bound of the multiplier
  real64 m_maxMultiplier;

  /// Permeability at the start of the simulation (k0)
  array2d< real64 > m_initialPermeability;

  /// Permeability multiplier k/k0
  array3d< real64 > m_permeabilityMultiplier;
};


GEOS_HOST_DEVICE
inline
void PorosityMultiplierPermeabilityUpdate::computeMultiplier( real64 const porosity,
                                                              real64 const initialPorosity,
                                                              real64 & multiplier,
                                                              real64 & dMultiplier_dPorosity ) const
{
  // keep the porosities strictly inside (0,1) to avoid divisions by zero
  real64 constexpr eps = 1e-8;
  real64 const phi0 = LvArray::math::min( LvArray::math::max( initialPorosity, eps ), 1.0 - eps );
  bool const phiIsClamped = ( porosity < eps ) || ( porosity > 1.0 - eps );
  real64 const phi = LvArray::math::min( LvArray::math::max( porosity, eps ), 1.0 - eps );

  switch( m_model )
  {
    case PorosityMultiplierModel::KozenyCarman:
    {
      // m = [ phi^3 / (1-phi)^2 ] / [ phi0^3 / (1-phi0)^2 ]
      real64 const f = phi * phi * phi / ( ( 1.0 - phi ) * ( 1.0 - phi ) );
      real64 const f0 = phi0 * phi0 * phi0 / ( ( 1.0 - phi0 ) * ( 1.0 - phi0 ) );
      multiplier = f / f0;
      // d/dphi [ phi^3 (1-phi)^-2 ] = f * ( 3/phi + 2/(1-phi) )
      dMultiplier_dPorosity = multiplier * ( 3.0 / phi + 2.0 / ( 1.0 - phi ) );
      break;
    }
    case PorosityMultiplierModel::KozenyPoiseuille:
    {
      // m = ( 1 + dPhi/phi0 )^3 / ( 1 + dPhi ), dPhi = phi - phi0
      real64 const dPhi = phi - phi0;
      real64 const ratio = 1.0 + dPhi / phi0;  // = phi / phi0
      real64 const denom = 1.0 + dPhi;
      multiplier = ratio * ratio * ratio / denom;
      dMultiplier_dPorosity = multiplier * ( 3.0 / ( phi0 * ratio ) - 1.0 / denom );
      break;
    }
    case PorosityMultiplierModel::PolynomialLaw:
    {
      // m = ( phi/phi0 )^p
      real64 const ratio = phi / phi0;
      multiplier = pow( ratio, m_exponent );
      dMultiplier_dPorosity = m_exponent * multiplier / phi;
      break;
    }
    default:
    {
      multiplier = 1.0;
      dMultiplier_dPorosity = 0.0;
    }
  }

  if( phiIsClamped )
  {
    dMultiplier_dPorosity = 0.0;
  }

  if( multiplier < m_minMultiplier )
  {
    multiplier = m_minMultiplier;
    dMultiplier_dPorosity = 0.0;
  }
  else if( multiplier > m_maxMultiplier )
  {
    multiplier = m_maxMultiplier;
    dMultiplier_dPorosity = 0.0;
  }
}

}/* namespace constitutive */

} /* namespace geos */


#endif //GEOS_CONSTITUTIVE_PERMEABILITY_POROSITYMULTIPLIERPERMEABILITY_HPP_
