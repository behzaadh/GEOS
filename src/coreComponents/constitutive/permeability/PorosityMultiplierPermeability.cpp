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
 * @file PorosityMultiplierPermeability.cpp
 */

#include "PorosityMultiplierPermeability.hpp"
#include "constitutive/permeability/PermeabilityFields.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{

PorosityMultiplierPermeability::PorosityMultiplierPermeability( string const & name, Group * const parent ):
  PermeabilityBase( name, parent )
{
  registerWrapper( viewKeyStruct::permeabilityComponentsString(), &m_permeabilityComponents ).
    setInputFlag( InputFlags::REQUIRED ).
    setRestartFlags( RestartFlags::NO_WRITE ).
    setDescription( "xx, yy and zz components of the initial diagonal permeability tensor, "
                    "used where the permeability field is not set by a field specification or the mesh." );

  registerWrapper( viewKeyStruct::multiplierModelString(), &m_model ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Porosity-permeability relation giving the multiplier k/k0 applied to the initial permeability. Valid options:\n* " +
                    EnumStrings< PorosityMultiplierModel >::concat( "\n* " ) +
                    "\nKozenyCarman: k/k0 = [phi^3/(1-phi)^2] / [phi0^3/(1-phi0)^2]; "
                    "KozenyPoiseuille: k/k0 = (1 + dPhi/phi0)^3 / (1 + dPhi), dPhi = phi - phi0; "
                    "PolynomialLaw: k/k0 = (phi/phi0)^exponent." );

  registerWrapper( viewKeyStruct::exponentString(), &m_exponent ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( 3.0 ).
    setDescription( "Exponent of the PolynomialLaw relation (not used by the other relations)." );

  registerWrapper( viewKeyStruct::minMultiplierString(), &m_minMultiplier ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( 0.0 ).
    setDescription( "Lower bound of the permeability multiplier k/k0." );

  registerWrapper( viewKeyStruct::maxMultiplierString(), &m_maxMultiplier ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( 1.0e10 ).
    setDescription( "Upper bound of the permeability multiplier k/k0." );

  registerWrapper( viewKeyStruct::initialPermeabilityString(), &m_initialPermeability ).
    setApplyDefaultValue( -1.0 ). // negative: k0 has not been stored yet
    setPlotLevel( PlotLevel::LEVEL_0 ).
    setRestartFlags( RestartFlags::WRITE_AND_READ ).
    setDescription( "Permeability at the start of the simulation (k0), stored the first time the state is initialized." );

  registerField< fields::permeability::permeabilityMultiplier >( &m_permeabilityMultiplier ).
    setPlotLevel( PlotLevel::LEVEL_0 );
}

std::unique_ptr< ConstitutiveBase >
PorosityMultiplierPermeability::deliverClone( string const & name,
                                              Group * const parent ) const
{
  return PermeabilityBase::deliverClone( name, parent );
}

void PorosityMultiplierPermeability::postInputInitialization()
{
  GEOS_THROW_IF( m_exponent < 0.0,
                 GEOS_FMT( "The exponent must be non-negative, got {}", m_exponent ),
                 InputError, getDataContext() );

  GEOS_THROW_IF( m_minMultiplier < 0.0 || m_maxMultiplier <= m_minMultiplier,
                 GEOS_FMT( "The multiplier bounds must satisfy 0 <= {} < {}, got {} and {}",
                           viewKeyStruct::minMultiplierString(), viewKeyStruct::maxMultiplierString(),
                           m_minMultiplier, m_maxMultiplier ),
                 InputError, getDataContext() );
}

void PorosityMultiplierPermeability::allocateConstitutiveData( Group & parent,
                                                               localIndex const numPts )
{
  // NOTE: enforcing 1 quadrature point
  m_initialPermeability.resize( 0, 3 );
  m_permeabilityMultiplier.resize( 0, 1, 3 );

  PermeabilityBase::allocateConstitutiveData( parent, numPts );

  integer constexpr numQuad = 1;
  for( localIndex ei = 0; ei < parent.size(); ++ei )
  {
    for( integer dim = 0; dim < 3; ++dim )
    {
      m_initialPermeability[ei][dim] = -1.0;
    }
    for( localIndex q = 0; q < numQuad; ++q )
    {
      for( integer dim = 0; dim < 3; ++dim )
      {
        m_permeability[ei][q][dim] = m_permeabilityComponents[dim];
        m_permeabilityMultiplier[ei][q][dim] = 1.0;
      }
    }
  }
}

void PorosityMultiplierPermeability::initializeState() const
{
  localIndex const numE = m_permeability.size( 0 );
  integer constexpr numQuad = 1; // NOTE: enforcing 1 quadrature point

  arrayView3d< real64 > const permView = m_permeability.toView();
  arrayView3d< real64 > const dPermView = m_dPerm_dPressure.toView();
  arrayView3d< real64 > const multView = m_permeabilityMultiplier.toView();
  arrayView2d< real64 > const initPermView = m_initialPermeability.toView();
  real64 const permComponents[3] = { m_permeabilityComponents[0],
                                     m_permeabilityComponents[1],
                                     m_permeabilityComponents[2] };

  forAll< parallelDevicePolicy<> >( numE, [=] GEOS_HOST_DEVICE ( localIndex const ei )
  {
    for( localIndex q = 0; q < numQuad; ++q )
    {
      for( integer dim = 0; dim < 3; ++dim )
      {
        if( initPermView[ei][dim] < 0 )
        {
          // First initialization: the current permeability is the reference k0 of the multiplier.
          // The default value is -1 so if it still -1 it needs to be set to something physical
          initPermView[ei][dim] = permView[ei][q][dim] < 0 ? permComponents[dim] : permView[ei][q][dim];
        }
        // This function can be called again during the simulation (e.g. by the poromechanics initialization task).
        // The permeability may then already contain the multiplier, so k0 is never overwritten: the permeability goes
        // back to k0, consistently with the porosity that is reset to its reference value phi0.
        permView[ei][q][dim] = initPermView[ei][dim];
        dPermView[ei][q][dim] = 0.0;
        multView[ei][q][dim] = 1.0;
      }
    }
  } );
}

REGISTER_CATALOG_ENTRY( ConstitutiveBase, PorosityMultiplierPermeability, string const &, Group * const )

}
} /* namespace geos */
