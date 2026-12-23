.. _PorosityMultiplierPermeability:


####################################################
Porosity Multiplier Permeability Model
####################################################


Overview
======================

In the input file, this model is selected with the ``<PorosityMultiplierPermeability>`` XML tag.
It updates the matrix permeability with the porosity change caused by deformation in fully coupled
poromechanics. The permeability is the initial permeability :math:`\mathbf{k}_0` times a scalar multiplier
that is applied equally to the three diagonal components:

.. math::
   \mathbf{k} = m(\phi, \phi_0) \, \mathbf{k}_0

Here :math:`\phi` is the current porosity of the cell and :math:`\phi_0` its porosity at the start of the
simulation. With a ``PorousSolid`` (Biot porosity), :math:`\phi` is the strain-, pressure- and
temperature-dependent porosity computed by the poromechanics kernel, averaged over the quadrature points
of the cell, and :math:`\mathbf{k}_0` is the permeability when the state is first initialized (from
``permeabilityComponents``, a field specification or the mesh). :math:`\mathbf{k}_0` is stored once: if the state is
initialized again during the simulation, the porosity goes back to :math:`\phi_0` and the permeability to
:math:`\mathbf{k}_0`. Three relations are available through the
``multiplierModel`` attribute, with :math:`\Delta\phi = \phi - \phi_0`:

``KozenyCarman``

.. math::
   m = \frac{\phi^3 / (1-\phi)^2}{\phi_0^3 / (1-\phi_0)^2}

``KozenyPoiseuille``

.. math::
   m = \frac{\left( 1 + \Delta\phi / \phi_0 \right)^3}{1 + \Delta\phi}

``PolynomialLaw``

.. math::
   m = \left( \frac{\phi}{\phi_0} \right)^p

where :math:`p` is the ``exponent`` attribute. The multiplier can be bounded with ``minMultiplier`` and
``maxMultiplier``. The multiplier and :math:`\mathbf{k}_0` are written as ``permeabilityMultiplier`` and
``initialPermeability`` fields of the model.

The update is done in fully coupled poromechanics (``SinglePhasePoromechanics``, ``MultiphasePoromechanics``
and their reservoir variants) at every Newton iteration, after the poromechanics kernel has computed the
porosity and before the fluxes are assembled. The flux Jacobian contains the derivative of the permeability
with respect to pressure through :math:`\partial \phi / \partial p`, but not with respect to displacement.
The permeability is not updated during the poromechanics initialization step.
Well indices are not recomputed from the updated permeability.

Sequential (fixed-stress) coupling and the poromechanics solvers with fractures (hydrofracture, embedded and
conforming fractures) do not update the permeability: GEOS stops with an input error if this model is used with them.
Without a poromechanics solver, the permeability stays at :math:`\mathbf{k}_0`.

The model is used with the porous solids ``Porous<Solid>PorosityMultiplierPermeability`` where
``<Solid>`` is ``ElasticIsotropic``, ``DruckerPrager``, ``ExtendedDruckerPrager``, ``ModifiedCamClay``,
``ViscoDruckerPrager``, ``ViscoExtendedDruckerPrager`` or ``ViscoModifiedCamClay``. The thermal
poromechanics kernels support the first four.


Parameters
======================

The Porosity Multiplier Permeability Model can be called in the
``<Constitutive>`` block of the input XML file.
This permeability model must be assigned a unique name via the
``name`` attribute.
This name is used to assign the model to a porous solid via its ``permeabilityModelName`` attribute.

The following attributes are supported:

.. include:: /docs/sphinx/datastructure/PorosityMultiplierPermeability.rst



Example
=======================

.. code-block:: xml

   <Constitutive>
      ...
      <PorousModifiedCamClayPorosityMultiplierPermeability
         name="porousRock"
         solidModelName="skeleton"
         porosityModelName="rockPorosity"
         permeabilityModelName="rockPerm"/>

      <PorosityMultiplierPermeability
         name="rockPerm"
         multiplierModel="KozenyCarman"
         permeabilityComponents="{ 1.0e-15, 1.0e-15, 1.0e-16 }"/>
      ...
   </Constitutive>
