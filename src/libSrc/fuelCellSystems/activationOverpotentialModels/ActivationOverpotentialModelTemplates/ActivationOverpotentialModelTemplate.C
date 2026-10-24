/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "ActivationOverpotentialModelTemplate.H"

#include "phaseModel.H"
#include "pureMixture.H"
#include "multiComponentMixture.H"
#include "rhoThermo.H"

#include "constants.H"

const Foam::scalar Rgas = Foam::constant::physicoChemical::R.value();
const Foam::scalar F = Foam::constant::physicoChemical::F.value();

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class Thermo>
template<class ThermoType>
const typename Foam::multiComponentMixture<ThermoType>::thermoType&
Foam::ActivationOverpotentialModel<Thermo>::getLocalThermo
(
    const word& speciesName,
    const multiComponentMixture<ThermoType>& globalThermo
) const
{
    return globalThermo.getLocalThermo(globalThermo.species()[speciesName]);
}


template<class Thermo>
template<class ThermoType>
const typename Foam::pureMixture<ThermoType>::thermoType&
Foam::ActivationOverpotentialModel<Thermo>::getLocalThermo
(
    const word& speciesName,
    const pureMixture<ThermoType>& globalThermo
) const
{
    return globalThermo.cellMixture(0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Thermo>
Foam::ActivationOverpotentialModel<Thermo>::ActivationOverpotentialModel
(
    const phaseModel& phase,
    const dictionary& dict
)
:
    activationOverpotentialModel(phase, dict),

    thermo_
    (
        phase.mesh().lookupObject<Thermo>
        (
            IOobject::groupName(basicThermo::dictName, phase.name())
        )
    )
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class Thermo>
Foam::ActivationOverpotentialModel<Thermo>::~ActivationOverpotentialModel()
{
}


// ************************************************************************* //
