/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "activationOverpotentialModel.H"
#include "phaseModel.H"
#include "rhoThermo.H"

// * * * * * * * * * * * * * * * * Selector  * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::activationOverpotentialModel>
Foam::activationOverpotentialModel::New
(
    const phaseModel& phase1,
    const dictionary& dict
)
{
    word activationOverpotentialModelType
    (
        word(dict.lookup("type")) + "<" + phase1.thermo().type() + ">"
    );

    Info<< "Selecting activationOverpotentialModel: "
        << activationOverpotentialModelType << endl;

    auto* ctorPtr
        = dictionaryConstructorTable(activationOverpotentialModelType);

    if (!ctorPtr)
    {
        FatalErrorInFunction
            << "Unknown activationOverpotentialModelType type "
            << activationOverpotentialModelType << endl
            << endl
            << "Valid activationOverpotentialModelType types are : " << endl
            << dictionaryConstructorTablePtr_->sortedToc() << exit(FatalError);
    }

    return ctorPtr(phase1, dict);
}


// ************************************************************************* //
