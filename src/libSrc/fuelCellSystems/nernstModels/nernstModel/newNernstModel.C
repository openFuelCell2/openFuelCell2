/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "nernstModel.H"
#include "phaseModel.H"
#include "rhoThermo.H"

// * * * * * * * * * * * * * * * * Selector  * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::nernstModel> Foam::nernstModel::New
(
    const phaseModel& phase1,
    const phaseModel& phase2,
    const dictionary& dict
)
{
    word nernstModelType
    (
        word(dict.lookup("type")) + "<" + phase1.thermo().type() + ","
        + phase2.thermo().type() + ">"
    );

    Info<< "Selecting nernstModel for " << phase1.mesh().name() << ": "
        << nernstModelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(nernstModelType);

    if (!ctorPtr)
    {
        FatalErrorInFunction
            << "Unknown nernstModelType type " << nernstModelType << endl
            << endl
            << "Valid nernstModelType types are : " << endl
            << dictionaryConstructorTablePtr_->sortedToc() << exit(FatalError);
    }

    return ctorPtr(phase1, phase2, dict);
}


// ************************************************************************* //
