/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "dissolvedModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::dissolvedModel>
Foam::dissolvedModel::New(const fvMesh& mesh, const dictionary& dict)
{
    //- By default the none type is selected
    word modelType(dict.getOrDefault<word>("type", "none"));

    Info<< "Selecting dissolved water transfer Type: " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalErrorIn("dissolvedModel::New")
            << "Unknown dissolvedModel type " << modelType << endl
            << endl
            << "Valid dissolvedModel types are : " << endl
            << dictionaryConstructorTablePtr_->sortedToc() << exit(FatalError);
    }

    return ctorPtr
    (
        mesh,
        modelType == "none" ? dict : dict.subDict(modelType + "Coeffs")
    );
}


// ************************************************************************* //
