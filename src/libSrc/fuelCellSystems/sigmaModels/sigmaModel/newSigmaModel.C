/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "sigmaModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::sigmaModel>
Foam::sigmaModel::New(const fvMesh& mesh, const dictionary& dict)
{
    word sigmaModelType(dict.lookup("sigmaModel"));

    Info<< "Selecting sigmaModel: " << sigmaModelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(sigmaModelType);

    if (!ctorPtr)
    {
        FatalErrorIn("sigmaModel::New")
            << "Unknown sigmaModelType type " << sigmaModelType << endl
            << endl
            << "Valid sigmaModel types are : " << endl
            << dictionaryConstructorTablePtr_->sortedToc() << exit(FatalError);
    }

    return ctorPtr(mesh, dict.subDict(sigmaModelType + "Coeffs"));
}


// ************************************************************************* //
