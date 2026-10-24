/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "regionType.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::regionType> Foam::regionType::New
(
    const fvMesh& mesh,
    const word& name,
    const word& modelType
)
{
    word regionType(modelType);

    Info<< "Selecting regionType: " << regionType << endl;

    auto* ctorPtr = dictionaryConstructorTable(regionType);

    if (!ctorPtr)
    {
        FatalErrorIn("regionType::New")
            << "Unknown region type " << regionType << endl
            << endl
            << "Valid region types are : " << endl
            << dictionaryConstructorTablePtr_->sortedToc() << exit(FatalError);
    }

    return ctorPtr(mesh, name);
}


// ************************************************************************* //
