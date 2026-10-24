/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "phaseSystem.H"
#include "regionType.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::phaseSystem> Foam::phaseSystem::New(const fvMesh& mesh)
{
    const dictionary& settings = dynamicCast<const regionType>(mesh).dict();
    const word phaseSystemType(settings.lookup("type"));

    Info<< "Selecting phaseSystemType for region " << mesh.name() << ": "
        << phaseSystemType << endl;

    auto* ctorPtr = dictionaryConstructorTable(phaseSystemType);

    if (!ctorPtr)
    {
        FatalErrorIn("phaseSystemType::New")
            << "Unknown phaseSystemType type " << phaseSystemType << endl
            << endl
            << "Valid phaseSystemType are : " << endl
            << dictionaryConstructorTablePtr_->sortedToc() << exit(FatalError);
    }

    return ctorPtr(mesh);
}


// ************************************************************************* //
