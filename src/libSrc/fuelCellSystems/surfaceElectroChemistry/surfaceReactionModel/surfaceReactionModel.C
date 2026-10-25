/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceReactionModel.H"
#include "IOdictionary.H"

namespace Foam
{
defineTypeNameAndDebug(surfaceReactionModel, 0);
defineRunTimeSelectionTable(surfaceReactionModel, mesh);
}

Foam::autoPtr<Foam::surfaceReactionModel>
Foam::surfaceReactionModel::New(const fvMesh& mesh)
{
    const IOdictionary& cellProperties
        = mesh.lookupObject<IOdictionary>("cellProperties");
    if (!cellProperties.found("surfaceElectroChemistry"))
    {
        return nullptr;
    }
    const dictionary& dict = cellProperties.subDict("surfaceElectroChemistry");
    const word modelType(dict.getOrDefault<word>("type", "solidOxide"));
    auto ctor = meshConstructorTablePtr_->cfind(modelType);
    if (!ctor.found())
    {
        FatalIOErrorInLookup
        (
            dict,
            "surface reaction model",
            modelType,
            *meshConstructorTablePtr_
        ) << exit(FatalIOError);
    }
    return ctor()(mesh, dict);
}
