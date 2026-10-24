/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "diffusivityModel.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
defineTypeNameAndDebug(diffusivityModel, 0);
defineRunTimeSelectionTable(diffusivityModel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::diffusivityModel::diffusivityModel
(
    const word& name,
    const fvMesh& mesh,
    scalarField& diff
)
:
    diffusivityModel(name, mesh, diff, dictionary())
{
}


Foam::diffusivityModel::diffusivityModel
(
    const word& name,
    const fvMesh& mesh,
    scalarField& diff,
    const dictionary& dict
)
:
    mesh_(mesh),
    diff_(diff),
    zoneName_(name),
    cells_(),
    dict_(dict),
    firstIndex_(true)
{
    labelList cellZoneIDs = mesh.cellZones().indices(zoneName_);

    if (cellZoneIDs.empty())
    {
        FatalErrorInFunction << "cannot find cellZone " << zoneName_
            << exit(FatalError);
    }

    for (auto& id : cellZoneIDs)
    {
        for (auto& cellI : mesh.cellZones()[id])
        {
            cells_.append(cellI);
        }
    }
}


// * * * * * * * * * * * * * * * * Destructors * * * * * * * * * * * * * * * //

Foam::diffusivityModel::~diffusivityModel()
{
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

// none

// ************************************************************************* //
