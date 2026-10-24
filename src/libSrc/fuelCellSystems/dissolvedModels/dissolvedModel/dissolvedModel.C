/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dissolvedModel.H"
#include "zeroGradientFvPatchFields.H"

const Foam::word Foam::dissolvedModel::modelName("dissolved");

namespace Foam
{
defineTypeNameAndDebug(dissolvedModel, 0);
defineRunTimeSelectionTable(dissolvedModel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dissolvedModel::dissolvedModel(const fvMesh& mesh)
:
    regIOobject
    (
        IOobject
        (
            modelName,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        )
    ),

    mesh_(mesh),

    lambda_
    (
        IOobject
        (
            "lambda",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),

    dmdt_
    (
        IOobject
        (
            "dmdt",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("dmdt", dimensionSet(0, -3, -1, 0, 1, 0, 0), 0.0),
        zeroGradientFvPatchScalarField::typeName
    ),

    Dwm_
    (
        IOobject
        (
            "Dwm",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("Dwm", dimensionSet(0, 2, -1, 0, 0, 0, 0), 1.0e-6),
        zeroGradientFvPatchScalarField::typeName
    ),

    act_
    (
        IOobject
        (
            "act",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("act", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    )
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dissolvedModel::~dissolvedModel()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::dissolvedModel::writeData(Ostream& os) const
{
    return true;
}
