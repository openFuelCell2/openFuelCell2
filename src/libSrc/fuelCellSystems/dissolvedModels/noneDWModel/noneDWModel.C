/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "noneDWModel.H"
#include "fuelCellSystem.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace dissolvedModels
{
defineTypeNameAndDebug(noneDWModel, 0);

addToRunTimeSelectionTable(dissolvedModel, noneDWModel, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dissolvedModels::noneDWModel::noneDWModel
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    dissolvedModel(mesh),

    dict_(dict)
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dissolvedModels::noneDWModel::~noneDWModel()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
void Foam::dissolvedModels::noneDWModel::solve()
{
    // nothing
}


void Foam::dissolvedModels::noneDWModel::correct()
{
    // nothing
}


void Foam::dissolvedModels::noneDWModel::update(const word& clName)
{
    // nothing
}


void Foam::dissolvedModels::noneDWModel::mapToCell(fuelCellSystem& fuelCell)
{
    // nothing
}


void Foam::dissolvedModels::noneDWModel::mapFromCell(fuelCellSystem& fuelCell)
{
    // nothing
}


bool Foam::dissolvedModels::noneDWModel::read(const dictionary& dict)
{
    return dict.isDict(type() + "Coeffs");
}


// ************************************************************************* //
