/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "sigmaModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
defineTypeNameAndDebug(sigmaModel, 0);
defineRunTimeSelectionTable(sigmaModel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::sigmaModel::sigmaModel
(
    const fvMesh& mesh,
    const dictionary& sigmaDictionary
)
:
    mesh_(mesh),
    sigmaDictionary_(sigmaDictionary),
    zoneName_(sigmaDictionary_.lookup("cellZone"))
{
    cellZoneIDs_ = mesh_.cellZones().indices(zoneName_);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::sigmaModel::~sigmaModel()
{
}


// ************************************************************************* //
