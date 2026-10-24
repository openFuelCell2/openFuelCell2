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

// * * * * * * * * * * * * * * * * Static members  * * * * * * * * * * * * * * //

const Foam::word Foam::nernstModel::nernstName("nernst");

namespace Foam
{
defineTypeNameAndDebug(nernstModel, 0);
defineRunTimeSelectionTable(nernstModel, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::nernstModel::nernstModel
(
    const phaseModel& phase1,
    const phaseModel& phase2,
    const dictionary& dict
)
:
    nernst_
    (
        IOobject
        (
            IOobject::groupName
            (
                nernstName,
                dict.lookupOrDefault<word>("reactionName", word::null)
            ),
            phase1.mesh().time().timeName(),
            phase1.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phase1.mesh(),
        dimensionedScalar("nernst", dimensionSet(1, 2, -3, 0, 0, -1, 0), 0.0)
    ),

    dict_(dict),
    rxnList_(dict_.lookup("RxnList")),
    deltaH_(nernst_.size(), 0.0),
    deltaS_(nernst_.size(), 0.0),
    residualY_(dict_.lookupOrDefault<scalar>("residualY", 1.0e-6))
{
    if (!rxnList_.found("e") || mag(rxnList_["e"]) < SMALL)
    {
        FatalErrorInFunction
            << "Electrochemical reaction requires nonzero e stoichiometry"
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::nernstModel::~nernstModel()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

// ************************************************************************* //
