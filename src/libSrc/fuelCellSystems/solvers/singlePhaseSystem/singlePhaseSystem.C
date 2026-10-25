/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "singlePhaseSystem.H"
#include "addToRunTimeSelectionTable.H"

#include "fvCFD.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
defineTypeNameAndDebug(singlePhaseSystem, 0);
addToRunTimeSelectionTable(phaseSystem, singlePhaseSystem, dictionary);
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::singlePhaseSystem::singlePhaseSystem(const fvMesh& mesh)
:
    phaseSystem(mesh),

    phase_(phaseModels_[0])
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::singlePhaseSystem::~singlePhaseSystem()
{
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::tmp<Foam::surfaceScalarField> Foam::singlePhaseSystem::phirMag() const
{
    return mag(phase_.phi());
}


Foam::tmp<Foam::surfaceScalarField> Foam::singlePhaseSystem::phiMagMax() const
{
    return mag(phase_.phi());
}


void Foam::singlePhaseSystem::solve()
{
    Info<< "\nSolve for single phase flow:" << endl;

    fvMesh& mesh = const_cast<fvMesh&>(mesh_);

    const Time& runTime = mesh.time();

#include "createFields.H"
#include "createRhoUfIfPresent.H"

    Switch Y(pimple_.dict().lookupOrDefault<Switch>("Y", true));

    // --- Pressure-velocity PIMPLE corrector loop
    while (pimple_.loop())
    {
        //        if (pimple_.firstIter() && !pimple_.SIMPLErho())
        //        {
        //            #include "rhoEqn.H"
        //        }

        correct();

#include "UEqn.H"

        while (pimple_.correct())
        {
            if (pimple_.consistent())
            {
#include "pcEqn.H"
            }
            else
            {
#include "pEqn.H"
            }
        }

        // Establish the pressure-corrected mass flux before species transport.
#include "YEqns.H"

        correctKinematics();

        if (pimple_.turbCorr())
        {
            correctTurbulence();
        }
    }
}


void Foam::singlePhaseSystem::correct()
{
    phase_.correct();
}


// ************************************************************************* //
