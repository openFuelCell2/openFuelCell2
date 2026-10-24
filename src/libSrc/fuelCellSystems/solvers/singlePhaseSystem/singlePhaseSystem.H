/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::singlePhaseSystem

Description
    Fluid system solving the momentum, pressure and species equations of one
    phase, with coupling to the main thermal mesh.

SourceFiles
    singlePhaseSystem.C
\*---------------------------------------------------------------------------*/

#ifndef singlePhaseSystem_H
#define singlePhaseSystem_H

#include "dictionary.H"
// #include "phaseModel.H"
#include "volFields.H"
#include "phaseSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                      Class singlePhaseSystem Declaration
\*---------------------------------------------------------------------------*/

class singlePhaseSystem
:
    public phaseSystem
{
    // Private data

        //- Phase model 1
        phaseModel& phase_;

public:
    //- Declare runtime type information.
    TypeName("singlePhaseSystem");

    // Constructors

        //- Construct from fvMesh
        singlePhaseSystem(const fvMesh&);

    //- Destructor
    virtual ~singlePhaseSystem();

        //- Solve for the two-phase-fractions
        virtual void solve();

        //- Correct two-phase properties other than turbulence
        virtual void correct();

    // Access

        //- Single phase
        virtual bool isSinglePhase() const
        {
            return true;
        }

        //- Return relative flux magnitude
        virtual tmp<surfaceScalarField> phirMag() const;

        //- Return max magnitude flux
        virtual tmp<surfaceScalarField> phiMagMax() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
