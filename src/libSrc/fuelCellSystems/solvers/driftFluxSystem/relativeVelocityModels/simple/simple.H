/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::relativeVelocityModels::simple

Description
    Simple concentration-dependent relative-velocity closure for a dispersed
    phase.

SourceFiles
    simple.C
\*---------------------------------------------------------------------------*/

#ifndef simple_H
#define simple_H

#include "relativeVelocityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace relativeVelocityModels
{

/*---------------------------------------------------------------------------*\
                         Class simple Declaration
\*---------------------------------------------------------------------------*/

class simple
:
    public relativeVelocityModel
{
    // Private data

        //- A coefficient
        dimensionedScalar a_;

        //- Drift velocity
        dimensionedVector V0_;

        //- Residual phase fraction
        dimensionedScalar residualAlpha_;


public:
    //- Runtime type information
    TypeName("simple");


    // Constructors

        //- Construct from components
        simple
        (
            const dictionary& dict,
            const twoPhaseInteractingMixture& mixture
        );


    //- Destructor
    ~simple();


    // Member Functions

        //- Update the diffusion velocity
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace relativeVelocityModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
