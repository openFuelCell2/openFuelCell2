/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModels::fixedDiffusivity

Description
    Prescribed constant species diffusivity in the selected cellZone.

SourceFiles
    fixedDiffusivity.C
\*---------------------------------------------------------------------------*/

#ifndef fixedDiffusivity_H
#define fixedDiffusivity_H

#include "diffusivityModel.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diffusivityModels
{

//class diffusivityModel;

/*---------------------------------------------------------------------------*\
                           Class fixedDiffusivity Declaration
\*---------------------------------------------------------------------------*/

class fixedDiffusivity
:
    public diffusivityModel
{


protected:
        // protected data

        //- the fixed diffusivity
        const dimensionedScalar diff0_;


public:
    //- Runtime type information
    TypeName("fixedDiffusivity");


    // Constructors

        //- construct from mesh, diffusivity field, cell list, and dictionary
        fixedDiffusivity
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            const dictionary& dict
        );

    // Destructor

    //- Destructor.
    ~fixedDiffusivity()
    {
    }

    // Member functions

        //- return the fixed diffusivity
        const dimensionedScalar& diff0() const
        {
            return diff0_;
        }

        //- provide feedback for user
        void writeData();

        //- evaluate the diffusivity
        void evaluate();

        //- model info
        bool isFixed()
        {
            return 1;
        }

        //- Report whether the model evaluates a selected species pair.
        bool isBinary()
        {
            return 0;
        }

        //- Report whether the model includes Knudsen resistance.
        bool isKnudsen()
        {
            return 0;
        }

        //- Select the species pair for binary diffusivity evaluation.
        void setSpecies(word spA, word spB)
        {
            // not implemented
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diffusivityModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
