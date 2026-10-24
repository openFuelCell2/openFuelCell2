/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModels::knudsen

Description
    Knudsen diffusivity based on pore diameter, temperature and molecular
    weight.

SourceFiles
    knudsen.C
\*---------------------------------------------------------------------------*/

#ifndef knudsen_H
#define knudsen_H

#include "diffusivityModel.H"
#include "dimensionedScalar.H"
#include "primitiveFieldsFwd.H"
#include "labelList.H"
#include "volFieldsFwd.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diffusivityModels
{

//class diffusivityModel;

/*---------------------------------------------------------------------------*\
                           Class knudsen Declaration
\*---------------------------------------------------------------------------*/

class knudsen
:
    public diffusivityModel
{


protected:
        // protected data

        //- name of temperature field
        word Tname_;

        //- the pore diameter
        const dimensionedScalar dPore_;

        //- the molecular weight
        const dimensionedScalar MW_;


public:
    //- Runtime type information
    TypeName("knudsen");


    // Constructors

        //- construct from mesh, diffsivity field labelList and dictionary
        knudsen
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            const dictionary& dict
        );

        //- construct from components
        knudsen
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            word Tname,
            const dimensionedScalar& dPore,
            const dimensionedScalar& MW
        );

    // Destructor

    //- Destructor.
    ~knudsen()
    {
    }

    // Member functions

        //- return the molecular weight
        const dimensionedScalar MW() const
        {
            return MW_;
        }

        //- return the pore diameter
        const dimensionedScalar dPore() const
        {
            return dPore_;
        }

        //- provide feedback for user
        void writeData();

        //- evaluate the diffusivity
        void evaluate();

        //- model info
        bool isFixed()
        {
            return 0;
        }

        //- Report whether the model evaluates a selected species pair.
        bool isBinary()
        {
            return 0;
        }

        //- Report whether the model includes Knudsen resistance.
        bool isKnudsen()
        {
            return 1;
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
