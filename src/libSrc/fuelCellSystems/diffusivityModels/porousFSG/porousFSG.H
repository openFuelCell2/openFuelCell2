/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModels::porousFSG

Description
    Porous effective diffusivity combining molecular and Knudsen resistances
    with the configured porosity/tortuosity factor.

SourceFiles
    porousFSG.C
\*---------------------------------------------------------------------------*/

#ifndef porousFSG_H
#define porousFSG_H

#include "diffusivityModel.H"
#include "fsgMolecularWeights.H"
#include "fsgDiffusionVolumes.H"
#include "dimensionedScalar.H"
#include "primitiveFieldsFwd.H"
#include "volFieldsFwd.H"
#include "fvMesh.H"
#include "Switch.H"
#include "binaryFSG.H"
#include "knudsen.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diffusivityModels
{

//class diffusivityModel;

/*---------------------------------------------------------------------------*\
                           Class porousFSG Declaration
\*---------------------------------------------------------------------------*/

class porousFSG
:
    public diffusivityModel
{


protected:
        // protected data

        //- name of temperature field
        word Tname_;

        //- name of pressure field (assume p = pressure/density)
        word pName_;

        //- name of alpha
        word alphaName_;

        //- species "A" name
        word spA_;

        //- species "A" molecular weight
        scalar mA_;

        //- species "A" FSG diffusion volume
        scalar vA_;

        //- species "B" name
        word spB_;

        //- species "B" molecular weight
        scalar mB_;

        //- species "B" FSG diffusion volume
        scalar vB_;

        //- porosity
        scalar eps_;

        //- tortuosity
        scalar tau_;

        //- pore size
        const dimensionedScalar dPore_;

        // Species pairs are supplied by diffusivityModelList. Optional explicit
        // speciesA/speciesB entries are only needed for direct evaluate() calls.


public:
    //- Runtime type information
    TypeName("porousFSG");


    // Constructors

        //- construct from mesh, diffusivity field, cell list, and dictionary
        porousFSG
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            const dictionary& dict
        );

    // Destructor

    //- Destructor.
    ~porousFSG()
    {
    }

    // Member functions

        //- provide feedback for user
        void writeData();

        //- evaluate the diffusivity
        void evaluate();

        //- set the species
        void setSpecies(word spA, word spB);

        //- model info
        bool isFixed()
        {
            return 0;
        }

        //- Report whether the model evaluates a selected species pair.
        bool isBinary()
        {
            return 1;
        }

        //- Report whether the model includes Knudsen resistance.
        bool isKnudsen()
        {
            return 1;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diffusivityModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
