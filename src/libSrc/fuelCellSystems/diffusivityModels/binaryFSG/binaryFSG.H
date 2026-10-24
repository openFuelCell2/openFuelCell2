/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModels::binaryFSG

Description
    Binary molecular diffusivity from the Fuller-Schettler-Giddings
    correlation, using the selected species pair, temperature and pressure.

SourceFiles
    binaryFSG.C
\*---------------------------------------------------------------------------*/

#ifndef binaryFSG_H
#define binaryFSG_H

#include "diffusivityModel.H"
#include "fsgMolecularWeights.H"
#include "fsgDiffusionVolumes.H"
#include "dimensionedScalar.H"
#include "primitiveFieldsFwd.H"
#include "volFieldsFwd.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diffusivityModels
{

//class diffusivityModel;

/*---------------------------------------------------------------------------*\
                           Class binaryFSG Declaration
\*---------------------------------------------------------------------------*/

class binaryFSG
:
    public diffusivityModel
{


protected:
        // protected data

        //- name of temperature field
        word Tname_;

        //- name of pressure field (assume p = pressure/density)
        word pName_;

        //- species "A" name  (diffusing species)
        word spA_;

        //- species "A" molecular weight
        scalar mA_;

        //- species "A" FSG diffusion volume
        scalar vA_;

        //- species "B" name  (background species)
        word spB_;

        //- species "B" molecular weight
        scalar mB_;

        //- species "B" FSG diffusion volume
        scalar vB_;


public:
    //- Runtime type information
    TypeName("binaryFSG");


    // Constructors

        //- construct from mesh, scalarField, labelList and dictionary
        binaryFSG
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            const dictionary& dict
        );

        //- construct from components
        binaryFSG
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            word Tname_,
            word pName_,
            word spA_,
            word spB_
        );

    // Destructor

    //- Destructor.
    ~binaryFSG()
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
            return 0;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diffusivityModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
