/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModels::fsgDiffusionVolumeTable

Description
    A table of Fuller-Schettler-Giddings diffusion volumes [cm^3] for
    available molecules

SourceFiles
    fsgDiffusionVolumes.C
\*---------------------------------------------------------------------------*/

#ifndef fsgDiffusionVolumes_H
#define fsgDiffusionVolumes_H

#include "scalar.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diffusivityModels
{

/*---------------------------------------------------------------------------*\
                           Class fsgDiffusionVolumes Declaration
\*---------------------------------------------------------------------------*/

class fsgDiffusionVolumeTable
:
    public HashTable<scalar>
{

public:
    // Public types and data

        //- Structure to hold the molecule name and diffusion volume pair
        struct fsgDiffusionVolume
        {
                //- Chemical-species identifier stored in the Fuller data table.
                char name[4];
                //- Fuller diffusion volume for this chemical species.
                scalar volume;
        };

        //- Number of entries in the molecular-property table.
        static const int nMolecules = 29;

        //- Static table of the volumes of all known molecules
        static const fsgDiffusionVolume fsgDiffusionVolumes[nMolecules];


    // Constructors

        //- Construct from fsgDiffusionVolumes_
        fsgDiffusionVolumeTable();
};

// * * * * * * * * * * * * * * * * Global data  * * * * * * * * * * * * * * //

// Fuller-Schettler-Giddings diffusion volumes table for available molecules

extern fsgDiffusionVolumeTable fsgDiffusionVolumes;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diffusivityModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
