/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModels::fsgMolecularWeightTable

Description
    A table of Fuller-Schettler-Giddings molecular weights [kg/kmol] for
    available molecules

SourceFiles
    fsgMolecularWeights.C
\*---------------------------------------------------------------------------*/

#ifndef fsgMolecularWeights_H
#define fsgMolecularWeights_H

#include "scalar.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diffusivityModels
{

/*---------------------------------------------------------------------------*\
                           Class fsgMolecularWeights Declaration
\*---------------------------------------------------------------------------*/

class fsgMolecularWeightTable
:
    public HashTable<scalar>
{

public:
    // Public types and data

        //- Structure to hold the molecule name and molecular weight pair
        struct fsgMolecularWeight
        {
                //- Chemical-species identifier stored in the Fuller data table.
                char name[4];
                //- Molecular weight of this species [kg/kmol].
                scalar molWeight;
        };

        //- Number of entries in the molecular-property table.
        static const int nMolecules = 29;

        //- Static table of the molecular weights of the known FSG molecules
        static const fsgMolecularWeight fsgMolecularWeights[nMolecules];


    // Constructors

        //- Construct from fsgMolecularWeights_
        fsgMolecularWeightTable();
};

// * * * * * * * * * * * * * * * * Global data  * * * * * * * * * * * * * * //

// Fuller-Schettler-Giddings molecular weights table for available molecules

extern fsgMolecularWeightTable fsgMolecularWeights;


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diffusivityModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
