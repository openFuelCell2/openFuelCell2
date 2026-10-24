/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::dissolvedModels::standardDWModel

Description
    Membrane water-content transport with temperature-dependent diffusion,
    electro-osmotic drag and catalyst-layer sorption.
    Each solve applies volume-weighted global sorption feedback to all local
    reference water contents before equation relaxation.

SourceFiles
    standardDWModel.C
\*---------------------------------------------------------------------------*/

#ifndef standardDWModel_H
#define standardDWModel_H

#include "dissolvedModel.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fuelCellSystem;

namespace dissolvedModels
{

/*---------------------------------------------------------------------------*\
                           Class dissolved Declaration
\*---------------------------------------------------------------------------*/

class standardDWModel
:
    public dissolvedModel
{
        //- Dictionary
        const dictionary& dict_;

        //- Water transfer coefficient
        HashTable<scalar> ksi_;

        //- nd
        dimensionedScalar nd_;

        //- rho / membrane equivillent weight (mol/m3)
        dimensionedScalar rhoOnEW_;

        //- Name of current
        word iName_;

        //- Name of temperature
        word TName_;

        //- Global sorption-feedback factor for reference water contents.
        scalar relax_;

        //- Correct factor for diffusion coefficient
        scalar corr_;

        //- Functions

        //- diffusion coefficient
        scalar DNaf(const scalar&, const scalar&) const;

        //- Effective water content
        scalar effLam(const scalar&) const;


public:
    //- Runtime type information
    TypeName("standard");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        standardDWModel(const fvMesh& mesh, const dictionary& dict);

    //- Destructor
    virtual ~standardDWModel();


    // Member Functions
        //- update
        virtual void update(const word& clName);

        //- correct
        virtual void correct();

        //- solve, if necessary
        virtual void solve();

        //- map
        virtual void mapToCell(fuelCellSystem&);

        //- map from cell
        virtual void mapFromCell(fuelCellSystem&);

        //- IO

        using regIOobject::read;

        //- Read or update the model coefficients from its configuration.
        virtual bool read(const dictionary& dict);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace dissolvedModels
} // End namespace Foam

#endif

// ************************************************************************* //
