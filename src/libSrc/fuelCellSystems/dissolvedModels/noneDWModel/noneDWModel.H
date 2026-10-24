/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::dissolvedModels::noneDWModel

Description
    No-op dissolved-water model retaining the common transport/coupling
    interface when water-content transport is not required.

SourceFiles
    noneDWModel.C
\*---------------------------------------------------------------------------*/

#ifndef noneDWModel_H
#define noneDWModel_H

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

class noneDWModel
:
    public dissolvedModel
{
        //- Dictionary
        const dictionary& dict_;

public:
    //- Type name
    TypeName("none");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        noneDWModel(const fvMesh& mesh, const dictionary& dict);

    //- Destructor
    virtual ~noneDWModel();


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
