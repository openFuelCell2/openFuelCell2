/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::sigmaModel

Description
    Abstract runtime-selected electrical-conductivity interface for an
    electric cellZone.

SourceFiles
    sigmaModel.C
\*---------------------------------------------------------------------------*/

#ifndef sigmaModel_H
#define sigmaModel_H

#include "dictionary.H"
#include "fvMesh.H"
#include "volFields.H"
#include "dimensionedScalar.H"
#include "dimensionedVector.H"
#include "dimensionedTensor.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class sigmaModel Declaration
\*---------------------------------------------------------------------------*/

class sigmaModel
{

protected:
    // Protected data
        //- Mesh owning the model and its registered fields.
        const fvMesh& mesh_;

        //- Electrical-conductivity model settings.
        const dictionary& sigmaDictionary_;

        //- Name(s) of cell-zone
        wordRe zoneName_;

        //- Cell zone IDs
        labelList cellZoneIDs_;


public:
    //- Runtime type information
    TypeName("sigmaModel");


    // Declare runtime construction

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        sigmaModel,
        dictionary,
        (const fvMesh& mesh, const dictionary& sigmaDictionary),
        (mesh, sigmaDictionary)
    );


    // Constructors

        //- Construct the model from field data and dictionary settings.
        sigmaModel(const fvMesh& mesh, const dictionary& sigmaDictionary);


    //- Destructor
    virtual ~sigmaModel();


    // Selectors

        //- Select and construct the model from its configuration.
        static autoPtr<sigmaModel>
        New(const fvMesh& mesh, const dictionary& sigmaDictionary);

    // Member Functions

        //- Report whether this model contributes to the current calculation.
        bool active() const
        {
            return true;
        }

        //- Return the mesh
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        //- Return the dictionary
        const dictionary& sigmaDictionary() const
        {
            return sigmaDictionary_;
        }

        //- Correct the field
        virtual void correct(volScalarField&) const = 0;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
