/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModel

Description
    Runtime-selected species diffusivity for a named cellZone. Supports
    binary coefficients and optional mixture-level/face-flux closures.

SourceFiles
    diffusivityModel.C
\*---------------------------------------------------------------------------*/

#ifndef diffusivityModel_H
#define diffusivityModel_H

#include "IOdictionary.H"
#include "typeInfo.H"
#include "runTimeSelectionTables.H"
#include "volFieldsFwd.H"
#include "dimensionedScalar.H"
#include "autoPtr.H"
#include "tmp.H"
#include "scalarField.H"
#include "labelList.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class diffusivityModel Declaration
\*---------------------------------------------------------------------------*/

class diffusivityModel
{

protected:
        // protected data

        //- Mesh owning the model and its registered fields.
        const fvMesh& mesh_;

        //- Effective species diffusivity values to update [m2/s].
        scalarField& diff_;

        //- Name of the cellZone on which this diffusivity model is applied.
        word zoneName_;
        //- Local cell indices belonging to the selected zone.
        DynamicList<label> cells_;

        //- Dictionary containing the parameters
        const dictionary dict_;

        //- Report model settings only on the first evaluation.
        bool firstIndex_;


    // Protected member functions

        //- Disallow copy construct
        diffusivityModel(const diffusivityModel&);

        //- Disallow default bitwise assignment
        void operator=(const diffusivityModel&);


public:
    //- Runtime type information
    TypeName("diffusivityModel");


    // Declare run-time constructor selection table

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        diffusivityModel,
        dictionary,
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            const dictionary& dict
        ),
        (
            name,
            mesh,
            diff,
            dict
        )
    );


    // Selectors

        //- Return a reference to the selected diffusivity model
        static autoPtr<diffusivityModel>
        New
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            const dictionary& dict
        );


    // Constructors

        //- Construct null
        diffusivityModel
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff
        );

        //- Construct from mesh, field, labelList, and dictionary
        diffusivityModel
        (
            const word& name,
            const fvMesh& mesh,
            scalarField& diff,
            const dictionary& dict
        );


    // Destructor

    //- Destructor.
    virtual ~diffusivityModel();

    // Member Functions

        //- Reference to mesh
        const fvMesh& mesh() const
        {
            return mesh_;
        }

        //- Reference to field
        const scalarField& diff() const
        {
            return diff_;
        }

        //- Reference to labelList
        const labelList& cells() const
        {
            return cells_;
        }

        //- Reference to dictionary
        const dictionary& dict() const
        {
            return dict_;
        }

        //- provide feedback for user
        virtual void writeData() = 0;

        //- evaluate the diffusivity
        virtual void evaluate() = 0;

        //- set the species
        virtual void setSpecies(word spA, word spB) = 0;

        //- Report whether the model supplies a prescribed constant coefficient.
        virtual bool isFixed() = 0;
        //- Report whether the model evaluates a selected species pair.
        virtual bool isBinary() = 0;
        //- Report whether the model includes Knudsen resistance.
        virtual bool isKnudsen() = 0;

        //- Optional all-species update; false retains the per-species interface.
        virtual bool
        correctMixture(const PtrList<volScalarField>&, PtrList<volScalarField>&)
        {
            return false;
        }

        //- Compatibility interface for one species in the complete mixture.
        virtual bool correctMixture
        (
            const PtrList<volScalarField>&,
            PtrList<volScalarField>&,
            label
        )
        {
            return false;
        }

        //- Requires the coupled face-flux correction in addition to a diagonal.
        virtual bool coupledFlux() const
        {
            return false;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
