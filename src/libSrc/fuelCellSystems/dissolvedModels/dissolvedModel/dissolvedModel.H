/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::dissolvedModel

Description
    Runtime-selected dissolved-water transport interface for an ionic
    sub-mesh. Owns water-content fields and provides coupling to
    catalyst-layer sorption and electric current.

SourceFiles
    dissolvedModel.C
\*---------------------------------------------------------------------------*/

#ifndef dissolvedModel_H
#define dissolvedModel_H

#include "dictionary.H"
#include "dimensionedScalar.H"
#include "volFields.H"
#include "fvMesh.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fuelCellSystem;

/*---------------------------------------------------------------------------*\
                           Class dissolvedModel Declaration
\*---------------------------------------------------------------------------*/

class dissolvedModel
:
    public regIOobject
{
        //- Private Membrane Functions

        //- Disallow default bitwise copy construction
        dissolvedModel(const dissolvedModel&);

        //- Disallow default bitwise assignment
        void operator=(const dissolvedModel&);

protected:
        //- Mesh
        const fvMesh& mesh_;

        //- Lambda
        volScalarField lambda_;

        //- Water content transfer source/sink
        volScalarField dmdt_;

        //- Diffusion coefficient
        volScalarField Dwm_;

        //- Water activity
        volScalarField act_;


public:
    //- Runtime type information
    TypeName("dissolvedModel");

        //- Default name of the water name
        static const word modelName;

    // Declare runtime construction

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        dissolvedModel,
        dictionary,
        (const fvMesh& mesh, const dictionary& dict),
        (mesh, dict)
    );

    // Constructors
        //- Construct from the supplied model or field components.
        dissolvedModel(const fvMesh& mesh);

    // Selectors, keep this...
        //- Select and construct the model from its configuration.
        static autoPtr<dissolvedModel>
        New(const fvMesh& mesh, const dictionary& dict);

    //- Destructor
    virtual ~dissolvedModel();


    // Member Functions
        //- update
        virtual void update(const word& clName) = 0;

        //- correct
        virtual void correct() = 0;

        //- solve, if necessary
        virtual void solve() = 0;

        //- map
        virtual void mapToCell(fuelCellSystem&) = 0;

        //- map from cell
        virtual void mapFromCell(fuelCellSystem&) = 0;

    // Access
        //- Return the mesh owning this model and its fields.
        inline const fvMesh& mesh() const;

        //- Return the membrane water-content field.
        inline const volScalarField& lambda() const;
        //- Return the membrane water-content field.
        inline volScalarField& lambda();

        //- Return the interfacial mass-transfer rate for the selected phases.
        inline const volScalarField& dmdt() const;
        //- Return the interfacial mass-transfer rate for the selected phases.
        inline volScalarField& dmdt();

        //- Return the water-activity field used by membrane sorption.
        inline const volScalarField& act() const;
        //- Return the water-activity field used by membrane sorption.
        inline volScalarField& act();

        //- IO

        //- Write
        virtual bool writeData(Ostream& os) const;

        //- Inherit read from regIOobject
        using regIOobject::read;

        //       //- Read dictionary
        //       virtual bool read(const dictionary& dict);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "dissolvedModelI.H"

#endif

// ************************************************************************* //
