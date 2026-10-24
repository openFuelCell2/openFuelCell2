/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::porousZone

Description
    Runtime-selected porous-zone resistance and material-property interface
    for fluid equations.

SourceFiles
    porousZone.C
\*---------------------------------------------------------------------------*/

#ifndef porousZone_H
#define porousZone_H

#include "fvMesh.H"
#include "dictionary.H"
#include "fvMatricesFwd.H"
#include "runTimeSelectionTables.H"
#include "coordinateSystem.H"
#include "dimensionedVector.H"
#include "wordRe.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class porousZone Declaration
\*---------------------------------------------------------------------------*/

class porousZone
:
    public regIOobject
{
    // Private Member Functions

        //- Disallow default bitwise copy construct
        porousZone(const porousZone&);

        //- Disallow default bitwise assignment
        void operator=(const porousZone&);


protected:
    // Protected data

        //- Porosity name
        word name_;

        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Dictionary used for model construction
        const dictionary dict_;

        //- Model coefficients dictionary
        dictionary coeffs_;

        //- Porosity active flag
        bool active_;

        //- Name(s) of cell-zone
        wordRe zoneName_;

        //- Cell zone IDs
        labelList cellZoneIDs_;

        //- Local co-ordinate system
        coordinateSystem coordSys_;
        //-Added SBB
        scalar porosity_;
        //End added SBB

    // Protected Member Functions


        //- Transform the model data wrt mesh changes
        virtual void calcTranformModelData() = 0;

        //- Adjust negative resistance values to be multiplier of max value
        void adjustNegativeResistance(dimensionedVector& resist);

        //- Calculate the porosity force
        virtual void calcForce
        (
            const volVectorField& U,
            const volScalarField& rho,
            const volScalarField& mu,
            vectorField& force
        ) const
            = 0;

        //- Update the model using the current fields and coefficients.
        virtual void correct(fvVectorMatrix& UEqn) const = 0;

        //- Update the model using the current fields and coefficients.
        virtual void correct
        (
            fvVectorMatrix& UEqn,
            const volScalarField& rho,
            const volScalarField& mu
        ) const
            = 0;

        //- Update the model using the current fields and coefficients.
        virtual void
        correct(const fvVectorMatrix& UEqn, volTensorField& AU) const
            = 0;

        //- Return label index
        label fieldIndex(const label index) const;


public:
    //- Runtime type information
    TypeName("porousZone");

    //- Selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        porousZone,
        mesh,
        (
            const word& modelName,
            const word& name,
            const fvMesh& mesh,
            const dictionary& dict,
            const word& cellZoneName
        ),
        (
            modelName,
            name,
            mesh,
            dict,
            cellZoneName
        )
    );

        //- Constructor
        porousZone
        (
            const word& name,
            const word& modelType,
            const fvMesh& mesh,
            const dictionary& dict,
            const word& cellZoneName = word::null
        );

        //- Return pointer to new porousZone object created on the freestore
        //  from an Istream
        class iNew
        {
                //- Reference to the mesh database
                const fvMesh& mesh_;
                //- Name identifying the model, phase or porous zone.
                const word& name_;

        public:
                //- Construct a stream factory bound to its owning model.
                iNew(const fvMesh& mesh, const word& name)
                :
                    mesh_(mesh),
                    name_(name)
                {
                }

                //- Construct the selected model from stream data.
                autoPtr<porousZone> operator()(Istream& is) const
                {
                    const dictionary dict(is);

                    return autoPtr<porousZone>
                    (
                        porousZone::New(name_, mesh_, dict)
                    );
                }
        };

        //- Selector
        static autoPtr<porousZone>
        New
        (
            const word& name,
            const fvMesh& mesh,
            const dictionary& dict,
            const word& cellZoneName = word::null
        );

    //- Destructor
    virtual ~porousZone();


    // Member Functions

        // Added SBB
        //- Return const access to the zone name

        inline const wordRe& zoneName() const;

        //- dictionary values used for the porousZone

        inline const dictionary& dict() const;

        //- Return porosity

        inline scalar porosity() const;
        // End added SBB

        //- Return const access to the porosity model name
        inline const word& name() const;

        //- Return const access to the porosity active flag
        inline bool active() const;

        //- Return const access to the cell zone IDs
        //        inline const labelList& cellZoneIDs() const; Renamed SBB
        inline const labelList& zoneIds() const; //End renamed SBB

        //- Transform the model data wrt mesh changes
        virtual void transformModelData();

        //- Return the force over the cell zone(s)
        virtual tmp<vectorField> force
        (
            const volVectorField& U,
            const volScalarField& rho,
            const volScalarField& mu
        );

        //- Add resistance
        virtual void addResistance(fvVectorMatrix& UEqn);

        //- Add resistance
        virtual void addResistance
        (
            fvVectorMatrix& UEqn,
            const volScalarField& rho,
            const volScalarField& mu
        );

        //- Add resistance
        virtual void addResistance
        (
            const fvVectorMatrix& UEqn,
            volTensorField& AU,
            bool correctAUprocBC
        );

        //- Capillary pressure . dpc/ds
        virtual void dpcds(volTensorField& pc, volTensorField& dpcds) = 0;

        //- Update the velocities
        //- Specifically for drift-flux model
        virtual void correctU
        (
            volVectorField& U1,
            volVectorField& U2,
            const volVectorField& U,
            const volTensorField& dpcdc
        ) = 0;

        // I-O

        //- Write
        virtual bool writeData(Ostream& os) const;

        //- Inherit read from regIOobject
        using regIOobject::read;

        //- Read porosity dictionary
        virtual bool read(const dictionary& dict);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "porousZoneI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
