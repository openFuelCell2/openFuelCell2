/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::porousZoneList

Description
    List container for porosity models

SourceFiles
    porousZoneList.C
\*---------------------------------------------------------------------------*/

#ifndef porousZoneList_H
#define porousZoneList_H

#include "fvMesh.H"
#include "dictionary.H"
#include "fvMatricesFwd.H"
#include "porousZone.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of friend functions and operators
class porousZoneList;
Ostream& operator<<(Ostream& os, const porousZoneList& models);

/*---------------------------------------------------------------------------*\
                      Class porousZoneList Declaration
\*---------------------------------------------------------------------------*/

class porousZoneList
:
    public PtrList<porousZone>
{

    // Private Member Functions

        //- Create IO object if dictionary is present
        IOobject createIOobject(const fvMesh& mesh) const;

        //- Disallow default bitwise copy construct
        porousZoneList(const porousZoneList&);

        //- Disallow default bitwise assignment
        void operator=(const porousZoneList&);


protected:
    // Protected data

        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Regional or model configuration dictionary.
        const IOdictionary dict_;


public:
        //- Constructor
        porousZoneList(const fvMesh& mesh);

    //- Destructor
    ~porousZoneList();


    // Member Functions

        //- Name of the configuration dictionary used for model I/O.
        static const word dictName;

        //- Return active status
        bool active(const bool active = false) const;

        //- Reset the source list
        void reset(const dictionary& dict);

        //- Add resistance
        void addResistance(fvVectorMatrix& UEqn);

        //- Add resistance
        void addResistance
        (
            fvVectorMatrix& UEqn,
            const volScalarField& rho,
            const volScalarField& mu
        );

        //- Add resistance
        void addResistance
        (
            const fvVectorMatrix& UEqn,
            volTensorField& AU,
            bool correctAUprocBC = true
        );

        //- Evaluate the capillary-pressure derivative for the saturation field.
        void dpcds(volTensorField& pc, volTensorField& dpcds);

        //- Apply the porous-zone velocity correction.
        void correctU
        (
            volVectorField& U1,
            volVectorField& U2,
            const volVectorField& U,
            const volTensorField& dpcds
        );

        // I-O

        //- Read dictionary
        bool read(const dictionary& dict);

        //- Write data to Ostream
        bool writeData(Ostream& os) const;

        //- Ostream operator
        friend Ostream& operator<<(Ostream& os, const porousZoneList& models);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
