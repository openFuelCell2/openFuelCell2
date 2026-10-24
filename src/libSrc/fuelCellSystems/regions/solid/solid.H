/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionTypes::solid

Description
    Solid material sub-mesh mapping heat capacity, conductivity and heat
    sources to the main energy equation.

SourceFiles
    solid.C
\*---------------------------------------------------------------------------*/

#ifndef solid_H
#define solid_H

#include "regionType.H"
#include "dimensionedScalar.H"
#include "fuelCellSystem.H"
#include "solidThermo.H"
#include "volFields.H"
#include "radiationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace regionTypes
{

/*---------------------------------------------------------------------------*\
                           Class solid Declaration
\*---------------------------------------------------------------------------*/

class solid
:
    public regionType
{
        //- mesh
        const fvMesh& mesh_;

        //- solid thermo model
        autoPtr<solidThermo> thermo_;

        //- Radiation model
        autoPtr<radiation::radiationModel> radiation_;

        //- Heat source/sink
        volScalarField Qdot_;

public:
    //- Declare runtime type information.
    TypeName("solid");

    // Constructors

        //- Construct from the supplied model or field components.
        solid(const fvMesh& mesh, const word& regionName);

    //- Destructor
    virtual ~solid();

    // Member Functions
        // Virtual functions, for access
        //- Report whether this model contributes to the current calculation.
        virtual bool active() const
        {
            return true;
        }

        //- Update the model using the current fields and coefficients.
        virtual void correct();

        //- Update the reciprocal local time-step field.
        virtual void setRDeltaT();

        //- Solve the equations owned by this model or sub-mesh.
        virtual void solve();

        //- Map sub-mesh contributions onto the main mesh.
        virtual void mapToCell(fuelCellSystem&);

        //- Map main-mesh temperature into the sub-mesh fields.
        virtual void mapFromCell(fuelCellSystem&);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace regionTypes
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
