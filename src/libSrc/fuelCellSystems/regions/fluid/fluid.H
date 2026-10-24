/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionTypes::fluid

Description
    Fluid sub-mesh coupling phase-system flow, species and reactions to the
    main thermal mesh.

SourceFiles
    fluid.C
\*---------------------------------------------------------------------------*/

#ifndef fluid_H
#define fluid_H

#include "regionType.H"
#include "phaseSystem.H"
#include "dictionary.H"
#include "dimensionedScalar.H"
#include "volFields.H"
#include "fvMesh.H"
#include "fixedGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fuelCellSystem;

namespace regionTypes
{

/*---------------------------------------------------------------------------*\
                           Class fluid Declaration
\*---------------------------------------------------------------------------*/

class fluid
:
    public regionType
{
protected:
        //- Main thermal mesh used by the sub-mesh mapping.
        const fvMesh& mesh_;

        //- phase type
        autoPtr<phaseSystem> phases_;


public:
    //- Declare runtime type information.
    TypeName("fluid");

    // Constructors
        //- Construct from the supplied model or field components.
        fluid(const fvMesh& mesh, const word& regionName);

    //- Destructor
    virtual ~fluid();

    // Member Functions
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

        //- Return the phases contained in this fluid system.
        phaseSystem& phases()
        {
            return phases_();
        }

        //- Return the phases contained in this fluid system.
        const phaseSystem& phases() const
        {
            return phases_();
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace regionTypes
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //
