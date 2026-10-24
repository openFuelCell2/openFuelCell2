/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::nernstModels::standard

Description
    Electrode equilibrium potential evaluated from reaction thermodynamics
    and the configured species activities/partial pressures.

SourceFiles
    standard.C
\*---------------------------------------------------------------------------*/

#ifndef standard_H
#define standard_H

#include "NernstModelTemplate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

namespace nernstModels
{

/*---------------------------------------------------------------------------*\
                           Class standard Declaration
\*---------------------------------------------------------------------------*/
template<class Thermo, class OtherThermo>
class standard
:
    public NernstModel<Thermo, OtherThermo>
{
        //- Phase 1
        const phaseModel& phase1_;

        //- Phase 2
        const phaseModel& phase2_;

public:
    //- Runtime type information
    TypeName("standard");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        standard
        (
            const phaseModel& phase1,
            const phaseModel& phase2,
            const dictionary& dict
        );

    //- Destructor
    virtual ~standard();


    // Member Functions

        //- Update the model using the current fields and coefficients.
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace NernstModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "standard.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
