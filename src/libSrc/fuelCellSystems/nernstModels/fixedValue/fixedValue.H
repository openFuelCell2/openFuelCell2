/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::nernstModels::fixedValue

Description
    Electrode equilibrium potential using a prescribed reference potential
    and ideal-gas activities relative to a model-local reference pressure.

Usage
    Supply E0 [V] at unit gas activities and positive pRef [Pa]. Gas activities
    are X*p/pRef; a separate condensed-water phase retains unit activity.
    E0 must correspond to pRef and the intended temperature. Native Ha - T*S
    is not used to correct this prescribed reference potential.

    \verbatim
    nernstModel
    {
        type    fixedValue;
        E0      -0.55;
        pRef    101325;
        RxnList (O2 -0.5 e -2);
    }
    \endverbatim

    The example voltage is illustrative, not calibrated. The standard model
    instead uses native Gibbs pressure effects and requires no pRef setting.

SourceFiles
    fixedValue.C
\*---------------------------------------------------------------------------*/

#ifndef fixedValue_H
#define fixedValue_H

#include "NernstModelTemplate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

namespace nernstModels
{

/*---------------------------------------------------------------------------*\
                           Class fixedValue Declaration
\*---------------------------------------------------------------------------*/
template<class Thermo, class OtherThermo>
class fixedValue
:
    public NernstModel<Thermo, OtherThermo>
{
        //- Phase 1
        const phaseModel& phase1_;

        //- Phase 2
        const phaseModel& phase2_;

        //- Reference voltage at unit gas activities and pRef [V].
        dimensionedScalar E0_;

        //- Positive reference pressure for the prescribed E0 [Pa].
        dimensionedScalar pRef_;

public:
    //- Runtime type information
    TypeName("fixedValue");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        fixedValue
        (
            const phaseModel& phase1,
            const phaseModel& phase2,
            const dictionary& dict
        );

    //- Destructor
    virtual ~fixedValue();


    // Member Functions

        //- Update the model using the current fields and coefficients.
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace NernstModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "fixedValue.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
