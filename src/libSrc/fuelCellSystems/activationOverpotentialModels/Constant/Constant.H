/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::activationOverpotentialModels::Constant

Description
    Prescribed volumetric electrochemical current source. Intended for
    controlled model checks; it is not a calibrated electrode-kinetics law.

SourceFiles
    Constant.C
\*---------------------------------------------------------------------------*/

#ifndef Constant_H
#define Constant_H

#include "ActivationOverpotentialModelTemplate.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

namespace activationOverpotentialModels
{

/*---------------------------------------------------------------------------*\
                           Class Constant Declaration
\*---------------------------------------------------------------------------*/
template<class Thermo>
class Constant
:
    public ActivationOverpotentialModel<Thermo>
{
        //- Constant values
        //- A/m3
        dimensionedScalar jj_;

public:
    //- Runtime type information
    TypeName("Constant");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        Constant(const phaseModel& phase, const dictionary& dict);

    //- Destructor
    virtual ~Constant();


    // Member Functions

        //- Update the model using the current fields and coefficients.
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace activationOverpotentialModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "Constant.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
