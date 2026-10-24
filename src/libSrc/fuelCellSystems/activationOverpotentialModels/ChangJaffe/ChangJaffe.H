/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::activationOverpotentialModels::ChangJaffe

Description
    Linear activation-overpotential kinetics for a selected electrochemical
    reaction. Supplies equal-and-opposite conductor sources and the local
    current derivative.

SourceFiles
    ChangJaffe.C
\*---------------------------------------------------------------------------*/

#ifndef ChangJaffe_H
#define ChangJaffe_H

#include "ActivationOverpotentialModelTemplate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

namespace activationOverpotentialModels
{

/*---------------------------------------------------------------------------*\
                           Class ChangJaffe Declaration
\*---------------------------------------------------------------------------*/
template<class Thermo>
class ChangJaffe
:
    public ActivationOverpotentialModel<Thermo>
{

public:
    //- Runtime type information
    TypeName("ChangJaffe");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        ChangJaffe(const phaseModel& phase, const dictionary& dict);

    //- Destructor
    virtual ~ChangJaffe();


    // Member Functions

        //- Update the model using the current fields and coefficients.
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace activationOverpotentialModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "ChangJaffe.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
