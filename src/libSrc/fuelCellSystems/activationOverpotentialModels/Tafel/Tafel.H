/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::activationOverpotentialModels::Tafel

Description
    Tafel activation-overpotential kinetics for a selected reaction and
    catalyst zone. Maps the resulting reaction current into its electronic
    and ionic conductors.

SourceFiles
    Tafel.C
\*---------------------------------------------------------------------------*/

#ifndef Tafel_H
#define Tafel_H

#include "ActivationOverpotentialModelTemplate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

namespace activationOverpotentialModels
{

/*---------------------------------------------------------------------------*\
                           Class Tafel Declaration
\*---------------------------------------------------------------------------*/
template<class Thermo> class Tafel
:
    public ActivationOverpotentialModel<Thermo>
{

public:
    //- Runtime type information
    TypeName("Tafel");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        Tafel(const phaseModel& phase, const dictionary& dict);

    //- Destructor
    virtual ~Tafel();


    // Member Functions

        //- Update the model using the current fields and coefficients.
        virtual void correct();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace activationOverpotentialModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "Tafel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
