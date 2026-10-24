/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::ReactingPhaseModel

Description
    Reacting phase layer exposing volumetric species rates and
    chemical/electrochemical heat to the fluid equations.

SourceFiles
    ReactingPhaseModel.C
\*---------------------------------------------------------------------------*/

#ifndef ReactingPhaseModel_H
#define ReactingPhaseModel_H

#include "phaseModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class ReactingPhaseModel Declaration
\*---------------------------------------------------------------------------*/

template<class BasePhaseModel, class ReactionType>
class ReactingPhaseModel
:
    public BasePhaseModel
{
protected:
    // Protected data

        //- Reaction model
        autoPtr<ReactionType> reaction_;

public:
    // Constructors

        //- Construct from the supplied model or field components.
        ReactingPhaseModel
        (
            const phaseSystem& fluid,
            const word& phaseName,
            const label index
        );


    //- Destructor
    virtual ~ReactingPhaseModel();


    // Member Functions

        //- Correct the thermodynamics
        virtual void correctThermo();

        //- Return the species fraction equation
        virtual tmp<fvScalarMatrix> R(volScalarField& Yi) const;

        //- Return the species reaction-rate matrix for coupling.
        virtual tmp<fvScalarMatrix> reactionRateMatrix(volScalarField& Yi) const
        {
            return R(Yi);
        }

        //- Report whether reaction sources are per bulk cell volume.
        virtual bool bulkReactionSource() const;

        //- Return heat release rate
        virtual tmp<volScalarField> Qdot() const;

        //- Return temperature derivative of the heat release rate
        virtual tmp<volScalarField> dQdotdT() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "ReactingPhaseModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
