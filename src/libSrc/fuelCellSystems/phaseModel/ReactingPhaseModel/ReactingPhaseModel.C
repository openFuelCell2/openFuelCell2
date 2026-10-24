/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "ReactingPhaseModel.H"
#include "phaseSystem.H"
#include "fvMatrix.H"
#include "electroChemicalReaction.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasePhaseModel, class ReactionType>
Foam::ReactingPhaseModel<BasePhaseModel, ReactionType>::ReactingPhaseModel
(
    const phaseSystem& fluid,
    const word& phaseName,
    const label index
)
:
    BasePhaseModel(fluid, phaseName, index),
    reaction_(nullptr)
{
    IOobject electrochemical
    (
        this->thermo_().phasePropertyName("electroChemicalProperties"),
        this->mesh().time().constant(),
        this->mesh(),
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        false
    );
    const bool hasElectrochemistry
        = electrochemical.typeHeaderOk<IOdictionary>(false);
    reaction_ = ReactionType::New
    (
        this->thermo_(),
        this->turbulence_(),
        hasElectrochemistry ? "electroChemicalProperties"
                            : "combustionProperties"
    );
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class BasePhaseModel, class ReactionType>
Foam::ReactingPhaseModel<BasePhaseModel, ReactionType>::~ReactingPhaseModel()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasePhaseModel, class ReactionType>
void Foam::ReactingPhaseModel<BasePhaseModel, ReactionType>::correctThermo()
{
    BasePhaseModel::correctThermo();

    reaction_->correct();
}


template<class BasePhaseModel, class ReactionType>
Foam::tmp<Foam::fvScalarMatrix>
Foam::ReactingPhaseModel<BasePhaseModel, ReactionType>::R
(
    volScalarField& Yi
) const
{
    return reaction_->R(Yi);
}


template<class BasePhaseModel, class ReactionType>
Foam::tmp<Foam::volScalarField>
Foam::ReactingPhaseModel<BasePhaseModel, ReactionType>::Qdot() const
{
    return reaction_->Qdot();
}


template<class BasePhaseModel, class ReactionType>
Foam::tmp<Foam::volScalarField>
Foam::ReactingPhaseModel<BasePhaseModel, ReactionType>::dQdotdT() const
{
    typedef typename ReactionType::reactionThermo Thermo;
    typedef combustionModels::electroChemicalReaction<Thermo> Electrochemistry;

    const ReactionType& rxn = reaction_();

    if (isA<Electrochemistry>(rxn))
    {
        return refCast<const Electrochemistry>(rxn).dQdotdT();
    }

    return tmp<volScalarField>
    (
        new volScalarField
        (
            IOobject
            (
                IOobject::groupName("dQdotdT", this->name()),
                this->mesh().time().timeName(),
                this->mesh()
            ),
            this->mesh(),
            dimensionedScalar
            (
                "zero",
                dimEnergy/dimTime/dimVolume/dimTemperature,
                0
            )
        )
    );
}


// ************************************************************************* //

template<class BasePhaseModel, class ReactionType>
bool Foam::ReactingPhaseModel<BasePhaseModel, ReactionType>::
bulkReactionSource() const
{
    typedef typename ReactionType::reactionThermo Thermo;
    return isA<combustionModels::electroChemicalReaction<Thermo>>(reaction_());
}
