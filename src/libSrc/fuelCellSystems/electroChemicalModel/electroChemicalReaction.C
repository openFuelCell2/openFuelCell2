/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "electroChemicalReaction.H"

#include "phaseSystem.H"
#include "activationOverpotentialModel.H"
#include "dissolvedModel.H"

#include "constants.H"
#include "HashSet.H"

const Foam::dimensionedScalar dimF = Foam::constant::physicoChemical::F;

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
template<class ReactionThermo>
Foam::combustionModels::electroChemicalReaction<ReactionThermo>::
electroChemicalReaction
(
    const word& modelType,
    ReactionThermo& thermo,
    const compressibleTurbulenceModel& turb,
    const word& electroChemicalReactionProperties
)
:
    CombustionModel<ReactionThermo>
    (
        modelType,
        thermo,
        turb,
        electroChemicalReactionProperties
    ),
    thermo_(thermo),
    chemicalReaction_(nullptr),
    dissolved_(this->template lookupOrDefault<Switch>("dissolved", true))
{
    // Select the standard OpenFOAM combustion/chemistry model using its own
    // properties file; reaction mechanisms are parsed by OpenFOAM itself.
    IOobject chemicalIO
    (
        thermo.phasePropertyName("combustionProperties"),
        this->mesh().time().constant(),
        this->mesh(),
        IOobject::NO_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );
    if (chemicalIO.typeHeaderOk<IOdictionary>(false))
    {
        chemicalIO.readOpt(IOobject::MUST_READ);
        const IOdictionary chemical(chemicalIO);
        if
        (
            chemical.template get<word>("combustionModel")
            == "electroChemicalReaction"
        )
        {
            FatalIOErrorInFunction(chemical)
                << "combustionProperties is reserved for ordinary chemical reactions; "
                << "move electrochemical settings to electroChemicalProperties."
                << exit(FatalIOError);
        }
        chemicalReaction_ = CombustionModel<ReactionThermo>::New
        (
            thermo,
            turb,
            "combustionProperties"
        );
    }

    //- Get current phase Model
    const phaseModel& phase = this->mesh().template lookupObject<phaseModel>
    (
        this->thermo_.phasePropertyName("alpha")
    );

    if
    (
        this->found("electrochemicalReactions")
     && this->found("activationOverpotentialModel")
    )
    {
        FatalErrorInFunction
            << "Choose electrochemicalReactions or activationOverpotentialModel, not both"
            << exit(FatalError);
    }
    if (this->found("electrochemicalReactions"))
    {
        const dictionary& entries = this->subDict("electrochemicalReactions");
        reactions_.setSize(entries.size());
        label i = 0;
        forAllConstIter
        (
            dictionary,
            entries,
            iter
        )
        {
            dictionary config(iter().dict());
            const word name
            (
                IOobject::groupName(iter().keyword(), phase.name())
            );
            config.set("reactionName", name);
            config.subDict("nernstModel").set("reactionName", name);
            reactions_.set
            (
                i++,
                activationOverpotentialModel::New(phase, config).ptr()
            );
        }
    }
    else if (this->found("activationOverpotentialModel"))
    {
        reactions_.setSize(1);
        reactions_.set
        (
            0,
            activationOverpotentialModel::New
            (
                phase,
                this->subDict("activationOverpotentialModel")
            )
                .ptr()
        );
    }
    labelList waterOwner(this->mesh().nCells(), -1);
    forAll(reactions_, r)
    {
        const auto& reaction = reactions_[r];
        if
        (
            word(reaction.regions().subDict("fluid").lookup("name"))
            != this->mesh().name()
        )
        {
            FatalErrorInFunction
                << "Reaction fluid region must be its owning mesh"
                << exit(FatalError);
        }
        const label zone
            = this->mesh().cellZones().findZoneID(reaction.zoneName());
        if (zone < 0)
        {
            FatalErrorInFunction << "Unknown reaction cellZone "
                << reaction.zoneName() << exit(FatalError);
        }
        for (const label id : this->mesh().cellZones()[zone])
        {
            if (waterOwner[id] >= 0 && waterOwner[id] != zone)
            {
                FatalErrorInFunction
                    << "Overlapping distinct reaction zones are unsupported by dissolved-water routing; use one shared zone"
                    << exit(FatalError);
            }
            waterOwner[id] = zone;
        }
    }
    if (reactions_.size())
    {
        saturation_
            = saturationModel::New(this->subDict("saturation"), this->mesh());
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class ReactionThermo>
Foam::combustionModels::electroChemicalReaction<
    ReactionThermo>::
~electroChemicalReaction()
{
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //
template<class ReactionThermo>
void Foam::combustionModels::electroChemicalReaction<ReactionThermo>::correct()
{
    const phaseModel& phase = this->mesh().template lookupObject<phaseModel>
    (
        thermo_.phasePropertyName("alpha")
    );
    const PtrList<volScalarField>& Y = thermo_.composition().Y();
    forAll(Y, i)
    {
        const_cast<volScalarField&>(phase.iDmdt(Y[i].member()))
            = dimensionedScalar("zero", dimMass/dimVolume/dimTime, 0);
    }

    // First evaluate every current; species assembly is independent of YActive.
    forAll(reactions_, r)
    {
        reactions_[r].correctCharge();
    }
    HashSet<word> waterZones;
    forAll(reactions_, r)
    {
        const activationOverpotentialModel& reaction = reactions_[r];
        correctSpecies(phase, reaction);
        if
        (
            reaction.nernst().rxnList().found(phaseModel::water)
         && waterZones.insert(reaction.zoneName())
        )
        {
            correctWater(phase, reaction);
        }
    }
    if (chemicalReaction_.valid())
    {
        chemicalReaction_->correct();
    }
}


template<class ReactionThermo>
void Foam::combustionModels::electroChemicalReaction<ReactionThermo>::
correctSpecies
(
    const phaseModel& phase,
    const activationOverpotentialModel& reaction
)
{
    const PtrList<volScalarField>& Y = thermo_.composition().Y();
    const HashTable<scalar>& stoich = reaction.nernst().rxnList();
    const scalar ne = mag(stoich["e"]);
    forAll(Y, i)
    {
        const word name(Y[i].member());
        if (name == phaseModel::water || !stoich.found(name))
        {
            continue;
        }
        const dimensionedScalar factor
        (
            "factor",
            dimMass/dimMoles,
            thermo_.composition().W(i)/1000*stoich[name]/ne
        );
        const_cast<volScalarField&>(phase.iDmdt(name))
            += reaction.j()*factor/dimF;
    }
}


template<class ReactionThermo>
void Foam::combustionModels::electroChemicalReaction<ReactionThermo>::
correctWater
(
    const phaseModel& phase,
    const activationOverpotentialModel& reaction
)
{
    const phaseSystem& system = this->mesh().template lookupObject<phaseSystem>
    (
        phaseSystem::propertiesName
    );
    const regionType& fluid = reaction.region
    (
        word(reaction.regions().subDict("fluid").lookup("name"))
    );
    const regionType& ion = reaction.region
    (
        word(reaction.regions().subDict("ion").lookup("name"))
    );
    const labelList& cells
        = fluid.cellZones()[fluid.cellZones().findZoneID(reaction.zoneName())];
    const label wi = thermo_.composition().species()[phaseModel::water];
    const scalar W = thermo_.composition().W(wi)/1000;
    scalarField production(this->mesh().nCells(), 0);
    forAll(reactions_, k)
    {
        const activationOverpotentialModel& other = reactions_[k];
        if (other.zoneName() != reaction.zoneName())
        {
            continue;
        }
        if
        (
            other.phaseChange() != reaction.phaseChange()
         || word(other.regions().subDict("ion").lookup("name"))
                != ion.name()
        )
        {
            FatalErrorInFunction
                << "Reactions sharing a water zone must share phaseChange and ion region"
                << exit(FatalError);
        }
        const HashTable<scalar>& nu = other.nernst().rxnList();
        if (nu.found(phaseModel::water))
        {
            production += other.j().primitiveField()*W*nu[phaseModel::water]
                /mag(nu["e"])/dimF.value();
        }
    }
    dissolvedModel& dw = const_cast<dissolvedModel&>
    (
        ion.template lookupObject<dissolvedModel>(dissolvedModel::modelName)
    );
    scalarField& activity = const_cast<volScalarField&>(dw.act());
    scalarField& transfer = const_cast<volScalarField&>(dw.dmdt());
    const scalarField act0
    (
        phase.X(phaseModel::water).primitiveField()
            *thermo_.p().primitiveField()
            /saturation_->pSat(thermo_.T())().primitiveField()
        + 2*(scalar(1) - phase.primitiveField())
    );
    forAll(cells, c)
    {
        const label id = ion.cellMap()[fluid.cellMapIO()[cells[c]]];
        activity[id] = act0[cells[c]];
        transfer[id] = 0;
    }
    if (dissolved_ && dw.type() == "none")
    {
        FatalErrorInFunction
            << "dissolved true requires an enabled dissolved-water model"
            << exit(FatalError);
    }
    if (ion.cellZones().findZoneID(reaction.zoneName()) < 0)
    {
        FatalErrorInFunction << "Missing dissolved-water cellZone "
            << reaction.zoneName() << exit(FatalError);
    }
    dw.update(reaction.zoneName());
    const phaseModel& target
        = (!system.isSinglePhase() && reaction.phaseChange())
        ? system.phases()
              [Pair<word>(system.phases()[0].name(), system.phases()[1].name())
                   .other(phase.name())]
        : phase;
    if (&target != &phase && target.bulkReactionSource())
    {
        FatalErrorInFunction
            << "Cross-phase water routing requires an inert receiving phase"
            << exit(FatalError);
    }
    volScalarField& waterSource
        = const_cast<volScalarField&>(target.iDmdt(phaseModel::water));
    forAll(cells, c)
    {
        const label id = cells[c];
        const label mapped = ion.cellMap()[fluid.cellMapIO()[id]];
        if (dissolved_)
        {
            transfer[mapped] += production[id]/W;
        }
        const scalar source = production[id] - transfer[mapped]*W;
        if (&target == &phase)
        {
            waterSource[id] += source;
        }
        else
        {
            waterSource[id] = source;
        }
    }
}


template<class ReactionThermo>
Foam::tmp<Foam::fvScalarMatrix>
Foam::combustionModels::electroChemicalReaction<ReactionThermo>::R
(
    volScalarField& Y
) const
{
    const phaseModel& phase = this->mesh().template lookupObject<phaseModel>
    (
        thermo_.phasePropertyName("alpha")
    );
    const volScalarField& source = phase.iDmdt(Y.member());
    const dimensionedScalar zero("zero", source.dimensions(), 0);
    // Positive production remains explicit so absent species can nucleate.
    tmp<fvScalarMatrix> result = max(source, zero)
        + fvm::Sp(min(source, zero)/(max(Y, scalar(0)) + SMALL), Y);
    if (chemicalReaction_.valid())
    {
        // Native chemistry rates are per phase volume; electrochemical
        // rates are already per bulk volume.
        result.ref() += phase*chemicalReaction_->R(Y);
    }
    return result;
}


template<class ReactionThermo>
Foam::tmp<Foam::volScalarField>
Foam::combustionModels::electroChemicalReaction<ReactionThermo>::Qdot() const
{
    tmp<volScalarField> result
    (
        new volScalarField
        (
            IOobject
            (
                "electrochemicalHeat",
                this->mesh().time().timeName(),
                this->mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh(),
            dimensionedScalar("zero", dimEnergy/dimVolume/dimTime, 0)
        )
    );
    forAll(reactions_, r)
    {
        result.ref() += reactions_[r].Qdot();
    }
    if (chemicalReaction_.valid())
    {
        const phaseModel& phase
            = this->mesh().template lookupObject<phaseModel>
            (
                thermo_.phasePropertyName("alpha")
            );
        result.ref() += phase*chemicalReaction_->Qdot();
    }
    return result;
}


template<class ReactionThermo>
Foam::tmp<Foam::volScalarField>
Foam::combustionModels::electroChemicalReaction<ReactionThermo>::dQdotdT() const
{
    tmp<volScalarField> result
    (
        new volScalarField
        (
            IOobject
            (
                "electrochemicalHeatDerivative",
                this->mesh().time().timeName(),
                this->mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            this->mesh(),
            dimensionedScalar
            (
                "zero",
                dimEnergy/dimVolume/dimTime/dimTemperature,
                0
            )
        )
    );
    forAll(reactions_, r)
    {
        result.ref() += reactions_[r].dQdotdT();
    }
    return result;
}


template<class ReactionThermo>
bool Foam::combustionModels::electroChemicalReaction<ReactionThermo>::read()
{
    if (CombustionModel<ReactionThermo>::read())
    {
        if (chemicalReaction_.valid())
        {
            chemicalReaction_->read();
        }
        return true;
    }
    return false;
}


// ************************************************************************* //
