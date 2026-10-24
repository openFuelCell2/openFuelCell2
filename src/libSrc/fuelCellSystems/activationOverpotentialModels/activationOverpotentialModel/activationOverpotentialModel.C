/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "activationOverpotentialModel.H"
#include "phaseSystem.H"
#include "constants.H"
#include "zeroGradientFvPatchFields.H"
#include "FixedList.H"

// * * * * * * * * * * * * * * * * Static members  * * * * * * * * * * * * * * //

const Foam::scalar F = Foam::constant::physicoChemical::F.value();
const Foam::word Foam::activationOverpotentialModel::phiName("phi");
const Foam::word Foam::activationOverpotentialModel::jName("J");

namespace Foam
{
defineTypeNameAndDebug(activationOverpotentialModel, 0);
defineRunTimeSelectionTable(activationOverpotentialModel, dictionary);
}

// * * * * * * * * * * * * * * * * Protected function  * * * * * * * * * * * * * * //

void Foam::activationOverpotentialModel::createNernst()
{
    //- Create nernst model
    if (!nernst_.valid())
    {
        const phaseSystem& phaseSys
            = phase_.mesh().template lookupObject<phaseSystem>
            (
                phaseSystem::propertiesName
            );

        if (phaseChange_)
        {
            //- Get the name of the other phase
            const word name
                = Pair<word>
                (
                    phaseSys.phases()[0].name(),
                    phaseSys.phases()[1].name()
                )
                      .other(phase_.name());

            const phaseModel& phase1 = phaseSys.phases()[name];
            nernst_ = nernstModel::New
            (
                phase_,
                phase1,
                dict_.subDict("nernstModel")
            );
        }
        else
        {
            nernst_ = nernstModel::New
            (
                phase_,
                phase_,
                dict_.subDict("nernstModel")
            );
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //
Foam::activationOverpotentialModel::activationOverpotentialModel
(
    const phaseModel& phase,
    const dictionary& dict
)
:
    phase_(phase),
    dict_(dict),
    eta_
    (
        IOobject
        (
            IOobject::groupName
            (
                "eta",
                dict.lookupOrDefault<word>
                (
                    "reactionName",
                    phase.mesh().name()
                )
            ),
            phase.mesh().time().timeName(),
            phase.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phase.mesh(),
        dimensionedScalar("eta", dimensionSet(1, 2, -3, 0, 0, -1, 0), 0.0)
    ),
    phaseChange_(dict_.lookupOrDefault<Switch>("phaseChange", true)),
    zoneName_(dict_.lookup("zoneName")),
    regions_(dict_.subDict("regions")),
    species_(dict_.subDict("species")),
    phiNames_(dict_.lookup("phiNames")),
    relax_(dict_.lookupOrDefault<scalar>("relax", 1.0)),
    alpha_(dict_.lookupOrDefault<scalar>("alpha", 0.5)),
    gamma_(dict_.lookupOrDefault<scalar>("gamma", 1.0)),
    j0_("j0", dimCurrent/dimVolume, dict_),

    j_
    (
        IOobject
        (
            IOobject::groupName
            (
                "j",
                dict.lookupOrDefault<word>("reactionName", word::null)
            ),
            phase_.mesh().time().timeName(),
            phase_.mesh(),
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        phase_.mesh(),
        dimensionedScalar("j", dimCurrent/dimVolume, 0.0)
    )
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::activationOverpotentialModel::~activationOverpotentialModel()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
Foam::tmp<Foam::volScalarField> Foam::activationOverpotentialModel::Qdot() const
{
    tmp<volScalarField> q
    (
        new volScalarField
        (
            IOobject
            (
                IOobject::groupName("q", phase_.name()),
                eta_.mesh().time().timeName(),
                eta_.mesh()
            ),
            eta_.mesh(),
            dimensionedScalar("zero", dimEnergy/dimVolume/dimTime, 0)
        )
    );

    if (!nernst_.valid())
    {
        return q;
    }

    //- get the sub models
    const regionType& fluidPhase
        = region(word(regions_.subDict("fluid").lookup("name")));

    const scalarField& j = j_;
    const scalarField& T = phase_.thermo().T();

    const scalarField& eta = eta_;

    //- only consider catalyst zone
    label znId = fluidPhase.cellZones().findZoneID(zoneName_);
    const labelList& cells = fluidPhase.cellZones()[znId];

    scalar n = nernst_->rxnList()["e"];
    scalar sign = n/mag(n);

    forAll(cells, cellI)
    {
        label fluidId = cells[cellI];

        q.ref()[fluidId] = j[fluidId]
            *(sign*eta[fluidId]
               - T[fluidId]*nernst_->deltaS()[fluidId]
                   /mag(nernst_->rxnList()["e"])/F);
    }

    return q;
}


Foam::tmp<Foam::volScalarField>
Foam::activationOverpotentialModel::dQdotdT() const
{
    tmp<volScalarField> q
    (
        new volScalarField
        (
            IOobject
            (
                IOobject::groupName("dQdotdT", phase_.name()),
                eta_.mesh().time().timeName(),
                eta_.mesh()
            ),
            eta_.mesh(),
            dimensionedScalar
            (
                "zero",
                dimEnergy/dimVolume/dimTime/dimTemperature,
                0
            )
        )
    );

    if (!nernst_.valid())
    {
        return q;
    }

    const regionType& fluidPhase
        = region(word(regions_.subDict("fluid").lookup("name")));

    const scalarField& j = j_;

    label znId = fluidPhase.cellZones().findZoneID(zoneName_);
    const labelList& cells = fluidPhase.cellZones()[znId];

    const scalar n = nernst_->rxnList()["e"];

    forAll(cells, cellI)
    {
        label fluidId = cells[cellI];

        q.ref()[fluidId]
            = -j[fluidId]*nernst_->deltaS()[fluidId]/mag(n)/F;
    }

    return q;
}


// ************************************************************************* //

void Foam::activationOverpotentialModel::correctCharge()
{
    const regionType& fluid
        = region(word(regions_.subDict("fluid").lookup("name")));
    const label zone = fluid.cellZones().findZoneID(zoneName_);
    if (zone < 0)
    {
        FatalErrorInFunction << "Unknown reaction cellZone " << zoneName_
            << exit(FatalError);
    }
    const labelList& cells = fluid.cellZones()[zone];
    static const wordList roles({ "electron", "ion" });
    static const wordList fields({ "J", "jPrime", "jSource" });
    FixedList<scalarField, 6> previous;
    if (chargeFields_.empty())
    {
        chargeFields_.setSize(6);
        const word reactionName
        (
            dict_.lookupOrDefault<word>("reactionName", phase_.mesh().name())
        );
        forAll(roles, r)
        {
            const regionType& target
                = region(word(regions_.subDict(roles[r]).lookup("name")));
            forAll(fields, f)
            {
                const label k = 3*r + f;
                const volScalarField& total
                    = target.lookupObject<volScalarField>(fields[f]);
                chargeFields_.set
                (
                    k,
                    new volScalarField
                    (
                        IOobject
                        (
                            IOobject::groupName(fields[f], reactionName),
                            target.time().timeName(),
                            target,
                            IOobject::NO_READ,
                            IOobject::AUTO_WRITE
                        ),
                        target,
                        dimensionedScalar("zero", total.dimensions(), 0),
                        zeroGradientFvPatchScalarField::typeName
                    )
                );
            }
        }
    }
    forAll(roles, r)
    {
        const regionType& target
            = region(word(regions_.subDict(roles[r]).lookup("name")));
        forAll(fields, f)
        {
            const label k = 3*r + f;
            volScalarField& field
                = target.lookupObjectRef<volScalarField>(fields[f]);
            previous[k].setSize(cells.size());
            forAll(cells, c)
            {
                const label id = target.cellMap()[fluid.cellMapIO()[cells[c]]];
                previous[k][c] = field[id] - chargeFields_[k][id];
                field[id] = 0;
            }
        }
    }
    correct();
    forAll(roles, r)
    {
        const regionType& target
            = region(word(regions_.subDict(roles[r]).lookup("name")));
        forAll(fields, f)
        {
            const label k = 3*r + f;
            volScalarField& field
                = target.lookupObjectRef<volScalarField>(fields[f]);
            forAll(cells, c)
            {
                const label id = target.cellMap()[fluid.cellMapIO()[cells[c]]];
                chargeFields_[k][id] = field[id];
                field[id] += previous[k][c];
            }
        }
    }
}
