/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "phaseModel.H"
#include "phaseSystem.H"
#include "diameterModel.H"
#include "fvMatrix.H"
#include "surfacePhaseFractionFvPatchScalarField.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
defineTypeNameAndDebug(phaseModel, 0);
defineRunTimeSelectionTable(phaseModel, dictionary);
}

const Foam::word Foam::phaseModel::water("H2O");

Foam::tmp<Foam::fvScalarMatrix>
Foam::phaseModel::reactionRateMatrix(volScalarField& Y) const
{
    return tmp<fvScalarMatrix>::New(Y, dimMass/dimTime);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::phaseModel::phaseModel
(
    const phaseSystem& fluid,
    const word& phaseName,
    const label index
)
:
    volScalarField
    (
        IOobject
        (
            IOobject::groupName("alpha", phaseName),
            fluid.mesh().time().timeName(),
            fluid.mesh(),
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        fluid.mesh(),
        dimensionedScalar("alpha", dimless, 1)
    ),

    fluid_(fluid),
    name_(word::null),
    index_(index),
    residualAlpha_
    (
        "residualAlpha",
        dimless,
        fluid.subDict(phaseName).lookupOrDefault<scalar>
        (
            "residualAlpha",
            1.0e-4
        )
    ),
    alphaMax_
    (
        fluid.subDict(phaseName).lookupOrDefault<scalar>("alphaMax", 1.0)
    )
{
    //     Info << word(fluid.lookup("type")) << endl;
    if (word(fluid.lookup("type")) != "singlePhaseSystem")
    {
        diameterModel_ = diameterModel::New(fluid.subDict(phaseName), *this);

        //- Set name for multi-phase flows
        name_ = phaseName;
    }

    //- Rename this field
    this->rename(IOobject::groupName(this->member(), name_));
}


Foam::autoPtr<Foam::phaseModel> Foam::phaseModel::clone() const
{
    NotImplemented;
    return autoPtr<phaseModel>(nullptr);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::phaseModel::~phaseModel()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::word& Foam::phaseModel::name() const
{
    return name_;
}


const Foam::word& Foam::phaseModel::keyword() const
{
    return name_;
}


Foam::label Foam::phaseModel::index() const
{
    return index_;
}


const Foam::phaseSystem& Foam::phaseModel::fluid() const
{
    return fluid_;
}


const Foam::dimensionedScalar& Foam::phaseModel::residualAlpha() const
{
    return residualAlpha_;
}


Foam::scalar Foam::phaseModel::alphaMax() const
{
    return alphaMax_;
}


Foam::tmp<Foam::volScalarField> Foam::phaseModel::d() const
{
    return diameterModel_().d();
}


const Foam::autoPtr<Foam::diameterModel>& Foam::phaseModel::dPtr() const
{
    return diameterModel_;
}


void Foam::phaseModel::correct()
{
    if (diameterModel_.valid())
    {
        diameterModel_->correct();
    }
}


void Foam::phaseModel::correctKinematics()
{
}


void Foam::phaseModel::correctThermo()
{
}


void Foam::phaseModel::correctTurbulence()
{
}


void Foam::phaseModel::correctEnergyTransport()
{
}


bool Foam::phaseModel::read()
{
    if (diameterModel_.valid())
    {
        return diameterModel_->read(fluid_.subDict(name_));
    }
    else
    {
        return true;
    }
}


void Foam::phaseModel::correctInflowOutflow(surfaceScalarField& alphaPhi) const
{
    surfaceScalarField::Boundary& alphaPhiBf = alphaPhi.boundaryFieldRef();
    const volScalarField::Boundary& alphaBf = boundaryField();
    const tmp<surfaceScalarField> tphi(phi());
    const surfaceScalarField::Boundary& phiBf = tphi().boundaryField();

    forAll(alphaPhiBf, patchi)
    {
        fvsPatchScalarField& alphaPhip = alphaPhiBf[patchi];

        if (!alphaPhip.coupled())
        {
            if (isA<surfacePhaseFractionFvPatchScalarField>(alphaBf[patchi]))
            {
                alphaPhip
                    = refCast<const surfacePhaseFractionFvPatchScalarField>
                    (
                        alphaBf[patchi]
                    )
                          .volumeFlux();
            }
            else
            {
                alphaPhip = phiBf[patchi]*alphaBf[patchi];
            }
        }
    }
}


// ************************************************************************* //
