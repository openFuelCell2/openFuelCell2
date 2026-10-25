/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "MultiComponentPhaseModel.H"
#include "compositionInput.H"

#include "phaseSystem.H"

#include "fvmDdt.H"
#include "fvmDiv.H"
#include "fvmSup.H"
#include "fvmLaplacian.H"
#include "fvcDdt.H"
#include "fvcDiv.H"
#include "fvMatrix.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasePhaseModel>
Foam::MultiComponentPhaseModel<BasePhaseModel>::MultiComponentPhaseModel
(
    const phaseSystem& fluid,
    const word& phaseName,
    const label index
)
:
    BasePhaseModel(fluid, phaseName, index),
    residualAlpha_("residualAlpha", dimless, fluid.mesh().solverDict("Yi")),
    inertIndex_(-1)
{
    const word inertSpecie
    (
        this->thermo_->lookupOrDefault("inertSpecie", word::null)
    );

    if (inertSpecie != word::null)
    {
        inertIndex_ = this->thermo_->composition().species()[inertSpecie];
    }

    PtrList<volScalarField>& Y = this->thermo_->composition().Y();

    //- Mixture mole fraction
    const volScalarField W(this->thermo_->W());

    //- Mole fraction, X
    X_.resize(Y.size());
    iDmdt_.resize(Y.size());

    //- Diffusion coefficients
    diffSp_.resize(Y.size());

    forAll(Y, i)
    {
        const dimensionedScalar Wi
        (
            "W",
            dimMass/dimMoles,
            this->thermo_->composition().W(i)
        );

        X_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "X." + Y[i].name(),
                    this->mesh().time().timeName(),
                    this->mesh(),
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                W*Y[i]/Wi
            )
        );

        iDmdt_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName("iDmdt" + phaseName, Y[i].member()),
                    this->mesh().time().timeName(),
                    this->mesh(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                this->mesh(),
                dimensionedScalar("iDmdt", dimDensity/dimTime, 0.0)
            )
        );

        if (i != inertIndex_ && this->thermo_->composition().active(i))
        {
            const label j = YActive_.size();
            YActive_.resize(j + 1);
            YActive_.set(j, &Y[i]);

            XActive_.resize(j + 1);
            XActive_.set(j, &X_[i]);
        }

        diffSp_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName("diffSp", Y[i].member()),
                    this->mesh().time().timeName(),
                    this->mesh(),
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                this->mesh(),
                dimensionedScalar
                (
                    "diff",
                    this->muEff()->dimensions()/dimDensity,
                    SMALL
                ),
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    // Diffusivity
    diffModels_.reset(new diffusivityModelList(this->mesh(), this->name()));
    if
    (
        diffModels_->usesDustyGas()
     && this->thermo_->subDict("thermoType")
                .template get<word>("equationOfState")
            != "perfectGas"
    )
    {
        FatalErrorInFunction
            << "DGM currently requires perfectGas thermodynamics"
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class BasePhaseModel>
Foam::MultiComponentPhaseModel<BasePhaseModel>::~MultiComponentPhaseModel()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasePhaseModel>
void Foam::MultiComponentPhaseModel<BasePhaseModel>::correctThermo()
{
    volScalarField Yt
    (
        IOobject
        (
            IOobject::groupName("Yt", this->name()),
            this->mesh().time().timeName(),
            this->mesh()
        ),
        this->mesh(),
        dimensionedScalar("zero", dimless, 0)
    );

    PtrList<volScalarField>& Yi = YRef();

    forAll(Yi, i)
    {
        if (i != inertIndex_)
        {
            Yt += Yi[i];
        }
    }

    if (inertIndex_ != -1)
    {
        Yi[inertIndex_] = scalar(1) - Yt;
        Yi[inertIndex_].max(0);

        Yt += Yi[inertIndex_];
    }

    //- Normalize
    forAll(Yi, i)
    {
        Yi[i] /= Yt;
    }

    // The main mesh owns continuous-phase temperature. Composition changes
    // must update its enthalpy, not invert stale enthalpy into a new temperature.
    if (!this->isothermal() && this->name() == this->fluid().continuous())
    {
        this->thermo_->he()
            = this->thermo_->he(this->thermo_->p(), this->thermo_->T());
    }
    BasePhaseModel::correctThermo();

    //- Mixture mole fraction
    const volScalarField W(this->thermo_->W());

    //- Update mole fraction X_
    forAll(Yi, i)
    {
        const dimensionedScalar Wi
        (
            "W",
            dimMass/dimMoles,
            this->thermo_->composition().W(i)
        );

        X_[i] = W*Yi[i]/Wi;
    }

    diffModels_->correct(X_, diffSp_, inertIndex_);
    if
    (
        diffModels_->usesDustyGas()
     && (inertIndex_ < 0 || gMin(*this) < 1 - 1e-8
         || gMax(*this) > 1 + 1e-8)
    )
    {
        FatalErrorInFunction
            << "dustyGas (general/wilke) requires alpha=1 and inertSpecie closure"
            << exit(FatalError);
    }
    if (diffModels_->coupled().active())
    {
        scalarField W(Yi.size());
        forAll(Yi, i)
        {
            W[i] = this->thermo_->composition().W(i);
            if (i != inertIndex_ && !this->thermo_->composition().active(i))
            {
                FatalErrorInFunction
                    << "DGM requires all non-inert species to be active"
                    << exit(FatalError);
            }
        }
        const tmp<volScalarField> density(this->thermo_->rho());
        diffModels_->coupled().correct
        (
            Yi,
            X_,
            W,
            *this,
            density(),
            this->thermo_->T(),
            this->thermo_->p(),
            diffSp_,
            inertIndex_
        );
    }
}


template<class BasePhaseModel>
bool Foam::MultiComponentPhaseModel<BasePhaseModel>::pure() const
{
    return false;
}


template<class BasePhaseModel>
Foam::tmp<Foam::fvScalarMatrix>
Foam::MultiComponentPhaseModel<BasePhaseModel>::YiEqn(volScalarField& Yi)
{
    const volScalarField& alpha = *this;
    const surfaceScalarField alphaRhoPhi(this->alphaRhoPhi());
    const tmp<volScalarField> trho(this->thermo().rho());
    const volScalarField& rho = trho();

    label speciesIndex = this->thermo_->composition().species()[Yi.member()];

    tmp<fvScalarMatrix> equation
    (
        fvm::ddt(alpha, rho, Yi)
            + fvm::div(alphaRhoPhi, Yi, "div(" + alphaRhoPhi.name() + ",Yi)")

            - fvm::laplacian
        (
            fvc::interpolate(alpha*rho)
                    *fvc::interpolate(diffSp_[speciesIndex]),
            Yi,
            "laplacian(diff,Yi)"
        )
        == (this->bulkReactionSource() ? scalar(1) + scalar(0)*alpha
                                       : scalar(1)*alpha)
                *this->reactionRateMatrix(Yi)

            + fvc::ddt(residualAlpha_*rho, Yi)
            - fvm::ddt(residualAlpha_*rho, Yi)
    );
    if (diffModels_->coupled().active())
    {
        equation.ref()
            += fvc::div(diffModels_->coupled().correction(speciesIndex));
    }
    return equation;
}


template<class BasePhaseModel>
const Foam::PtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::Y() const
{
    return this->thermo_->composition().Y();
}


template<class BasePhaseModel>
const Foam::PtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::iDmdt() const
{
    return iDmdt_;
}


template<class BasePhaseModel>
const Foam::PtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::X() const
{
    return X_;
}


template<class BasePhaseModel>
const Foam::volScalarField&
Foam::MultiComponentPhaseModel<BasePhaseModel>::Y(const word& name) const
{
    return this->thermo_->composition().Y(name);
}


template<class BasePhaseModel>
const Foam::volScalarField&
Foam::MultiComponentPhaseModel<BasePhaseModel>::iDmdt(const word& name) const
{
    return iDmdt_[this->thermo_->composition().species()[name]];
}


template<class BasePhaseModel>
const Foam::volScalarField&
Foam::MultiComponentPhaseModel<BasePhaseModel>::X(const word& name) const
{
    return X_[this->thermo_->composition().species()[name]];
}


template<class BasePhaseModel>
Foam::PtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::YRef()
{
    return this->thermo_->composition().Y();
}


template<class BasePhaseModel>
Foam::PtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::iDmdtRef()
{
    return iDmdt_;
}


template<class BasePhaseModel>
Foam::PtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::XRef()
{
    return X_;
}


template<class BasePhaseModel>
const Foam::UPtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::YActive() const
{
    return YActive_;
}


template<class BasePhaseModel>
const Foam::UPtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::XActive() const
{
    return XActive_;
}


template<class BasePhaseModel>
Foam::UPtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::YActiveRef()
{
    return YActive_;
}


template<class BasePhaseModel>
Foam::UPtrList<Foam::volScalarField>&
Foam::MultiComponentPhaseModel<BasePhaseModel>::XActiveRef()
{
    return XActive_;
}


template<class BasePhaseModel>
Foam::tmp<Foam::volScalarField>
Foam::MultiComponentPhaseModel<BasePhaseModel>::dmdt() const
{
    tmp<volScalarField> dmdt
    (
        volScalarField::New
        (
            IOobject::groupName("dmdt0", this->name()),
            this->mesh(),
            dimensionedScalar(dimDensity/dimTime, Zero)
        )
    );

    scalarField& dmdt0 = dmdt.ref();

    for (auto& iDmdt : iDmdt_)
    {
        dmdt0 += iDmdt;
    }

    return dmdt;
}


// ************************************************************************* //
