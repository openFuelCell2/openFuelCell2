/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "nernstPlanckElectrolyte.H"
#include "fvCFD.H"
#include "constants.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace regionTypes
{
defineTypeNameAndDebug(nernstPlanckElectrolyte, 0);
addToRunTimeSelectionTable(regionType, nernstPlanckElectrolyte, dictionary);
}
}

namespace
{
const Foam::dimensionedScalar faraday
(
    "F",
    Foam::dimCurrent*Foam::dimTime/Foam::dimMoles,
    Foam::constant::physicoChemical::F.value()
);
const Foam::dimensionedScalar gasConstant
(
    "R",
    Foam::dimEnergy/Foam::dimMoles/Foam::dimTemperature,
    Foam::constant::physicoChemical::R.value()
);
}

Foam::regionTypes::nernstPlanckElectrolyte::nernstPlanckElectrolyte
(
    const fvMesh& mesh,
    const word& name
)
:
    electrolyte(mesh, name),
    names_(dict_.subDict("ions").toc()),
    z_(names_.size()),
    diffusion_(names_.size()),
    reacting_(names_.find(dict_.get<word>("reactingIon"))),
    dependent_(names_.find(dict_.get<word>("dependentIon"))),
    cRef_(dict_.get<scalar>("cRef")),
    c_(names_.size()),
    nPhi_(names_.size())
{
    if
    (
        reacting_ < 0 || dependent_ < 0 || reacting_ == dependent_
     || cRef_ <= 0
    )
    {
        FatalIOErrorInFunction(dict_)
            << "Select distinct declared reactingIon/dependentIon and cRef > 0"
            << exit(FatalIOError);
    }
    forAll(names_, i)
    {
        const dictionary& ion = dict_.subDict("ions").subDict(names_[i]);
        z_[i] = ion.get<scalar>("z");
        diffusion_[i] = ion.get<scalar>("D");
        if (diffusion_[i] <= 0)
        {
            FatalIOErrorInFunction(ion)
                << "Ion D must be positive" << exit(FatalIOError);
        }
        c_.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    "c." + names_[i],
                    time().timeName(),
                    *this,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                *this
            )
        );
        setFluxRequired(c_[i].name());
        nPhi_.set
        (
            i,
            new surfaceScalarField
            (
                IOobject
                (
                    "nPhi." + names_[i],
                    time().timeName(),
                    *this,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                *this,
                dimensionedScalar(dimMoles/dimTime, 0)
            )
        );
    }
    if (z_[reacting_] != 1 || z_[dependent_] == 0)
    {
        FatalIOErrorInFunction(dict_)
            << "The battery reacting ion must have z = 1; dependentIon needs z != 0"
            << exit(FatalIOError);
    }
    closeCharge();
    forAll(c_, i)
    {
        c_[i].oldTime();
    }
}


void Foam::regionTypes::nernstPlanckElectrolyte::closeCharge()
{
    scalarField charge(nCells(), 0);
    forAll(c_, i)
    {
        if (i != dependent_)
        {
            charge += z_[i]*c_[i].primitiveField();
        }
    }
    c_[dependent_].primitiveFieldRef() = -charge/z_[dependent_];
    c_[dependent_].correctBoundaryConditions();
}


Foam::tmp<Foam::surfaceScalarField>
Foam::regionTypes::nernstPlanckElectrolyte::migrationFlux(const label i) const
{
    const dimensionedScalar D("D", dimArea/dimTime, diffusion_[i]);
    return -z_[i]*D*faraday/gasConstant
        *fvc::interpolate(transportFactor_/T_)*fvc::snGrad(phi_)*magSf();
}


Foam::tmp<Foam::fv::convectionScheme<Foam::scalar>>
Foam::regionTypes::nernstPlanckElectrolyte::convection
(
    const surfaceScalarField& migration
) const
{
    return fv::convectionScheme<scalar>::New
    (
        *this,
        migration,
        divScheme("div(ionMigration,c)")
    );
}


Foam::tmp<Foam::surfaceScalarField>
Foam::regionTypes::nernstPlanckElectrolyte::diffusionFlux(const label i)
{
    const dimensionedScalar D("D", dimArea/dimTime, diffusion_[i]);
    fvScalarMatrix equation(-fvm::laplacian(D*transportFactor_, c_[i]));
    return equation.flux();
}


void Foam::regionTypes::nernstPlanckElectrolyte::solve()
{
    transportError_ = 0;
    forAll(c_, i)
    {
        if (i == dependent_)
        {
            continue;
        }
        const scalarField previous(c_[i].primitiveField());
        const dimensionedScalar D("D", dimArea/dimTime, diffusion_[i]);
        const surfaceScalarField migration(migrationFlux(i));
        tmp<fv::convectionScheme<scalar>> scheme = convection(migration);
        fvScalarMatrix equation
        (
            fvm::ddt(epsilon_, c_[i])
                - fvm::laplacian(D*transportFactor_, c_[i])
                + scheme->fvmDiv(migration, c_[i])
            == scalar(i == reacting_)*j_/faraday
        );
        equation.solve();
        transportError_ = max
        (
            transportError_,
            gMax(mag(c_[i].primitiveField() - previous))/cRef_
        );
    }
    closeCharge();
}


void Foam::regionTypes::nernstPlanckElectrolyte::solvePotential()
{
    surfaceScalarField conductivity
    (
        IOobject
        (
            "conductivityFaces",
            time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        *this,
        dimensionedScalar(dimCurrent/phi_.dimensions()/dimLength, 0)
    );
    surfaceScalarField diffusionCurrent
    (
        IOobject
        (
            "diffusionCurrent",
            time().timeName(),
            *this,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        *this,
        dimensionedScalar(dimCurrent, 0)
    );
    forAll(c_, i)
    {
        const dimensionedScalar D("D", dimArea/dimTime, diffusion_[i]);
        const surfaceScalarField migration(migrationFlux(i));
        tmp<fv::convectionScheme<scalar>> scheme = convection(migration);
        conductivity += sqr(z_[i]*faraday)*D/gasConstant
            *fvc::interpolate(transportFactor_/T_)
            *scheme->interpolate(migration, c_[i]);
        diffusionCurrent += faraday*z_[i]*diffusionFlux(i);
    }
    fvScalarMatrix equation
    (
        -fvm::laplacian(conductivity, phi_) + fvm::Sp(jPrime_, phi_)
        == jSource_ - fvc::div(diffusionCurrent)
    );
    if (phi_.needReference())
    {
        equation.setReference(referenceCell_, 0, true);
    }
    equation.solve();
}


void Foam::regionTypes::nernstPlanckElectrolyte::correctFluxes()
{
    currentPhi_ = dimensionedScalar(dimCurrent, 0);
    forAll(c_, i)
    {
        const surfaceScalarField migration(migrationFlux(i));
        tmp<fv::convectionScheme<scalar>> scheme = convection(migration);
        nPhi_[i] = diffusionFlux(i) + scheme->flux(migration, c_[i]);
        currentPhi_ += faraday*z_[i]*nPhi_[i];
    }
}


Foam::scalar Foam::regionTypes::nernstPlanckElectrolyte::reactionPotential
(
    const label celli
) const
{
    return phi_[celli]
        + constant::physicoChemical::R.value()*T_[celli]
        /constant::physicoChemical::F.value()
        *log(c_[reacting_][celli]/cRef_);
}


// ************************************************************************* //
