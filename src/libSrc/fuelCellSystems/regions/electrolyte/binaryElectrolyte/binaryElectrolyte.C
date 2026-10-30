/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "binaryElectrolyte.H"
#include "fvCFD.H"
#include "constants.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace regionTypes
{
defineTypeNameAndDebug(binaryElectrolyte, 0);
addToRunTimeSelectionTable(regionType, binaryElectrolyte, dictionary);
addNamedToRunTimeSelectionTable
(
    regionType,
    binaryElectrolyte,
    dictionary,
    electrolyte
);
}
}

Foam::regionTypes::binaryElectrolyte::binaryElectrolyte
(
    const fvMesh& mesh,
    const word& name
)
:
    electrolyte(mesh, name),
    ce_
    (
        IOobject
        (
            "ce",
            time().timeName(),
            *this,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        *this
    ),
    D_
    (
        IOobject("D", time().timeName(), *this),
        dimensionedScalar(dimArea/dimTime, dict_.get<scalar>("D"))
             *transportFactor_
    ),
    kappa_
    (
        IOobject("kappa", time().timeName(), *this),
        dimensionedScalar
        (
            dimCurrent/phi_.dimensions()/dimLength,
            dict_.get<scalar>("kappa")
        )*transportFactor_
    ),
    tPlus_(dict_.get<scalar>("transferenceNumber"))
{
    if
    (
        dict_.get<scalar>("D") <= 0 || dict_.get<scalar>("kappa") <= 0
     || tPlus_ < 0 || tPlus_ > 1
    )
    {
        FatalIOErrorInFunction(dict_)
            << "Require D > 0, kappa > 0 and 0 <= transferenceNumber <= 1"
            << exit(FatalIOError);
    }
    ce_.oldTime();
}


void Foam::regionTypes::binaryElectrolyte::solve()
{
    const scalarField previous(ce_.primitiveField());
    const dimensionedScalar faraday
    (
        "F",
        dimCurrent*dimTime/dimMoles,
        constant::physicoChemical::F.value()
    );
    fvScalarMatrix ceEqn
    (
        fvm::ddt(epsilon_, ce_) - fvm::laplacian(D_, ce_)
        == (1 - tPlus_)*j_/faraday
    );
    ceEqn.solve();
    transportError_ = gMax(mag(ce_.primitiveField() - previous))
        /gMax(ce_.primitiveField());
}


Foam::tmp<Foam::surfaceScalarField>
Foam::regionTypes::binaryElectrolyte::diffusionCurrent() const
{
    const dimensionedScalar RbyF
    (
        "RbyF",
        phi_.dimensions()/dimTemperature,
        constant::physicoChemical::R.value()
            /constant::physicoChemical::F.value()
    );
    const dimensionedScalar cRef("cRef", ce_.dimensions(), 1);
    const volScalarField logC(log(ce_/cRef));
    return 2*(1 - tPlus_)*RbyF*fvc::interpolate(kappa_)
        *fvc::interpolate(T_)*fvc::snGrad(logC)*magSf();
}


void Foam::regionTypes::binaryElectrolyte::solvePotential()
{
    fvScalarMatrix phiEqn
    (
        -fvm::laplacian(kappa_, phi_) + fvm::Sp(jPrime_, phi_)
        == jSource_ - fvc::div(diffusionCurrent())
    );
    if (phi_.needReference())
    {
        phiEqn.setReference(referenceCell_, 0, true);
    }
    phiEqn.solve();
}


void Foam::regionTypes::binaryElectrolyte::correctFluxes()
{
    fvScalarMatrix equation(-fvm::laplacian(kappa_, phi_));
    currentPhi_ = equation.flux() + diffusionCurrent();
}


// ************************************************************************* //
