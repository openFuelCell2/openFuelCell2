/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "porousElectrode.H"
#include "fvCFD.H"
#include "constants.H"

Foam::porousElectrode::porousElectrode
(
    const dictionary& dict,
    regionTypes::electric& electron,
    regionTypes::electrolyte& ion
)
:
    electron_(electron),
    ion_(ion),
    dict_(dict),
    cells_(),
    activeFraction_(dict_.get<scalar>("activeFraction")),
    cMax_(dict_.get<scalar>("cMax")),
    jRef_(dict_.get<scalar>("jRef")),
    ceRef_(dict_.get<scalar>("ceRef")),
    U_(Function1<scalar>::New("U", dict_)),
    particles_(electron_, dict_.subDict("particle")),
    jF_
    (
        IOobject
        (
            "jF",
            electron_.time().timeName(),
            electron_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        electron_,
        dimensionedScalar(dimCurrent/dimArea, 0),
        "zeroGradient"
    )
{
    const label zoneID
        = electron_.cellZones().findZoneID(dict_.get<word>("cellZone"));
    if (zoneID < 0 || !electron_.currentControlled())
    {
        FatalIOErrorInFunction(dict_)
            << "Require an existing electrode cellZone and galvanostatic "
            << "control on its electronic region" << exit(FatalIOError);
    }
    if
    (
        activeFraction_ <= 0 || activeFraction_ > 1 || cMax_ <= 0 || jRef_ <= 0
     || ceRef_ <= 0
    )
    {
        FatalIOErrorInFunction(dict_)
            << "Require 0 < activeFraction <= 1 and positive cMax, jRef, ceRef"
            << exit(FatalIOError);
    }
    cells_ = electron_.cellZones()[zoneID];
    particles_.correct
    (
        jF_.primitiveField()/constant::physicoChemical::F.value()
    );
}


void Foam::porousElectrode::correct()
{
    const scalar F = constant::physicoChemical::F.value();
    const scalar R = constant::physicoChemical::R.value();
    const scalar areaDensity = 3*activeFraction_/particles_.radius();
    const volScalarField& phiS = electron_.lookupObject<volScalarField>("phi");
    volScalarField& source = electron_.lookupObjectRef<volScalarField>("J");
    volScalarField& prime = electron_.lookupObjectRef<volScalarField>("jPrime");
    volScalarField& linear
        = electron_.lookupObjectRef<volScalarField>("jSource");
    source = dimensionedScalar(source.dimensions(), 0);
    prime = dimensionedScalar(prime.dimensions(), 0);
    linear = dimensionedScalar(linear.dimensions(), 0);

    for (const label celli : cells_)
    {
        const label ioni = ion_.cellMap()[electron_.cellMapIO()[celli]];
        const scalar theta = particles_.surface()[celli]/cMax_;
        const scalar exchange
            = 2*jRef_*sqrt(ion_.ce()[ioni]/ceRef_*theta*(1 - theta));
        const scalar eta
            = phiS[celli] - ion_.reactionPotential(ioni) - U_->value(theta);
        const scalar beta = F/(2*R*ion_.T()[ioni]);
        const scalar forward = exp(beta*eta);
        const scalar reverse = exp(-beta*eta);
        jF_[celli] = exchange*(forward - reverse);
        const scalar j = areaDensity*jF_[celli];
        const scalar jacobian
            = areaDensity*exchange*beta*(forward + reverse);

        // Identical actual current and diagonal feed both charge equations.
        source[celli] = -j;
        prime[celli] = jacobian;
        linear[celli] = -j + jacobian*phiS[celli];
        ion_.j()[ioni] += j;
        ion_.jPrime()[ioni] += jacobian;
        ion_.jSource()[ioni] += j + jacobian*ion_.phi()[ioni];
    }
    jF_.correctBoundaryConditions();
}


void Foam::porousElectrode::solvePotential()
{
    electron_.correct();
    electron_.solve();
}


void Foam::porousElectrode::solveParticles()
{
    particles_.solve
    (
        jF_.primitiveField()/constant::physicoChemical::F.value()
    );
}


Foam::scalar Foam::porousElectrode::reactionCurrent() const
{
    scalar current = 0;
    const scalar areaDensity = 3*activeFraction_/particles_.radius();
    for (const label celli : cells_)
    {
        current += areaDensity*jF_[celli]*electron_.V()[celli];
    }
    return returnReduce(current, sumOp<scalar>());
}


Foam::scalar Foam::porousElectrode::currentScale() const
{
    scalar volume = 0;
    for (const label celli : cells_)
    {
        volume += electron_.V()[celli];
    }
    return 3*activeFraction_/particles_.radius()*jRef_
        *returnReduce(volume, sumOp<scalar>());
}


Foam::scalar Foam::porousElectrode::terminalCurrent()
{
    volScalarField& phi = electron_.lookupObjectRef<volScalarField>("phi");
    const volScalarField& sigma
        = electron_.lookupObject<volScalarField>("sigma");
    fvScalarMatrix equation
    (
        -fvm::laplacian(sigma, phi, "laplacian(sigma,phi)")
    );
    const label patch
        = electron_.boundaryMesh().findPatchID(electron_.controlPatch());
    tmp<surfaceScalarField> flux = equation.flux();
    return gSum(flux().boundaryField()[patch]);
}


Foam::scalar Foam::porousElectrode::terminalPotential() const
{
    const label patch
        = electron_.boundaryMesh().findPatchID(electron_.controlPatch());
    const fvPatchScalarField& phi
        = electron_.lookupObject<volScalarField>("phi").boundaryField()[patch];
    const scalarField& area = electron_.magSf().boundaryField()[patch];
    return gSum(phi*area)/gSum(area);
}


Foam::scalar Foam::porousElectrode::lithium() const
{
    scalar amount = 0;
    for (const label celli : cells_)
    {
        amount += activeFraction_*particles_.average()[celli]
            *electron_.V()[celli];
    }
    return returnReduce(amount, sumOp<scalar>());
}


// ************************************************************************* //
