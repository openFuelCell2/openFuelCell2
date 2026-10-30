/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "particleDiffusion.H"
#include "fvCFD.H"

Foam::particleDiffusion::particleDiffusion
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    radius_(dict.get<scalar>("radius")),
    D_(dict.get<scalar>("D")),
    cs_(dict.get<label>("nRadial")),
    surface_
    (
        IOobject
        (
            "csSurface",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMoles/dimVolume, 0),
        "zeroGradient"
    ),
    average_
    (
        IOobject
        (
            "csAverage",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMoles/dimVolume, 0),
        "zeroGradient"
    )
{
    if (radius_ <= 0 || D_ <= 0 || cs_.size() < 2)
    {
        FatalIOErrorInFunction(dict)
            << "Require radius > 0, D > 0 and nRadial >= 2"
            << exit(FatalIOError);
    }
    forAll(cs_, ri)
    {
        cs_.set
        (
            ri,
            new volScalarField
            (
                IOobject
                (
                    "cs" + Foam::name(ri),
                    mesh.time().timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );
        cs_[ri].oldTime();
    }
}


void Foam::particleDiffusion::advance
(
    scalarField& concentration,
    const scalarField& oldConcentration,
    const scalar radius,
    const scalar diffusion,
    const scalar deltaT,
    const scalar flux
)
{
    const label n = concentration.size();
    const scalar dr = radius/n;
    scalarField lower(n, 0), diagonal(n), upper(n, 0), rhs(n);
    forAll(concentration, ri)
    {
        const scalar inner = ri*dr;
        const scalar outer = (ri + 1)*dr;
        const scalar volume = (pow3(outer) - pow3(inner))/3;
        lower[ri] = ri ? -diffusion*sqr(inner)/dr : 0;
        upper[ri] = ri + 1 < n ? -diffusion*sqr(outer)/dr : 0;
        diagonal[ri] = volume/deltaT - lower[ri] - upper[ri];
        rhs[ri] = volume/deltaT*oldConcentration[ri];
    }
    rhs.last() -= sqr(radius)*flux;

    // Thomas elimination retains the spherical finite-volume mass balance.
    for (label ri = 1; ri < n; ++ri)
    {
        const scalar factor = lower[ri]/diagonal[ri - 1];
        diagonal[ri] -= factor*upper[ri - 1];
        rhs[ri] -= factor*rhs[ri - 1];
    }
    concentration.last() = rhs.last()/diagonal.last();
    for (label ri = n - 2; ri >= 0; --ri)
    {
        concentration[ri]
            = (rhs[ri] - upper[ri]*concentration[ri + 1])/diagonal[ri];
    }
}


void Foam::particleDiffusion::solve(const scalarField& molarFlux)
{
    const label n = cs_.size();
    scalarField concentration(n), oldConcentration(n);
    // Force native old-time storage before assigning any current-time values.
    forAll(cs_, ri)
    {
        cs_[ri].oldTime();
    }
    forAll(molarFlux, celli)
    {
        forAll(cs_, ri)
        {
            concentration[ri] = cs_[ri][celli];
            oldConcentration[ri] = cs_[ri].oldTime()[celli];
        }
        advance
        (
            concentration,
            oldConcentration,
            radius_,
            D_,
            mesh_.time().deltaTValue(),
            molarFlux[celli]
        );
        forAll(cs_, ri)
        {
            cs_[ri][celli] = concentration[ri];
        }
    }
    forAll(cs_, ri)
    {
        cs_[ri].correctBoundaryConditions();
    }
    correct(molarFlux);
}


void Foam::particleDiffusion::correct(const scalarField& molarFlux)
{
    const scalar n = cs_.size();
    const scalar dr = radius_/n;
    surface_.primitiveFieldRef()
        = cs_.last().primitiveField() - 0.5*dr/D_*molarFlux;
    average_ = dimensionedScalar(average_.dimensions(), 0);
    forAll(cs_, ri)
    {
        const scalar weight
            = (pow3(scalar(ri + 1)) - pow3(scalar(ri)))/pow3(n);
        average_.primitiveFieldRef() += weight*cs_[ri].primitiveField();
    }
    surface_.correctBoundaryConditions();
    average_.correctBoundaryConditions();
}


// ************************************************************************* //
