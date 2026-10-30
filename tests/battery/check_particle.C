/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    Test-batteryParticle

Description
    Check production particle diffusion against exact spherical mass balance,
    zero-flux equilibration and a spherical Neumann diffusion eigenmode.
\*---------------------------------------------------------------------------*/

#include "particleDiffusion.H"
#include "IOstreams.H"

using namespace Foam;

//- Integrate the particle concentration with exact spherical shell weights.
scalar meanConcentration(const scalarField& c)
{
    scalar value = 0;
    const scalar n = c.size();
    forAll(c, i)
    {
        value += c[i]*(pow3(scalar(i + 1)) - pow3(scalar(i)))/pow3(n);
    }
    return value;
}


//- Compare one backward-Euler step with a continuous spherical eigenfunction.
scalar modeError(const label n)
{
    const scalar lambda = 4.493409457909064;
    const scalar radius = 5e-6;
    const scalar D = 1e-14;
    const scalar dt = 50;
    scalarField initial(n), shape(n);
    forAll(initial, i)
    {
        const scalar a = scalar(i)/n;
        const scalar b = scalar(i + 1)/n;
        const scalar inner = -a*Foam::cos(lambda*a)/sqr(lambda)
            + Foam::sin(lambda*a)/pow3(lambda);
        const scalar outer = -b*Foam::cos(lambda*b)/sqr(lambda)
            + Foam::sin(lambda*b)/pow3(lambda);
        shape[i] = 3*(outer - inner)/(pow3(b) - pow3(a));
        initial[i] = 20000 + 100*shape[i];
    }
    scalarField evolved(initial);
    particleDiffusion::advance(evolved, initial, radius, D, dt, 0);
    const scalar decay = 1/(1 + D*sqr(lambda/radius)*dt);
    scalar squaredError = 0;
    forAll(initial, i)
    {
        const scalar weight
            = (pow3(scalar(i + 1)) - pow3(scalar(i)))/pow3(scalar(n));
        squaredError
            += weight*sqr(evolved[i] - 20000 - 100*decay*shape[i]);
    }
    return Foam::sqrt(squaredError);
}


int main()
{
    const label n = 24;
    const scalar radius = 5e-6;
    const scalar D = 1e-14;
    const scalar dt = 2;
    const scalar flux = 1e-6;
    scalarField c(n, 20000);
    for (label step = 1; step <= 100; ++step)
    {
        const scalarField old(c);
        particleDiffusion::advance(c, old, radius, D, dt, flux);
        const scalar exact = 20000 - 3*flux*dt*step/radius;
        if (mag(meanConcentration(c) - exact) > 1e-7)
        {
            FatalErrorInFunction << "Particle mass balance failed"
                << exit(FatalError);
        }
    }
    if (c.first() <= c.last())
    {
        FatalErrorInFunction << "Outward flux must deplete the surface"
            << exit(FatalError);
    }
    const scalar conserved = meanConcentration(c);
    for (label step = 0; step < 100; ++step)
    {
        const scalarField old(c);
        particleDiffusion::advance(c, old, radius, D, 1000, 0);
    }
    if (mag(meanConcentration(c) - conserved) > 1e-7 || max(c) - min(c) > 1e-5)
    {
        FatalErrorInFunction << "Sealed-particle equilibration failed"
            << exit(FatalError);
    }

    const scalar coarse = modeError(16);
    const scalar fine = modeError(32);
    if (fine > 0.4*coarse || fine > 0.02)
    {
        FatalErrorInFunction << "Particle diffusion eigenmode did not converge"
            << exit(FatalError);
    }
    Info<< "Spherical eigenmode errors: " << coarse << " " << fine << nl
        << "Particle extraction, sealed relaxation and eigenmode checks passed"
        << endl;
    return 0;
}
