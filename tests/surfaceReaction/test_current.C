/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    Test-surfaceReaction

Description
    Check signed local surface-current closure against prescribed-current
    voltages, including open circuit, reversal and a stiff ohmic limit.
\*---------------------------------------------------------------------------*/

#include "surfaceReactionCurrent.H"
#include "scalarField.H"
#include "IOstreams.H"
#include "error.H"

using namespace Foam;

int main()
{
    const scalarField imposed(List<scalar> { 0, 8000, -8000, 1e6, -1e6 });
    for (const scalar expected : imposed)
    {
        const scalar resistance = 3e-5;
        const scalar ka = 0.085;
        const scalar kc = 0.09;
        const scalar j0a = 10000;
        const scalar j0c = 3000;
        const scalar deltaV = resistance*expected
            + surfaceReaction::overpotential(expected, j0a, ka)
            + surfaceReaction::overpotential(expected, j0c, kc);
        const scalar actual = surfaceReaction::current
        (
            deltaV,
            resistance,
            j0a,
            j0c,
            ka,
            kc,
            1e-12,
            80
        );
        if (mag(actual - expected) > 1e-7)
        {
            FatalErrorInFunction << actual << " differs from " << expected
                << exit(FatalError);
        }
    }
    // Small PEM exchange currents must meet the global current tolerance even
    // when voltageTolerance alone permits a larger local current error.
    for (label test = 0; test < 10; ++test)
    {
        const scalarField area(3, scalar(1));
        const scalarField equilibrium(3, scalar(1.16));
        const scalarField resistance(3, scalar(1e-5 + test*1e-6));
        const scalarField j0a(3, scalar(2000));
        const scalarField j0c(3, scalar(0.0024));
        const scalarField k(3, scalar(0.03));
        scalarField current(3, Zero);
        surfaceReaction::voltage
        (
            true,
            8000,
            area,
            equilibrium,
            resistance,
            j0a,
            j0c,
            k,
            k,
            1e-10,
            1e-6,
            80,
            current
        );
        if (mag(sum(current)/current.size() - 8000) > 1e-6)
        {
            FatalErrorInFunction << "Inconsistent surface-current tolerances"
                << exit(FatalError);
        }
    }
    Info<< "Surface-current closure checks passed" << endl;
    return 0;
}
