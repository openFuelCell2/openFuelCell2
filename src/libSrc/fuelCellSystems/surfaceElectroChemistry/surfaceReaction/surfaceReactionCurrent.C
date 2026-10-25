/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceReactionCurrent.H"
#include "error.H"

Foam::scalar Foam::surfaceReaction::overpotential
(
    scalar j,
    scalar j0,
    scalar k
)
{
    return k*Foam::asinh(j/(2*j0));
}


Foam::scalar Foam::surfaceReaction::current
(
    scalar deltaV,
    scalar resistance,
    scalar j0Anode,
    scalar j0Cathode,
    scalar kAnode,
    scalar kCathode,
    scalar tolerance,
    label maxIter
)
{
    // Positive ASR brackets the root between zero and the ohmic current.
    scalar lower = min(scalar(0), deltaV/resistance);
    scalar upper = max(scalar(0), deltaV/resistance);
    scalar j = 0;

    for (label iter = 0; iter < maxIter; ++iter)
    {
        const scalar residual = resistance*j
            + overpotential(j, j0Anode, kAnode)
            + overpotential(j, j0Cathode, kCathode) - deltaV;

        if (mag(residual) <= tolerance)
        {
            return j;
        }
        if (residual > 0)
        {
            upper = j;
        }
        else
        {
            lower = j;
        }

        const scalar derivative = resistance
            + kAnode/Foam::sqrt(sqr(j) + 4*sqr(j0Anode))
            + kCathode/Foam::sqrt(sqr(j) + 4*sqr(j0Cathode));
        const scalar next = j - residual/derivative;
        j = next > lower && next < upper ? next : 0.5*(lower + upper);
    }

    FatalErrorInFunction << "Surface-current closure did not converge"
        << exit(FatalError);
    return j;
}
