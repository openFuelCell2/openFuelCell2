/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceReactionCurrent.H"
#include "dictionary.H"
#include "PstreamReduceOps.H"

Foam::scalar Foam::surfaceReaction::voltage
(
    bool galvanostatic,
    scalar target,
    const scalarField& area,
    const scalarField& equilibrium,
    const scalarField& resistance,
    const scalarField& j0a,
    const scalarField& j0c,
    const scalarField& ka,
    const scalarField& kc,
    scalar voltageTolerance,
    scalar currentTolerance,
    label maxIter,
    scalarField& j
)
{
    const scalar totalArea = gSum(area);
    scalar activeArea = 0;
    forAll(j, facei)
    {
        if (j0a[facei] > 0 && j0c[facei] > 0)
        {
            activeArea += area[facei];
        }
    }
    reduce(activeArea, sumOp<scalar>());
    if (activeArea == 0)
    {
        if (galvanostatic && target != 0)
        {
            FatalErrorInFunction << "No active reaction area"
                << exit(FatalError);
        }
        j = Zero;
        return galvanostatic ? gSum(equilibrium*area)/totalArea : target;
    }
    scalar lower = VGREAT, upper = -VGREAT;
    if (galvanostatic)
    {
        const scalar uniformCurrent = target*totalArea/activeArea;
        forAll(j, facei)
        {
            if (j0a[facei] > 0 && j0c[facei] > 0)
            {
                const scalar v = equilibrium[facei]
                    - resistance[facei]*uniformCurrent
                    - overpotential(uniformCurrent, j0a[facei], ka[facei])
                    - overpotential(uniformCurrent, j0c[facei], kc[facei]);
                lower = min(lower, v);
                upper = max(upper, v);
            }
        }
        reduce(lower, minOp<scalar>());
        reduce(upper, maxOp<scalar>());
    }
    scalar voltage = galvanostatic ? 0.5*(lower + upper) : target;
    for (label iter = 0; iter < maxIter; ++iter)
    {
        forAll(j, facei)
        {
            j[facei] = j0a[facei] > 0 && j0c[facei] > 0
                ? current
                (
                    equilibrium[facei] - voltage,
                    resistance[facei],
                    j0a[facei],
                    j0c[facei],
                    ka[facei],
                    kc[facei],
                    // Reserve half the current error budget for local roots.
                    min
                    (
                        voltageTolerance,
                        0.5*resistance[facei]*currentTolerance
                    ),
                    maxIter
                )
                : 0;
        }
        const scalar mean = gSum(j*area)/totalArea;
        if (!galvanostatic || mag(mean - target) <= currentTolerance)
        {
            return voltage;
        }
        if (mean > target)
        {
            lower = voltage;
        }
        else
        {
            upper = voltage;
        }
        voltage = 0.5*(lower + upper);
    }
    FatalErrorInFunction << "Surface current control did not converge"
        << exit(FatalError);
    return voltage;
}
