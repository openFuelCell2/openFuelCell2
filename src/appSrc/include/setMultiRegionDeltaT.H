/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Reset the timestep to maintain a constant maximum courant and
    diffusion Numbers. Reduction of time-step is immediate, but
    increase is damped to avoid unstable oscillations.

\*---------------------------------------------------------------------------*/

if (adjustTimeStep)
{
    if (CoNum == -GREAT)
    {
        CoNum = SMALL;
    }

    scalar maxDeltaTFluid = maxCo/(CoNum + SMALL);

    scalar deltaTFluid
        = min(min(maxDeltaTFluid, 1.0 + 0.1*maxDeltaTFluid), 1.2);

    runTime.setDeltaT(min(deltaTFluid*runTime.deltaT().value(), maxDeltaT));

    Info<< "deltaT = " << runTime.deltaT().value() << endl;
}

// ************************************************************************* //
