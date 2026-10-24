/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Set the initial timestep for the CHT MultiRegion solver.

\*---------------------------------------------------------------------------*/

if (adjustTimeStep)
{
    if ((runTime.timeIndex() == 0) && (CoNum > SMALL))
    {
        if (CoNum < SMALL)
        {
            CoNum = SMALL;
        }

        runTime.setDeltaT
        (
            min(maxCo/CoNum*runTime.deltaT().value(), maxDeltaT)
        );
        Info<< "deltaT = " << runTime.deltaT().value() << endl;
    }
}

// ************************************************************************* //
