/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Find the maximum fluid-region Courant number for the global time-step
    control.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

scalar CoNum = -GREAT;

forAll(regions, i)
{
    if (regions[i].type() == "fluid")
    {
        const phaseSystem& phase
            = regions[i].lookupObject<phaseSystem>(phaseSystem::propertiesName);

        CoNum
            = max(regionCourantNo(regions[i], runTime, phase.phirMag()), CoNum);
    }
}
