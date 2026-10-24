/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Inline access to the two drift-flux phases and selection of the opposite
    phase.
\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

inline const Foam::phaseModel& Foam::driftFluxSystem::phase1() const
{
    return phase1_;
}


inline Foam::phaseModel& Foam::driftFluxSystem::phase1()
{
    return phase1_;
}


inline const Foam::phaseModel& Foam::driftFluxSystem::phase2() const
{
    return phase2_;
}


inline Foam::phaseModel& Foam::driftFluxSystem::phase2()
{
    return phase2_;
}


inline const Foam::phaseModel&
Foam::driftFluxSystem::otherPhase(const phaseModel& phase) const
{
    if (&phase == &phase1_)
    {
        return phase2_;
    }
    else
    {
        return phase1_;
    }
}


// ************************************************************************* //
