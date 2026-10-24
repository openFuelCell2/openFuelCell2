/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Correct non-continuous phase enthalpy with interphase heat transfer over
    the configured energy-correction loop.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

for (int Ecorr = 0; Ecorr < nEnergyCorrectors; Ecorr++)
{
    phasePairKey pair(phase1_.name(), phase2_.name());
    phaseModel& phase = phaseModels_[pair.other(continuous_)];

    const volScalarField& alpha = phase;

    volVectorField& U = phase.URef();

    rhoThermo& thermo = phase.thermoRef();

    volScalarField& rho = thermo.rho();

    autoPtr<phaseSystem::heatTransferTable> heatTransferPtr(heatTransfer());

    phaseSystem::heatTransferTable& heatTransfer = heatTransferPtr();

    if (!phase.isothermal())
    {
        fvScalarMatrix EEqn
        (
            phase.heEqn()
            == *heatTransfer[phase.name()] + alpha*rho*(U & g)
                + fvOptions(alpha, rho, thermo.he())
        );

        EEqn.relax();
        fvOptions.constrain(EEqn);
        EEqn.solve();
        fvOptions.correct(thermo.he());
    }
}
