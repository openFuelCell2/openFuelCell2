/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Assemble and optionally solve the single-phase momentum predictor.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

Info<< "Constructing momentum equations" << endl;

tmp<fvVectorMatrix> tUEqn(phase_.UEqn() == fvOptions(rho, U));

fvVectorMatrix& UEqn = tUEqn.ref();

porousZone_->addResistance(UEqn);
UEqn.relax();
fvOptions.constrain(UEqn);
U.correctBoundaryConditions();
fvOptions.correct(U);

if (pimple_.momentumPredictor())
{
    ::solve(UEqn == -fvc::grad(p_rgh_));

    fvOptions.correct(U);
}
