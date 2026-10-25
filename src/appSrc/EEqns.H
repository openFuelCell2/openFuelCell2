/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Assemble and solve the main-mesh temperature equation with mapped
    transport coefficients and linearized reaction heat.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

{
    //- Solving temperature
    Info<< "Solving for temperature:\n" << endl;

    // Only stabilising heat derivatives are implicit. The supplied derivative
    // holds current and reaction properties fixed; it is not a full Jacobian.
    // Anchor the source at the temperature used to evaluate this heat field.
    fvScalarMatrix E1Eqn
    (
        fvm::ddt(rhoCpCell, TCell) + fvm::div(rhoCpPhiCell, TCell)
        + fvm::SuSp(-fvc::div(rhoCpPhiCell), TCell)
        - fvm::laplacian(kCell, TCell) - QdotCell
        + fvm::SuSp(-dQdotdTCell, TCell) + dQdotdTCell*TCell
    );

    E1Eqn.relax();

    E1Eqn.solve();

    Info<< "T"
        << ": min = " << Foam::min(TCell.primitiveField())
        << ", mean = " << Foam::average(TCell.primitiveField())
        << ", max = " << Foam::max(TCell.primitiveField()) << endl;
}
