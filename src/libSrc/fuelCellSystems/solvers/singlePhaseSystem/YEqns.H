/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Solve enabled single-phase species equations and bound active mass
    fractions.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

{
    if (!phase_.pure() && Y)
    {
        UPtrList<volScalarField>& Y1 = phase_.YActiveRef();

        forAll(Y1, i)
        {
            fvScalarMatrix Y1iEqn(phase_.YiEqn(Y1[i]) == fvOptions(rho, Y1[i]));

            Y1iEqn.relax();
            Y1iEqn.solve(mesh.solver("Yi"));

            Y1[i].max(SMALL);
            Y1[i].min(1.0);

            Info<< "Y: " << Y1[i].name() << ":" << gMin(Y1[i]) << " -> "
                << gMax(Y1[i]) << endl;
        }
    }
}
