/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Solve active species mass-fraction equations in both phases, including
    interphase mass transfer.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

{
    autoPtr<phaseSystem::massTransferTable> massTransferPtr
    (
        this->massTransfer()
    );

    phaseSystem::massTransferTable& massTransfer(massTransferPtr());

    if (!phase1_.pure())
    {
        UPtrList<volScalarField>& Y1 = phase1_.YActiveRef();

        forAll(Y1, i)
        {
            fvScalarMatrix Y1iEqn
            (
                phase1_.YiEqn(Y1[i])
                == *massTransfer[Y1[i].name()] + fvOptions(alpha1, rho1, Y1[i])
            );

            Y1iEqn.relax();
            Y1iEqn.solve(mesh.solver("Yi"));

            Y1[i].max(SMALL);
            Y1[i].min(1.0);

            Info<< "Y: " << Y1[i].name() << ":" << gMin(Y1[i]) << " -> "
                << gMax(Y1[i]) << endl;
        }
    }

    if (!phase2_.pure())
    {
        UPtrList<volScalarField>& Y2 = phase2_.YActiveRef();

        forAll(Y2, i)
        {
            fvScalarMatrix Y2iEqn
            (
                phase2_.YiEqn(Y2[i])
                == *massTransfer[Y2[i].name()] + fvOptions(alpha2, rho2, Y2[i])
            );

            Y2iEqn.relax();
            Y2iEqn.solve(mesh.solver("Yi"));

            Y2[i].max(SMALL);
            Y2[i].min(1.0);

            Info<< "Y: " << Y2[i].name() << ":" << gMin(Y2[i]) << " -> "
                << gMax(Y2[i]) << endl;
        }
    }
}
