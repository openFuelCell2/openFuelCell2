/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Assemble two-phase face-momentum equations for pressure-velocity
    coupling.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

Info<< "Constructing face momentum equations" << endl;

fvVectorMatrix
    U1Eqn(U1, rho1.dimensions()*U1.dimensions()*dimVol/dimTime);
fvVectorMatrix
    U2Eqn(U2, rho2.dimensions()*U2.dimensions()*dimVol/dimTime);

{
    momentumTransfer(); // !!! Update coefficients shouldn't be necessary
    //     This should be done on demand

    autoPtr<phaseSystem::momentumTransferTable> momentumTransferPtr
    (
        momentumTransferf()
    );

    phaseSystem::momentumTransferTable& momentumTransfer(momentumTransferPtr());

    {
        U1Eqn
            = (phase1_.UfEqn()
               == *momentumTransfer[phase1_.name()]
                   + fvOptions(alpha1, rho1, U1));
        porousZone_->addResistance(U1Eqn);
        U1Eqn.relax();
        fvOptions.constrain(U1Eqn);
        U1.correctBoundaryConditions();
        fvOptions.correct(U1);
    }

    {
        porousZone_->dpcds(pc_, dpcds_);

        U2Eqn
            = (phase2_.UfEqn()
               == *momentumTransfer[phase2_.name()]
                   + fvOptions(alpha2, rho2, U2)
                   + alpha2*(dpcds_ & fvc::grad(alpha2)));
        porousZone_->addResistance(U2Eqn);
        U2Eqn.relax();
        fvOptions.constrain(U2Eqn);
        U2.correctBoundaryConditions();
        fvOptions.correct(U2);
    }
}
