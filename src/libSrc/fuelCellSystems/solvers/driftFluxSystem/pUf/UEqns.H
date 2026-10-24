/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Assemble face-momentum equations for the drift-flux pressure-velocity
    coupling.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

Info<< "Constructing face momentum equations" << endl;

fvVectorMatrix UEqn(U_, rho_.dimensions()*U_.dimensions()*dimVol/dimTime);

{
    {
        porousZone_->dpcds(pc_, dpcds_);

        UEqn
            = (fvm::ddt(rho_, U_) + fvm::div(rhoPhi_, U_) + MRF_.DDt(rho_, U_)
                   + fvc::div(UdmModel_->tauDm())
                   + turbulence_->divDevRhoReff(U_)
               == fvOptions(rho_, U_) + alpha2*(dpcds_ & fvc::grad(alpha2)));
        porousZone_->addResistance(UEqn);
        UEqn.relax();
        fvOptions.constrain(UEqn);
        U_.correctBoundaryConditions();
        fvOptions.correct(U_);
    }
}
