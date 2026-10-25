/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    Test-electricCurrent

Description
    Check the production electric region against two resistors in series.
    Conductivities 1 and 10 S/m occupy equal halves of a unit cube.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "electric.H"

using namespace Foam;

int main(int argc, char* argv[])
{
#include "setRootCaseLists.H"
#include "createTime.H"
#include "createMesh.H"

    regionTypes::electric conductor(mesh, "conductor");
    conductor.correct();
    conductor.solve();
    const volVectorField& current = conductor.lookupObject<volVectorField>("i");
    const volScalarField& sigma
        = conductor.lookupObject<volScalarField>("sigma");
    const scalar exact = 1/(0.5/1 + 0.5/10);
    const scalar error
        = gMax(mag(current.primitiveField() - vector(-exact, 0, 0)));
    const scalar power = fvc::domainIntegrate(magSqr(current)/sigma).value();
    Info<< "Series-conductor current error = " << error << nl
        << "Joule power = " << power << "; exact = " << exact << endl;
    if (error > 1e-8 || mag(power - exact) > 1e-8)
    {
        FatalErrorInFunction << "Inconsistent current across conductivity jump"
            << exit(FatalError);
    }
    Info<< "Electric current and Joule-power checks passed" << endl;
    return 0;
}
