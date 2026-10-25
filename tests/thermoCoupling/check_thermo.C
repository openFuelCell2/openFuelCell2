/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    Test-thermoCoupling

Description
    Perturb SOFC gas composition at imposed temperature and verify that the
    production Butler-Volmer source uses the updated mixture properties.
    Check the production thermal equation with manufactured heat sources and
    distinct current and old-time temperatures.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fuelCellSystem.H"
#include "phaseSystem.H"
#include "gravityMeshObject.H"
#include "rhoReactionThermo.H"
#include "constants.H"

using namespace Foam;

int main(int argc, char* argv[])
{
#include "setRootCaseLists.H"
#include "createTime.H"
#include "createMesh.H"
    meshObjects::gravity::New(runTime);
    fuelCellSystem cell(mesh);
    cell.mapFromCell();
    for (const word& name : wordList({ "air", "fuel" }))
    {
        fvMesh& region = runTime.lookupObjectRef<fvMesh>(name);
        phaseModel& phase
            = region.lookupObjectRef<phaseSystem>(phaseSystem::propertiesName)
                  .phases()[0];
        for (volScalarField& Y : phase.YActiveRef())
        {
            Y.primitiveFieldRef() *= 0.5;
        }
    }
    cell.correct();
    for (const word& name : wordList({ "air", "fuel" }))
    {
        const fvMesh& region = runTime.lookupObject<fvMesh>(name);
        const phaseModel& phase
            = region.lookupObject<phaseSystem>(phaseSystem::propertiesName)
                  .phases()[0];
        const rhoReactionThermo& thermo
            = refCast<const rhoReactionThermo>(phase.thermo());
        const bool anode = name == "fuel";
        const word species(anode ? "H2" : "O2");
        const label index = thermo.composition().species()[species];
        const scalar cRef = anode ? 26.3 : 5.4;
        const scalar direction = anode ? 1 : -1;
        const tmp<volScalarField> rho(phase.rho());
        const volScalarField& eta
            = region.lookupObject<volScalarField>("eta." + name);
        const volScalarField& j = region.lookupObject<volScalarField>("j");
        const labelList& cells
            = region.cellZones()[region.cellZones()
                                     .findZoneID(anode ? "acl" : "ccl")];
        scalar error = 0;
        for (const label c : cells)
        {
            const scalar concentration = rho()[c]*phase.Y()[index][c]
                /(thermo.composition().W(index)*1e-3);
            const scalar expected = 2e9*concentration/cRef
                *Foam::sinh
                (
                    direction*constant::physicoChemical::F.value()
                             *eta[c]
                             /(constant::physicoChemical::R.value()
                                *thermo.T()[c])
                );
            error = max
            (
                error,
                mag(j[c] - expected)/max(mag(expected), scalar(1))
            );
        }
        reduce(error, maxOp<scalar>());
        Info<< "Updated-mixture kinetic error " << name << " = " << error
            << endl;
        if (error > 1e-8)
        {
            FatalErrorInFunction << "Reaction used stale mixture properties"
                << exit(FatalError);
        }
    }
    volScalarField& TCell = cell.T();
    volScalarField& kCell = cell.k();
    volScalarField& rhoCpCell = cell.rhoCp();
    surfaceScalarField& rhoCpPhiCell = cell.rhoCpPhi();
    fvScalarMatrix& QdotCell = cell.Qdot();
    volScalarField& dQdotdTCell = cell.dQdotdT();

    kCell = dimensionedScalar(kCell.dimensions(), 1);
    for (fvPatchScalarField& patch : kCell.boundaryFieldRef())
    {
        patch == scalar(1);
    }
    rhoCpPhiCell = dimensionedScalar(rhoCpPhiCell.dimensions(), 0);

    // Expect 300 K after a frozen zero-source or implicit linear-sink step.
    // Old-time temperature differs from the heat-source evaluation temperature.
    for (const scalar derivative : scalarList({ 2, -2 }))
    {
        TCell.oldTime() = dimensionedScalar(dimTemperature, 280);
        TCell = dimensionedScalar(dimTemperature, 305);
        for (fvPatchScalarField& patch : TCell.boundaryFieldRef())
        {
            patch == scalar(300);
        }
        QdotCell *= 0.0;
        dQdotdTCell = dimensionedScalar(dQdotdTCell.dimensions(), derivative);
        if (derivative < 0)
        {
            QdotCell += dQdotdTCell*dimensionedScalar(dimTemperature, 5);
        }

#include "EEqns.H"

        const scalar error = gMax(mag(TCell.primitiveField() - scalar(300)));
        Info<< "Thermal source error for derivative " << derivative << " = "
            << error << endl;
        if (error > 1e-4)
        {
            FatalErrorInFunction << "Incorrect thermal source linearisation"
                << exit(FatalError);
        }
    }
    Info<< "Thermodynamic and thermal-source coupling checks passed" << endl;
    return 0;
}
