/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    Test-surfaceReactionFields

Description
    Check actual reaction boundary convection/diffusion and main-mesh heat
    conservation using native fields, including the frozen DGM correction.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fuelCellSystem.H"
#include "regionTypeList.H"
#include "phaseSystem.H"
#include "gravityMeshObject.H"

using namespace Foam;

int main(int argc, char* argv[])
{
#include "setRootCaseLists.H"
#include "createTime.H"
#include "createMesh.H"

    meshObjects::gravity::New(runTime);
    fuelCellSystem fuelCell(mesh);
    fuelCell.mapFromCell();
    fuelCell.correct();
    const dictionary& properties = fuelCell.subDict("surfaceElectroChemistry");
    const bool pem
        = properties.getOrDefault<word>("type", "solidOxide") == "pem";

    for (const word& electrode : wordList({ "anode", "cathode" }))
    {
        const dictionary& settings = properties.subDict(electrode);
        fvMesh& region
            = runTime.lookupObjectRef<fvMesh>(settings.get<word>("region"));
        phaseSystem& fluid
            = region.lookupObjectRef<phaseSystem>(phaseSystem::propertiesName);
        phaseModel& phase = fluid.isSinglePhase()
            ? fluid.phases()[0]
            : fluid.phases()[settings.get<word>("gasPhase")];
        const label patchi
            = region.boundaryMesh().findPatchID(settings.get<word>("patch"));
        const fvPatch& patch = region.boundary()[patchi];
        const scalarField& total
            = region
                  .lookupObject<surfaceScalarField>
                  (
                      pem ? IOobject::groupName
                      (
                          "surfacePhaseMassFlux",
                          phase.name()
                      )
                          : word("surfaceMassFlux")
                  )
                  .boundaryField()[patchi];
        const tmp<volScalarField> rho(phase.rho());
        scalarField sumY(patch.size(), Zero);
        for (const volScalarField& Y : phase.Y())
        {
            sumY += Y.boundaryField()[patchi];
        }
        if (gMax(mag(sumY - scalar(1))) > 1e-10)
        {
            FatalErrorInFunction << "Boundary composition does not close"
                << exit(FatalError);
        }
        for (volScalarField& Y : phase.YActiveRef())
        {
            const fvPatchScalarField& boundary = Y.boundaryField()[patchi];
            const scalarField& D
                = region.lookupObject<volScalarField>("diffSp." + Y.member())
                      .boundaryField()[patchi];
            scalarField flux
            (
                -total*boundary
                - phase.boundaryField()[patchi]*rho().boundaryField()[patchi]
                    *D*boundary.snGrad()*patch.magSf()
            );
            const word correction("dgmCorrection." + Y.name());
            if (region.foundObject<surfaceScalarField>(correction))
            {
                flux += region.lookupObject<surfaceScalarField>(correction)
                            .boundaryField()[patchi];
            }
            const scalarField& production
                = region
                      .lookupObject<surfaceScalarField>
                      (
                          (pem ? word("surfaceSpeciesMassFlux.")
                               : word("surfaceMassFlux."))
                          + Y.name()
                      )
                      .boundaryField()[patchi];
            const scalar error = gMax(mag(flux + production));
            Info<< "Boundary flux error " << Y.name() << " = " << error
                << endl;
            if (error > 1e-15)
            {
                FatalErrorInFunction << "Incorrect Faraday species flux"
                    << exit(FatalError);
            }

            region.setFluxRequired(Y.name());
            fvScalarMatrix equation(phase.YiEqn(Y));
            scalarField matrixFlux(equation.flux()().boundaryField()[patchi]);
            if (region.foundObject<surfaceScalarField>(correction))
            {
                matrixFlux
                    += region.lookupObject<surfaceScalarField>(correction)
                           .boundaryField()[patchi];
            }
            const scalar matrixError = gMax(mag(matrixFlux + production));
            Info<< "Matrix boundary flux error " << Y.name() << " = "
                << matrixError << endl;
            if (matrixError > 1e-15)
            {
                FatalErrorInFunction << "Species matrix changed Faraday flux"
                    << exit(FatalError);
            }
        }
        const scalarField velocityFlux
        (
            phase.boundaryField()[patchi]*rho().boundaryField()[patchi]
            *(phase.U()().boundaryField()[patchi] & patch.Sf())
        );
        if (gMax(mag(velocityFlux + total)) > 1e-15)
        {
            FatalErrorInFunction << "Incorrect Faraday total mass flux"
                << exit(FatalError);
        }

        // Species changes at imposed temperature must update he consistently.
        const scalarField temperature(phase.thermo().T().primitiveField());
        for (volScalarField& Y : phase.YActiveRef())
        {
            Y.primitiveFieldRef() *= 0.5;
        }
        phase.correctThermo();
        if (gMax(mag(phase.thermo().T().primitiveField() - temperature)) > 1e-8)
        {
            FatalErrorInFunction << "Composition changed imposed temperature"
                << exit(FatalError);
        }
    }
    Info<< "Surface boundary field checks passed" << endl;
    return 0;
}
