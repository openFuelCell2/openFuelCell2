/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    openFuelCell

Description
    Steady (transient) solver for multiple region heat and mass transfer problems:
    e.g. fuel cells and electrolyzers...
    The solver works for several types of fuel cell and electrolyzer applications.
    The solver also provides a framework for multiple region and multiphysical modeling and simulations.

Contributors
    Shidong Zhang (s.zhang@fz-juelich.de)
    Steven B. Beale (s.beale@fz-juelich.de)
    Steffen Hess (s.hess@fz-juelich.de)

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"

#include "regionTypeList.H"
#include "fuelCellSystem.H"
#include "phaseSystem.H"
#include "regionCourantNo.H"
#include "phaseCompressibleTurbulenceModel.H"
#include "pimpleControl.H"
#include "localEulerDdtScheme.H"
#include "fvcSmooth.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char* argv[])
{
    argList::addNote
    (
        "Steady (transient) solver for multiple region heat and mass transfer problems: "
        "e.g. fuel cells and electrolyzers..."
        " The solver works for several types of fuel cell and electrolyzer applications."
        " The solver also provides a framework for multiple region and multiphysical modeling and simulations."
    );

#include "setRootCaseLists.H"
#include "createTime.H"
#include "createMesh.H"
#include "createFields.H"
#include "createTimeControls.H"

    if (!LTS)
    {
#include "multiRegionCourantNo.H"
#include "setInitialMultiRegionDeltaT.H"
    }

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    // Outer reaction/potential corrections within each time step.
    const label nCouplingIter
        = mesh.solutionDict().lookupOrDefault<label>("nCouplingIter", 3);

    if (nCouplingIter < 1)
    {
        FatalIOErrorInFunction(mesh.solutionDict())
            << "nCouplingIter must be at least 1" << exit(FatalIOError);
    }

    fuelCell.mapToCell();

    while (runTime.run())
    {
        runTime++;
        Info<< "\nTime = " << runTime.timeName() << nl << endl;

        if (!LTS)
        {
#include "createTimeControls.H"
#include "multiRegionCourantNo.H"
#include "setMultiRegionDeltaT.H"
        }
        else
        {
            fuelCell.setRDeltaT();
        }

        fuelCell.mapFromCell();

        for
        (
            label couplingIter = 0; couplingIter < nCouplingIter;
             ++couplingIter
        )
        {
            Info<< "\nElectrochemical coupling iteration " << couplingIter + 1
                << '/' << nCouplingIter << nl << endl;

            fuelCell.correct();

            // Solve flow/species once, then refresh only the electric fields.
            if (couplingIter == 0)
            {
                fuelCell.solve();
            }
            else
            {
                fuelCell.solveElectric();
            }
        }

        fuelCell.finalizeReactionCurrents();

        fuelCell.mapToCell();

#include "EEqns.H"

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s\n\n"
            << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
