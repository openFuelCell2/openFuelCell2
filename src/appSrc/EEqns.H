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

    // Optional secant estimate of the heat-source derivative [W/(m3 K)].
    // Only its stabilizing part is added, anchored at the current T, so a
    // converged solution is unchanged. It is held where T changed by no more
    // than thermalSecantMinDeltaT [K].
    if (mesh.solutionDict().getOrDefault<Switch>("thermalSecant", false))
    {
        const scalar minDeltaT = mesh.solutionDict().getOrDefault<scalar>
        (
            "thermalSecantMinDeltaT",
            0.1
        );

        if (minDeltaT <= 0)
        {
            FatalIOErrorInFunction(mesh.solutionDict())
                << "thermalSecantMinDeltaT must be positive"
                << exit(FatalIOError);
        }

        // Explicit heat source of this thermal solve [W/m3]
        const scalarField q(-QdotCell.source()/mesh.V().field());

        if (secantPrimed)
        {
            forAll(q, celli)
            {
                const scalar dT = TCell[celli] - TSecant[celli];

                if (mag(dT) > minDeltaT)
                {
                    cSecant[celli] =
                        max(-(q[celli] - qSecant[celli])/dT, scalar(0));
                }
            }
        }

        TSecant = TCell.primitiveField();
        qSecant = q;
        secantPrimed = true;

        // Coefficient beyond the implicit part of dQdotdT [W/(m3 K)]
        volScalarField::Internal secantCoeff
        (
            IOobject("thermalSecantCoeff", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dQdotdTCell.dimensions(), Zero)
        );

        secantCoeff.field() = max
        (
            cSecant - max(-dQdotdTCell.primitiveField(), scalar(0)),
            scalar(0)
        );

        Info<< "Thermal secant: max coefficient = "
            << gMax(secantCoeff.field()) << endl;

        E1Eqn += fvm::Sp(secantCoeff, TCell) - secantCoeff*TCell();
    }

    E1Eqn.relax();

    E1Eqn.solve();

    Info<< "T"
        << ": min = " << gMin(TCell.primitiveField())
        << ", mean = " << gAverage(TCell.primitiveField())
        << ", max = " << gMax(TCell.primitiveField()) << endl;
}
