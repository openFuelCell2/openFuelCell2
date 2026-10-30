/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "lithiumIonBattery.H"
#include "fvCFD.H"

Foam::lithiumIonBattery::lithiumIonBattery
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    ion_
    (
        refCast<regionTypes::electrolyte>
        (
            mesh.time().lookupObjectRef<regionType>
            (
                dict.get<word>("electrolyte")
            )
        )
    ),
    negative_
    (
        dict.subDict("negative"),
        refCast<regionTypes::electric>
        (
            mesh.time().lookupObjectRef<regionType>
            (
                dict.subDict("negative").get<word>("electron")
            )
        ),
        ion_
    ),
    positive_
    (
        dict.subDict("positive"),
        refCast<regionTypes::electric>
        (
            mesh.time().lookupObjectRef<regionType>
            (
                dict.subDict("positive").get<word>("electron")
            )
        ),
        ion_
    ),
    tolerance_(mesh.solutionDict().get<scalar>("batteryTolerance"))
{
    if (tolerance_ <= 0)
    {
        FatalIOErrorInFunction(mesh.solutionDict())
            << "batteryTolerance must be positive" << exit(FatalIOError);
    }
}


void Foam::lithiumIonBattery::correct()
{
    ion_.j() = dimensionedScalar(ion_.j().dimensions(), 0);
    ion_.jPrime() = dimensionedScalar(ion_.jPrime().dimensions(), 0);
    ion_.jSource() = dimensionedScalar(ion_.jSource().dimensions(), 0);
    negative_.correct();
    positive_.correct();
}


void Foam::lithiumIonBattery::solve(const label nCouplingIter)
{
    scalar error = GREAT;
    scalar balance = GREAT;
    label iteration = 0;
    for (; iteration < nCouplingIter; ++iteration)
    {
        const scalarField oldNegative(negative_.jF().primitiveField());
        const scalarField oldPositive(positive_.jF().primitiveField());
        correct();
        negative_.solvePotential();
        positive_.solvePotential();
        correct();
        ion_.solvePotential();
        correct();
        ion_.solve();
        negative_.solveParticles();
        positive_.solveParticles();
        correct();

        error = max
        (
            gMax(mag(negative_.jF().primitiveField() - oldNegative))
                /negative_.jRef(),
            gMax(mag(positive_.jF().primitiveField() - oldPositive))
                /positive_.jRef()
        );
        error = max(error, ion_.transportError());
        if (error < tolerance_)
        {
            balance = chargeError();
            if (balance < tolerance_)
            {
                break;
            }
        }
    }
    if (error >= tolerance_)
    {
        FatalErrorInFunction
            << "Battery coupling did not converge: error = " << error
            << ". Increase nCouplingIter or reduce the physical time step."
            << exit(FatalError);
    }

    const scalar in = negative_.terminalCurrent();
    const scalar ip = positive_.terminalCurrent();
    const scalar jn = negative_.reactionCurrent();
    const scalar jp = positive_.reactionCurrent();
    if (balance >= tolerance_)
    {
        FatalErrorInFunction
            << "Battery charge balance did not converge: " << balance
            << ". Require equal and opposite collector currents."
            << exit(FatalError);
    }
    const scalar lithiumNegative = negative_.lithium();
    const scalar lithiumPositive = positive_.lithium();
    const scalar lithiumElectrolyte = gSum
    (
        ion_.epsilon().primitiveField()*ion_.ce().primitiveField()*ion_.V()
    );
    Info<< "Battery: voltage "
        << positive_.terminalPotential() - negative_.terminalPotential()
        << " Inegative " << in << " Ipositive " << ip << " Jnegative " << jn
        << " Jpositive " << jp << " lithium "
        << lithiumNegative + lithiumPositive + lithiumElectrolyte
        << " lithiumNegative " << lithiumNegative << " lithiumPositive "
        << lithiumPositive << " lithiumElectrolyte " << lithiumElectrolyte
        << " balance " << balance << " error " << error << " iterations "
        << iteration + 1 << endl;
}


Foam::scalar Foam::lithiumIonBattery::chargeError()
{
    ion_.correctFluxes();
    const scalar in = negative_.terminalCurrent();
    const scalar ip = positive_.terminalCurrent();
    const scalar scale = negative_.currentScale() + positive_.currentScale();
    const scalar terminalError = max
    (
        max
        (
            mag(in + negative_.reactionCurrent()),
            mag(ip + positive_.reactionCurrent())
        ),
        mag(in + ip)
    )
        /scale;
    return max(terminalError, ion_.chargeError(scale));
}


// ************************************************************************* //
