/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    Test-ionTransport

Description
    Exercise production Nernst-Planck equations against ionic migration,
    liquid-junction potential, diffusion modes and sealed multi-ion conservation.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "electrolyte.H"
#include "constants.H"

using namespace Foam;

int main(int argc, char* argv[])
{
#include "setRootCaseLists.H"
#include "createTime.H"
#include "createMesh.H"

    Info().precision(16);
    IOdictionary test
    (
        IOobject
        (
            "ionTest",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );
    const word mode(test.get<word>("mode"));
    const scalar length = test.get<scalar>("length");
    const scalar F = constant::physicoChemical::F.value();
    const scalar R = constant::physicoChemical::R.value();
    autoPtr<regionType> model
    (
        regionType::New(mesh, "salt", "nernstPlanckElectrolyte")
    );
    auto& ion = refCast<regionTypes::electrolyte>(model());
    const wordList names(ion.dict().subDict("ions").toc());
    scalarField initial(names.size());
    forAll(names, i)
    {
        initial[i] = fvc::domainIntegrate
        (
            ion.epsilon()
                         *ion.lookupObject<volScalarField>("c." + names[i])
        )
                         .value();
    }
    if (mode == "migration" || mode == "junction")
    {
        for (label k = 0; k < 100; ++k)
        {
            ion.solvePotential();
        }
        ion.correctFluxes();
        const volVectorField current(fvc::reconstruct(ion.currentPhi()));
        const scalar plus
            = ion.dict().subDict("ions").subDict("Li").get<scalar>("D");
        const scalar minus
            = ion.dict().subDict("ions").subDict("A").get<scalar>("D");
        if (mode == "migration")
        {
            const scalar gradient = 0.001/length;
            const scalar exact
                = -sqr(F)/(R*298.15)*(plus + minus)*gradient;
            const scalar error
                = gMax(mag(current.primitiveField() - vector(exact, 0, 0)))
                /mag(exact);
            for (const word& name : names)
            {
                const dictionary& props
                    = ion.dict().subDict("ions").subDict(name);
                const scalar flux = -props.get<scalar>("z")
                    *props.get<scalar>("D")*F/(R*298.15)*gradient;
                const volVectorField molar
                (
                    fvc::reconstruct
                    (
                        ion.lookupObject<surfaceScalarField>("nPhi." + name)
                    )
                );
                if
                (
                    gMax(mag(molar.primitiveField() - vector(flux, 0, 0)))
                        /mag(flux)
                    > 1e-9
                )
                {
                    FatalErrorInFunction << "Incorrect Einstein ion flux"
                        << exit(FatalError);
                }
            }
            if (error > 1e-9)
            {
                FatalErrorInFunction << "Incorrect charge-weighted ion current"
                    << exit(FatalError);
            }
            Info<< "IonResult migrationError " << error << endl;
        }
        else
        {
            const volScalarField& phi = ion.phi();
            scalar error = 0;
            scalar reactionError = 0;
            forAll(phi, celli)
            {
                const scalar concentration = 1 + ion.C()[celli].x()/length;
                const scalar exact = (minus - plus)/(minus + plus)*R
                    *298.15/F*Foam::log(concentration);
                error = max(error, mag(phi[celli] - exact));
                // Zero-current junction in the lithium electrode reference.
                const scalar reactionExact = 2*minus/(minus + plus)*R
                    *298.15/F*Foam::log(concentration);
                reactionError = max
                (
                    reactionError,
                    mag(ion.reactionPotential(celli) - reactionExact)
                );
            }
            const scalar reference = F*plus/length;
            const scalar leakage
                = gMax(mag(current.primitiveField()))/reference;
            Info<< "IonResult junctionError "
                << returnReduce(error, maxOp<scalar>()) << " leakage "
                << leakage << " reactionReferenceError "
                << returnReduce(reactionError, maxOp<scalar>()) << endl;
        }
    }
    else
    {
        while (runTime.run())
        {
            ++runTime;
            scalar residual = GREAT;
            for (label k = 0; k < 100; ++k)
            {
                ion.solvePotential();
                ion.solve();
                ion.correctFluxes();
                residual = max(ion.transportError(), ion.chargeError(F*1e-9));
                if (residual < 1e-9)
                {
                    break;
                }
            }
            if (residual >= 1e-9)
            {
                FatalErrorInFunction << "Ion transport did not converge"
                    << exit(FatalError);
            }
            runTime.write();
        }
        scalar drift = 0;
        volScalarField charge
        (
            IOobject
            (
                "charge",
                runTime.timeName(),
                ion,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            ion,
            dimensionedScalar(dimMoles/dimVolume, 0)
        );
        forAll(names, i)
        {
            const volScalarField& c
                = ion.lookupObject<volScalarField>("c." + names[i]);
            const scalar amount
                = fvc::domainIntegrate(ion.epsilon()*c).value();
            drift = max(drift, mag(amount - initial[i])/initial[i]);
            charge
                += ion.dict().subDict("ions").subDict(names[i]).get<scalar>("z")
                *c;
        }
        const scalar neutrality = gMax(mag(charge.primitiveField()));
        if (drift > 1e-9 || neutrality > 1e-12)
        {
            FatalErrorInFunction
                << "Individual ion inventory or electroneutrality failed"
                << exit(FatalError);
        }
        scalar error = 0;
        if (mode == "diffusion")
        {
            const scalar pi = constant::mathematical::pi;
            const scalar rate = 1e-9*sqr(pi/length);
            const scalar decay = Foam::pow
            (
                1 + rate*runTime.deltaTValue(),
                -runTime.value()/runTime.deltaTValue()
            );
            forAll(ion.ce(), celli)
            {
                const scalar exact = 1
                    + 0.1*Foam::cos(pi*ion.C()[celli].x()/length)*decay;
                error = max(error, mag(ion.ce()[celli] - exact));
            }
            if (error > 1e-4)
            {
                FatalErrorInFunction << "Incorrect neutral diffusion mode"
                    << exit(FatalError);
            }
        }
        Info<< "IonResult inventoryDrift " << drift << " neutrality "
            << neutrality << " diffusionError " << error << endl;
    }
    Info<< "End" << endl;
    return 0;
}
