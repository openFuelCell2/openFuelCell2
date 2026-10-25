/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "membraneWaterTransfer.H"
#include "phaseModel.H"
#include "rhoReactionThermo.H"

Foam::membraneWaterTransfer::membraneWaterTransfer
(
    const dictionary& dict,
    const objectRegistry& db
)
:
    gasRate_(dimensionedScalar("gasRate", dimVelocity, dict).value()),
    liquidRate_(dimensionedScalar("liquidRate", dimVelocity, dict).value()),
    liquidEquilibrium_(dict.get<scalar>("liquidLambda")),
    saturation_(saturationModel::New(dict.subDict("saturation"), db))
{
    if (gasRate_ < 0 || liquidRate_ < 0 || liquidEquilibrium_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "Invalid membrane exchange coefficients" << exit(FatalIOError);
    }
}


void Foam::membraneWaterTransfer::coefficients
(
    const phaseModel& gas,
    const phaseModel* liquid,
    label patchi,
    const scalarField& temperature,
    scalarField& gasCoefficient,
    scalarField& liquidCoefficient,
    scalarField& gasEquilibrium
) const
{
    const basicSpecieMixture& composition
        = refCast<const rhoReactionThermo>(gas.thermo()).composition();
    scalarField sumYbyW(temperature.size(), Zero);
    forAll(gas.Y(), speciesi)
    {
        sumYbyW += gas.Y()[speciesi].boundaryField()[patchi]
            /composition.W(speciesi);
    }
    const label water = composition.species()["H2O"];
    const scalarField moleFraction
    (
        gas.Y()[water].boundaryField()[patchi]
        /(composition.W(water)*sumYbyW)
    );
    volScalarField sampleTemperature(gas.thermo().T());
    sampleTemperature.boundaryFieldRef()[patchi] == temperature;
    const tmp<volScalarField> saturation(saturation_->pSat(sampleTemperature));
    const scalarField activity
    (
        min
        (
            scalar(1),
            max
            (
                scalar(0),
                moleFraction*gas.thermo().p().boundaryField()[patchi]
                    /saturation().boundaryField()[patchi]
            )
        )
    );
    scalarField wet(temperature.size(), Zero);
    if (liquid)
    {
        wet = liquid->boundaryField()[patchi].patchInternalField();
    }
    gasCoefficient = gasRate_*(scalar(1) - wet);
    liquidCoefficient = liquidRate_*wet;
    gasEquilibrium = 0.043 + 17.81*activity - 39.85*sqr(activity)
        + 36*pow3(activity);
}
