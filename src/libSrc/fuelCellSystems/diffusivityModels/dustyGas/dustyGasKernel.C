/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "dustyGasKernel.H"
#include "mathematicalConstants.H"
#include "physicoChemicalConstants.H"

void Foam::dustyGasDiffusion::coefficients
(
    const scalarField& X,
    const scalarField& W,
    const scalarField& volume,
    scalar T,
    scalar p,
    scalar epsTau,
    scalar diameter,
    scalarField& diffusivity,
    scalarSquareMatrix* resistance
)
{
    const label n = X.size();
    diffusivity.setSize(n);
    diffusivity = Zero;
    scalarField foreign(n, Zero), wall(n);
    if (resistance)
    {
        *resistance = scalarSquareMatrix(n, Zero);
    }
    const scalar R = constant::physicoChemical::R.value();
    const scalar molecularScale = epsTau*1e-7*pow(T, 1.75)/(p/101325);
    forAll(X, i)
    {
        wall[i] = 3
            /(epsTau*diameter
               *sqrt(8*R*T/(constant::mathematical::pi*W[i])));
        for (label j = i + 1; j < n; ++j)
        {
            const scalar v = cbrt(volume[i]) + cbrt(volume[j]);
            const scalar inverseD = sqr(v)
                /(molecularScale
                   *sqrt(1/(1000*W[i]) + 1/(1000*W[j])));
            diffusivity[i] += X[j]*inverseD;
            diffusivity[j] += X[i]*inverseD;
            foreign[i] += X[j];
            foreign[j] += X[i];
            if (resistance)
            {
                (*resistance)(i, j) = -X[i]*inverseD;
                (*resistance)(j, i) = -X[j]*inverseD;
            }
        }
    }
    forAll(X, i)
    {
        if (resistance)
        {
            (*resistance)(i, i) = wall[i] + diffusivity[i];
        }
        // Sum foreign fractions directly to retain the pure-species limit.
        diffusivity[i] = 1
            /(wall[i] + (foreign[i] > 0 ? diffusivity[i]/foreign[i] : 0));
    }
}


void Foam::dustyGasDiffusion::flux
(
    const scalarField& X,
    const scalarField& W,
    const scalarField& volume,
    const scalarField& gradX,
    scalar T,
    scalar p,
    scalar gradP,
    scalar epsTau,
    scalar diameter,
    scalarField& molar,
    scalarField& mass
)
{
    scalarSquareMatrix resistance;
    scalarField diffusivity;
    coefficients
    (
        X,
        W,
        volume,
        T,
        p,
        epsTau,
        diameter,
        diffusivity,
        &resistance
    );
    const scalar meanW = sum(X*W);
    molar.setSize(X.size());
    const scalar R = constant::physicoChemical::R.value();
    forAll(X, i)
    {
        molar[i] = -(p*gradX[i] + X[i]*gradP)/(R*T);
    }
    LUsolve(resistance, molar);
    const scalarField massFlux = W*molar;
    mass = massFlux - X*W/meanW*sum(massFlux);
}


// ************************************************************************* //
