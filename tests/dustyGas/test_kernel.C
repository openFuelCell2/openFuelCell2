/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Derived from openFuelCell.
    Based on OpenFOAM.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    test_kernel

Description
    OpenFOAM regression checks for Wilke/Bosanquet coefficients and DGM
    fluxes, including analytic limits, conservation and repeat-call consistency.
\*---------------------------------------------------------------------------*/

#include "dustyGasKernel.H"
#include "physicoChemicalConstants.H"
#include "mathematicalConstants.H"
#include "error.H"
#include "IOstreams.H"

using namespace Foam;
using namespace Foam::dustyGasDiffusion;

//- Check one coefficient through the shared all-species implementation.
static scalar wilkeDiffusivity
(
    const scalarField& X,
    const scalarField& W,
    const scalarField& volume,
    label i,
    scalar T,
    scalar p,
    scalar epsTau,
    scalar diameter
)
{
    scalarField D;
    coefficients(X, W, volume, T, p, epsTau, diameter, D);
    return D[i];
}


//- Assert agreement with a combined absolute/relative tolerance.
static void close
(
    scalar a,
    scalar b,
    scalar tolerance = 1e-10
)
{
    if (!(mag(a - b) < tolerance*max(scalar(1), max(mag(a), mag(b)))))
    {
        FatalErrorInFunction << "Mismatch: " << a << " != " << b
                             << exit(FatalError);
    }
}


int main()
{
    // Temperature [K], pressure [Pa], epsilon/tau, pore diameter [m] and R.
    const scalar T = 973, p = 101325, e = 0.4, d = 1e-6;
    const scalar R = constant::physicoChemical::R.value();
    // Stationary-solid molar flux and mass-average diffusive mass flux.
    scalarField N, j;
    // Equal-mass binary mixture has an analytic Bosanquet limit.
    const scalarField x(List<scalar> { 0.3, 0.7 }),
        W(List<scalar> { 0.028, 0.028 }), v(List<scalar> { 18, 18 }),
        g(List<scalar> { 2, -2 });
    dustyGasDiffusion::flux(x, W, v, g, T, p, 0, e, d, N, j);
    // Effective molecular and Knudsen diffusivities [m2/s].
    const scalar D = e*1e-7*Foam::pow(T, 1.75)*Foam::sqrt(2/28.0)
        /Foam::pow(2*Foam::cbrt(18.0), 2);
    const scalar DK = e*d/3
        *Foam::sqrt(8*R*T/(constant::mathematical::pi*W[0]));
    const scalar analytic = -p/(R*T)*2/(1/D + 1/DK);
    close(wilkeDiffusivity(x, W, v, 0, T, p, e, d), 1/(1/D + 1/DK));
    close
    (
        wilkeDiffusivity
        (
            scalarField(List<scalar> { 1, 0 }),
            W,
            v,
            0,
            T,
            p,
            e,
            d
        ),
        DK
    );
    close(N[0], analytic);
    close(N[1], -analytic);
    close(j[0], W[0]*analytic);
    close(j[0] + j[1], 0);
    dustyGasDiffusion::flux
    (
        x,
        W,
        v,
        scalarField(List<scalar> { 0, 0 }),
        T,
        p,
        0,
        e,
        d,
        N,
        j
    );
    close(j[0], 0);
    close(j[1], 0);
    dustyGasDiffusion::flux
    (
        x,
        W,
        v,
        scalarField(List<scalar> { 0, 0 }),
        T,
        p,
        100,
        e,
        d,
        N,
        j
    );
    close(j[0], 0);
    close(j[1], 0);

    // Ternary, unequal molecular weights, finite pressure gradient.
    const scalarField xx(List<scalar> { 0.4, 0.35, 0.25 });
    const scalarField ww(List<scalar> { 0.002016, 0.018015, 0.028014 });
    const scalarField vv(List<scalar> { 7.07, 12.7, 17.9 }),
        gg(List<scalar> { 2, -3, 1 });
    forAll(xx, i)
    {
        scalar resistance = 0;
        forAll(xx, k)
        {
            if (i != k)
            {
                const scalar dij = 1e-7*Foam::pow(T, 1.75)
                    *Foam::sqrt(1/(1000*ww[i]) + 1/(1000*ww[k]))
                    /Foam::pow(Foam::cbrt(vv[i]) + Foam::cbrt(vv[k]), 2);
                resistance += xx[k]/dij;
            }
        }
        const scalar dk = d/3
            *Foam::sqrt(8*R*T/(constant::mathematical::pi*ww[i]));
        close
        (
            wilkeDiffusivity(xx, ww, vv, i, T, p, e, d),
            e/(resistance/(1 - xx[i]) + 1/dk)
        );
    }
    dustyGasDiffusion::flux(xx, ww, vv, gg, T, p, 300, e, d, N, j);
    close(sum(j), 0);
    forAll(xx, i)
    {
        const scalar dk = e*d/3
            *Foam::sqrt(8*R*T/(constant::mathematical::pi*ww[i]));
        scalar lhs = N[i]/dk;
        forAll(xx, k)
        {
            if (i != k)
            {
                const scalar dij = e*1e-7*Foam::pow(T, 1.75)
                    *Foam::sqrt(1/(1000*ww[i]) + 1/(1000*ww[k]))
                    /Foam::pow(Foam::cbrt(vv[i]) + Foam::cbrt(vv[k]), 2);
                lhs += (xx[k]*N[i] - xx[i]*N[k])/dij;
            }
        }
        close(lhs, -(p*gg[i] + xx[i]*300)/(R*T));
    }
    scalarField NN, jj;
    dustyGasDiffusion::flux
    (
        scalarField(List<scalar> { xx[2], xx[0], xx[1] }),
        scalarField(List<scalar> { ww[2], ww[0], ww[1] }),
        scalarField(List<scalar> { vv[2], vv[0], vv[1] }),
        scalarField(List<scalar> { gg[2], gg[0], gg[1] }),
        T,
        p,
        300,
        e,
        d,
        NN,
        jj
    );
    forAll(xx, i)
    {
        close(NN[i], N[(i + 2) % 3]);
        close(jj[i], j[(i + 2) % 3]);
    }
    // A common Darcy velocity changes total molar transport, not diffusion
    // relative to the mass-average velocity.
    const scalar meanW = sum(xx*ww);
    scalar total = 0;
    forAll(xx, i)
    {
        NN[i] = N[i] + xx[i]*7;
        total += ww[i]*NN[i];
    }
    forAll(xx, i)
    {
        close(ww[i]*NN[i] - xx[i]*ww[i]/meanW*total, j[i]);
    }
    // Pure-species and trace-species limits remain finite.
    dustyGasDiffusion::flux
    (
        scalarField(List<scalar> { 1, 0 }),
        W,
        v,
        scalarField(List<scalar> { 0, 0 }),
        T,
        p,
        100,
        e,
        d,
        N,
        j
    );
    close(j[0], 0);
    close(j[1], 0);

    // Repeated evaluation preserves the binary coefficient limit.
    scalarField Dmix;
    coefficients(x, W, v, T, p, e, d, Dmix);
    close(Dmix[0], 1/(1/D + 1/DK));
    Info
        << "Wilke and DGM kernels: analytic binary, ternary residual, conservation, "
           "permutation, pressure, trace and repeat-call checks passed\n";
}
