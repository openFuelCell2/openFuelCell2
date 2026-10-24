/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Namespace
    Foam::dustyGasDiffusion

Description
    Molecular/Knudsen coefficients and mass-average dusty-gas fluxes.
    Uses OpenFOAM fields and matrix solvers without persistent state.

Usage
    Molecular weights [kg/mol], temperature [K], absolute pressure [Pa],
    pore diameter [m] and normal gradients [1/m, Pa/m]. Flux outputs are
    molar [mol/(m2 s)] and mass-average diffusive mass [kg/(m2 s)].
    Callers supply nonempty, size-matched arrays, normalized nonnegative X,
    positive temperature/pressure and positive molecular/pore constants.
    Configuration checks belong to the models, not to this numerical kernel.

SourceFiles
    dustyGasKernel.C
\*---------------------------------------------------------------------------*/

#ifndef dustyGasKernel_H
#define dustyGasKernel_H

#include "scalarField.H"
#include "scalarMatrices.H"

namespace Foam
{
namespace dustyGasDiffusion
{

//- Evaluate scalar coefficients [m2/s] and, optionally, the DGM matrix [s/m2].
void coefficients
(
    const scalarField& X,
    const scalarField& W,
    const scalarField& volume,
    scalar T,
    scalar p,
    scalar epsTau,
    scalar diameter,
    scalarField& diffusivity,
    scalarSquareMatrix* resistance = nullptr
);

//- Solve the coupled normal flux and remove bulk mixture mass transport.
void flux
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
);

} // End namespace dustyGasDiffusion
} // End namespace Foam

#endif

// ************************************************************************* //
