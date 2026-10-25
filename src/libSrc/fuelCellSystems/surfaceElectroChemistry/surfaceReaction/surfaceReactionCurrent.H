/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Signed surface-current closure with symmetric Butler-Volmer electrodes.
    Current densities are A/m2, resistance is ohm m2 and voltages are V.

SourceFiles
    surfaceReactionCurrent.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceReactionCurrent_H
#define surfaceReactionCurrent_H

#include "scalar.H"
#include "label.H"
#include "scalarField.H"

namespace Foam
{
namespace surfaceReaction
{
//- Close one cell voltage against actual area-integrated face current.
scalar voltage
(
    bool galvanostatic,
    scalar target,
    const scalarField& area,
    const scalarField& equilibrium,
    const scalarField& resistance,
    const scalarField& j0a,
    const scalarField& j0c,
    const scalarField& ka,
    const scalarField& kc,
    scalar voltageTolerance,
    scalar currentTolerance,
    label maxIter,
    scalarField& j
);
//- Inverse symmetric Butler-Volmer law; k = 2 RT/(n F) [V].
scalar overpotential
(
    scalar j,
    scalar j0,
    scalar k
);

//- Solve deltaV = R*j + etaAnode(j) + etaCathode(j).
scalar current
(
    scalar deltaV,
    scalar resistance,
    scalar j0Anode,
    scalar j0Cathode,
    scalar kAnode,
    scalar kCathode,
    scalar tolerance,
    label maxIter
);
}
}

#endif
