/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Calculates and outputs the mean and maximum Courant Numbers for the fluid
    regions

\*---------------------------------------------------------------------------*/

#ifndef regionCourantNo_H
#define regionCourantNo_H

#include "fvMesh.H"

namespace Foam
{
scalar regionCourantNo
(
    const fvMesh& mesh,
    const Time& runTime,
    const surfaceScalarField& phi
);
}

#endif

// ************************************************************************* //
