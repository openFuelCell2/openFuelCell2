/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Main/sub-mesh interface sampling and independent surface-control lookup.

SourceFiles
    surfaceReactionTools.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceReactionTools_H
#define surfaceReactionTools_H

#include "surfaceFields.H"
#include "dictionary.H"

namespace Foam
{
class regionType;
class mappedPatchBase;
class phaseModel;

namespace surfaceReaction
{
//- Native molar-concentration orders; species entries use cRef [mol/m3], ksi.
scalarField concentrationFactor
(
    const phaseModel&,
    label patchi,
    const dictionary& electrode
);

//- Sample main-mesh face temperature on a sub-mesh boundary.
scalarField interfaceTemperature
(
    const surfaceScalarField&,
    const regionType&,
    label patchi
);

//- Read named surface control, excluding electric-region configurations.
dictionary surfaceControl(const fvMesh&, const word& cell);

//- Reject unsupported non-conformal or incorrectly translated interfaces.
void checkConformal
(
    const fvPatch& source,
    const mappedPatchBase&,
    const dictionary&
);
}
}

#endif
