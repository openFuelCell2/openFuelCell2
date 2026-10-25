/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceMassFluxPressureFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "surfaceFields.H"
#include "fvPatchFieldMapper.H"

Foam::surfaceMassFluxPressureFvPatchScalarField::
surfaceMassFluxPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedFluxPressureFvPatchScalarField(p, iF)
{
}


Foam::surfaceMassFluxPressureFvPatchScalarField::
surfaceMassFluxPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedFluxPressureFvPatchScalarField(p, iF, dict)
{
}


Foam::surfaceMassFluxPressureFvPatchScalarField::
surfaceMassFluxPressureFvPatchScalarField
(
    const surfaceMassFluxPressureFvPatchScalarField& rhs,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedFluxPressureFvPatchScalarField(rhs, p, iF, mapper)
{
}


Foam::surfaceMassFluxPressureFvPatchScalarField::
surfaceMassFluxPressureFvPatchScalarField
(
    const surfaceMassFluxPressureFvPatchScalarField& rhs,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedFluxPressureFvPatchScalarField(rhs, iF)
{
}


void Foam::surfaceMassFluxPressureFvPatchScalarField::updateSnGrad
(
    const scalarField&
)
{
    const scalarField& predicted
        = patch().lookupPatchField<surfaceScalarField, scalar>("phiHbyA");
    const scalarField& rate
        = patch().lookupPatchField<surfaceScalarField, scalar>
        (
            "surfacePhaseMassFlux"
        );
    const scalarField& coefficient
        = patch().lookupPatchField<surfaceScalarField, scalar>("rhorAUf");
    fixedFluxPressureFvPatchScalarField::updateSnGrad
    (
        (predicted + rate)/(coefficient*patch().magSf())
    );
}


namespace Foam
{
makePatchTypeField
(
    fvPatchScalarField,
    surfaceMassFluxPressureFvPatchScalarField
);
}
