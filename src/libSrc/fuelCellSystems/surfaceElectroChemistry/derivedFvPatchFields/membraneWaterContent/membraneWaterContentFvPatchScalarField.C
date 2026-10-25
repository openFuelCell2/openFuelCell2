/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "membraneWaterContentFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"
#include "fvPatchFieldMapper.H"

Foam::membraneWaterContentFvPatchScalarField::
membraneWaterContentFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF, Zero)
{
}


Foam::membraneWaterContentFvPatchScalarField::
membraneWaterContentFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF, dict, IOobject::LAZY_READ)
{
    if (!dict.found("refValue"))
    {
        refValue() = Zero;
        refGrad() = Zero;
        valueFraction() = Zero;
    }
    if (!readValueEntry(dict, IOobject::LAZY_READ))
    {
        fvPatchScalarField::operator=(patchInternalField());
    }
}


Foam::membraneWaterContentFvPatchScalarField::
membraneWaterContentFvPatchScalarField
(
    const membraneWaterContentFvPatchScalarField& rhs,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(rhs, p, iF, mapper)
{
}


Foam::membraneWaterContentFvPatchScalarField::
membraneWaterContentFvPatchScalarField
(
    const membraneWaterContentFvPatchScalarField& rhs,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(rhs, iF)
{
}


void Foam::membraneWaterContentFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (db().foundObject<surfaceScalarField>("membraneWaterExchange"))
    {
        const scalarField& transfer
            = patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "membraneWaterExchange"
            );
        const scalarField& source
            = patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "membraneWaterEquilibrium"
            );
        const scalarField& drag
            = patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "membraneWaterDrag"
            );
        const scalarField& diffusion
            = patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "membraneWaterDiffusion"
            );
        const scalarField coefficient(transfer - drag);
        refValue() = Zero;
        refGrad() = source/diffusion;
        valueFraction()
            = coefficient/(coefficient + diffusion*patch().deltaCoeffs());
    }

    mixedFvPatchScalarField::updateCoeffs();
}


namespace Foam
{
makePatchTypeField(fvPatchScalarField, membraneWaterContentFvPatchScalarField);
}
