/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceReactionVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"
#include "fvPatchFieldMapper.H"

Foam::surfaceReactionVelocityFvPatchVectorField::
surfaceReactionVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF)
{
}


Foam::surfaceReactionVelocityFvPatchVectorField::
surfaceReactionVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict)
{
}


Foam::surfaceReactionVelocityFvPatchVectorField::
surfaceReactionVelocityFvPatchVectorField
(
    const surfaceReactionVelocityFvPatchVectorField& rhs,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(rhs, p, iF, mapper)
{
}


Foam::surfaceReactionVelocityFvPatchVectorField::
surfaceReactionVelocityFvPatchVectorField
(
    const surfaceReactionVelocityFvPatchVectorField& rhs,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(rhs, iF)
{
}


void Foam::surfaceReactionVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (db().foundObject<surfaceScalarField>("surfaceMassFlux"))
    {
        const phaseSystem& fluid
            = db().lookupObject<phaseSystem>(phaseSystem::propertiesName);
        const tmp<volScalarField> rho(fluid.phases()[0].rho());
        const scalarField& total
            = patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "surfaceMassFlux"
            );
        operator==(
            -patch().nf()*total
            /(rho().boundaryField()[patch().index()]*patch().magSf())
        );
    }

    fixedValueFvPatchVectorField::updateCoeffs();
}


namespace Foam
{
makePatchTypeField
(
    fvPatchVectorField,
    surfaceReactionVelocityFvPatchVectorField
);
}
