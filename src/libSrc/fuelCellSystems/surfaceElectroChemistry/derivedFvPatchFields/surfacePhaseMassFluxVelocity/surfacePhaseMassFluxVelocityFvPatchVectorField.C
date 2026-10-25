/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfacePhaseMassFluxVelocityFvPatchVectorField.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"
#include "fvPatchFieldMapper.H"

Foam::surfacePhaseMassFluxVelocityFvPatchVectorField::
surfacePhaseMassFluxVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF)
{
}


Foam::surfacePhaseMassFluxVelocityFvPatchVectorField::
surfacePhaseMassFluxVelocityFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict)
{
}


Foam::surfacePhaseMassFluxVelocityFvPatchVectorField::
surfacePhaseMassFluxVelocityFvPatchVectorField
(
    const surfacePhaseMassFluxVelocityFvPatchVectorField& rhs,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(rhs, p, iF, mapper)
{
}


Foam::surfacePhaseMassFluxVelocityFvPatchVectorField::
surfacePhaseMassFluxVelocityFvPatchVectorField
(
    const surfacePhaseMassFluxVelocityFvPatchVectorField& rhs,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(rhs, iF)
{
}


void Foam::surfacePhaseMassFluxVelocityFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const word rateName
    (
        IOobject::groupName("surfacePhaseMassFlux", internalField().group())
    );
    if (db().foundObject<surfaceScalarField>(rateName))
    {
        const phaseModel& phase = db().lookupObject<phaseModel>
        (
            IOobject::groupName("alpha", internalField().group())
        );
        const tmp<volScalarField> rho(phase.rho());
        const scalarField& rate
            = patch().lookupPatchField<surfaceScalarField, scalar>(rateName);
        const scalarField& alpha = phase.boundaryField()[patch().index()];
        const scalarField& density = rho().boundaryField()[patch().index()];
        scalarField speed(patch().size(), Zero);
        forAll(speed, facei)
        {
            if (rate[facei] != 0)
            {
                speed[facei] = -rate[facei]
                    /(alpha[facei]*density[facei]*patch().magSf()[facei]);
            }
        }
        operator==(patch().nf() * speed);
    }

    fixedValueFvPatchVectorField::updateCoeffs();
}


namespace Foam
{
makePatchTypeField
(
    fvPatchVectorField,
    surfacePhaseMassFluxVelocityFvPatchVectorField
);
}
