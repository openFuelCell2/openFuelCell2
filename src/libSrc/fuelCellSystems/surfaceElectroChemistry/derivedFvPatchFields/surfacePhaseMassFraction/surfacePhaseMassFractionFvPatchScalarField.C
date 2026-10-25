/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfacePhaseMassFractionFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"
#include "fvPatchFieldMapper.H"

Foam::surfacePhaseMassFractionFvPatchScalarField::
surfacePhaseMassFractionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF, Zero)
{
}


Foam::surfacePhaseMassFractionFvPatchScalarField::
surfacePhaseMassFractionFvPatchScalarField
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


Foam::surfacePhaseMassFractionFvPatchScalarField::
surfacePhaseMassFractionFvPatchScalarField
(
    const surfacePhaseMassFractionFvPatchScalarField& rhs,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(rhs, p, iF, mapper)
{
}


Foam::surfacePhaseMassFractionFvPatchScalarField::
surfacePhaseMassFractionFvPatchScalarField
(
    const surfacePhaseMassFractionFvPatchScalarField& rhs,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(rhs, iF)
{
}


void Foam::surfacePhaseMassFractionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if
    (
        db().foundObject<surfaceScalarField>
    (
        IOobject::groupName("surfacePhaseMassFlux", internalField().group())
    )
    )
    {
        const label patchi = patch().index();
        const phaseModel& phase = db().lookupObject<phaseModel>
        (
            IOobject::groupName("alpha", internalField().group())
        );
        const tmp<volScalarField> rho(phase.rho());
        const scalarField gamma
        (
            phase.boundaryField()[patchi]*rho().boundaryField()[patchi]
            *patch().lookupPatchField<volScalarField, scalar>
            (
                "diffSp." + internalField().member()
            )
        );
        const scalarField& total
            = patch().lookupPatchField<surfaceScalarField, scalar>
            (
                IOobject::groupName
                (
                    "surfacePhaseMassFlux",
                    internalField().group()
                )
            );
        scalarField flux
        (
            patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "surfaceSpeciesMassFlux." + internalField().name()
            )
        );

        // YiEqn adds div(correction) on its left-hand side.
        const word correction("dgmCorrection." + internalField().name());
        if (db().foundObject<surfaceScalarField>(correction))
        {
            flux += patch().lookupPatchField<surfaceScalarField, scalar>
            (
                correction
            );
        }
        // Robin form: gamma*dY/dn = production - total*Y + correction/A.
        // Keeping Y implicit avoids a lagged Faraday boundary flux.
        const scalarField conductance(patch().magSf()*gamma);
        refValue() = Zero;
        refGrad() = flux/conductance;
        valueFraction() = total/(total + conductance*patch().deltaCoeffs());
    }

    mixedFvPatchScalarField::updateCoeffs();
}


namespace Foam
{
makePatchTypeField
(
    fvPatchScalarField,
    surfacePhaseMassFractionFvPatchScalarField
);
}
