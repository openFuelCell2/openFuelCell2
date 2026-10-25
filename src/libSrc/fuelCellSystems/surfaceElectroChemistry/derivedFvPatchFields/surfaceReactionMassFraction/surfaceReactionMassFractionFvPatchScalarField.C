/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfaceReactionMassFractionFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"
#include "fvPatchFieldMapper.H"

Foam::surfaceReactionMassFractionFvPatchScalarField::
surfaceReactionMassFractionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF, Zero)
{
}


Foam::surfaceReactionMassFractionFvPatchScalarField::
surfaceReactionMassFractionFvPatchScalarField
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


Foam::surfaceReactionMassFractionFvPatchScalarField::
surfaceReactionMassFractionFvPatchScalarField
(
    const surfaceReactionMassFractionFvPatchScalarField& rhs,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(rhs, p, iF, mapper)
{
}


Foam::surfaceReactionMassFractionFvPatchScalarField::
surfaceReactionMassFractionFvPatchScalarField
(
    const surfaceReactionMassFractionFvPatchScalarField& rhs,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(rhs, iF)
{
}


void Foam::surfaceReactionMassFractionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    if (db().foundObject<surfaceScalarField>("surfaceMassFlux"))
    {
        const label patchi = patch().index();
        const phaseSystem& fluid
            = db().lookupObject<phaseSystem>(phaseSystem::propertiesName);
        const phaseModel& phase = fluid.phases()[0];
        const tmp<volScalarField> rho(phase.rho());
        const scalarField gamma
        (
            rho().boundaryField()[patchi]
            *patch().lookupPatchField<volScalarField, scalar>
            (
                "diffSp." + internalField().name()
            )
        );
        const scalarField& total
            = patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "surfaceMassFlux"
            );
        scalarField flux
        (
            patch().lookupPatchField<surfaceScalarField, scalar>
            (
                "surfaceMassFlux." + internalField().name()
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
    surfaceReactionMassFractionFvPatchScalarField
);
}
