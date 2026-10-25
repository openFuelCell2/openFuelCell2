/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "surfacePhaseFractionFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "phaseSystem.H"
#include "fvPatchFieldMapper.H"

Foam::surfacePhaseFractionFvPatchScalarField::
surfacePhaseFractionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF)
{
}


Foam::surfacePhaseFractionFvPatchScalarField::
surfacePhaseFractionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict)
{
}


Foam::surfacePhaseFractionFvPatchScalarField::
surfacePhaseFractionFvPatchScalarField
(
    const surfacePhaseFractionFvPatchScalarField& rhs,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(rhs, p, iF, mapper)
{
}


Foam::surfacePhaseFractionFvPatchScalarField::
surfacePhaseFractionFvPatchScalarField
(
    const surfacePhaseFractionFvPatchScalarField& rhs,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(rhs, iF)
{
}


void Foam::surfacePhaseFractionFvPatchScalarField::updateCoeffs()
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
        const phaseSystem& fluid
            = db().lookupObject<phaseSystem>(phaseSystem::propertiesName);
        scalarField own(patch().size(), Zero), total(patch().size(), Zero);
        for (const phaseModel& phase : fluid.phases())
        {
            const tmp<volScalarField> rho(phase.rho());
            const scalarField volume
            (
                mag
                (
                    patch().lookupPatchField<surfaceScalarField, scalar>
                    (
                        IOobject::groupName("surfacePhaseMassFlux", phase.name())
                    )
                )
                /rho().boundaryField()[patch().index()]
            );
            total += volume;
            if (phase.name() == internalField().group())
            {
                own = volume;
            }
        }
        scalarField fraction(patchInternalField());
        forAll(fraction, facei)
        {
            if (total[facei] > 0)
            {
                fraction[facei] = own[facei]/total[facei];
            }
        }
        operator==(fraction);
    }

    fixedValueFvPatchScalarField::updateCoeffs();
}


Foam::tmp<Foam::scalarField>
Foam::surfacePhaseFractionFvPatchScalarField::volumeFlux() const
{
    const phaseModel& phase = db().lookupObject<phaseModel>
    (
        IOobject::groupName("alpha", internalField().group())
    );
    const word name
    (
        IOobject::groupName("surfacePhaseMassFlux", internalField().group())
    );
    if (!db().foundObject<surfaceScalarField>(name))
    {
        return phase.phi()().boundaryField()[patch().index()]*(*this);
    }
    const tmp<volScalarField> rho(phase.rho());
    return -patch().lookupPatchField<surfaceScalarField, scalar>(name)
        /rho().boundaryField()[patch().index()];
}


namespace Foam
{
makePatchTypeField(fvPatchScalarField, surfacePhaseFractionFvPatchScalarField);
}
