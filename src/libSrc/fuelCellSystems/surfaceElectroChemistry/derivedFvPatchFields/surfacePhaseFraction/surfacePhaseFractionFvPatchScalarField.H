/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfacePhaseFractionFvPatchScalarField

Description
    Allocate boundary phase fractions from prescribed absolute volume fluxes.
    Coefficients are supplied by the owning surface/membrane model.
    Boundary evaluation never advances the coupled models.

SourceFiles
    surfacePhaseFractionFvPatchScalarField.C
\*---------------------------------------------------------------------------*/

#ifndef surfacePhaseFractionFvPatchScalarField_H
#define surfacePhaseFractionFvPatchScalarField_H

#include "fixedValueFvPatchFields.H"

namespace Foam
{
class surfacePhaseFractionFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
public:
    TypeName("surfacePhaseFraction");

        //- Construct on a patch.
        surfacePhaseFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Read initial or restart values.
        surfacePhaseFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Map a patch field.
        surfacePhaseFractionFvPatchScalarField
        (
            const surfacePhaseFractionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy with a new internal field.
        surfacePhaseFractionFvPatchScalarField
        (
            const surfacePhaseFractionFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Clone with a new internal field.
        virtual tmp<fvPatchField<scalar>>
        clone(const DimensionedField<scalar, volMesh>& iF) const
        {
            return tmp<fvPatchField<scalar>>
            (
                new surfacePhaseFractionFvPatchScalarField(*this, iF)
            );
        }

        //- Apply current model coefficients.
        virtual void updateCoeffs();

        //- Prescribed phase volume flux [m3/s], independent of allocated fraction.
        tmp<scalarField> volumeFlux() const;
        using fixedValueFvPatchScalarField::operator=;
};
}

#endif
