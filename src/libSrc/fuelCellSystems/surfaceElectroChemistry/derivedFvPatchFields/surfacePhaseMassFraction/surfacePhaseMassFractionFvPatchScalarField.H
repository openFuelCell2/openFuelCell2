/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfacePhaseMassFractionFvPatchScalarField

Description
    Apply Faraday mass flux including mass-average advection and DGM flux.
    Surface reaction flux fields are supplied by surfaceElectroChemicalModel.
    No electrochemical state is advanced by boundary evaluation.

Usage
    Use type surfacePhaseMassFraction on a configured reaction patch.
    Apply to the selected gas phase; phase fractions enter the diffusivity.
    Provide an initial value; mixed coefficients are calculated by the model.

SourceFiles
    surfacePhaseMassFractionFvPatchScalarField.C
\*---------------------------------------------------------------------------*/

#ifndef surfacePhaseMassFractionFvPatchScalarField_H
#define surfacePhaseMassFractionFvPatchScalarField_H

#include "mixedFvPatchFields.H"

namespace Foam
{
class surfacePhaseMassFractionFvPatchScalarField
:
    public mixedFvPatchScalarField
{
public:
    //- Runtime boundary-condition name.
    TypeName("surfacePhaseMassFraction");

        //- Construct on a patch.
        surfacePhaseMassFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from dictionary without evaluating reaction state.
        surfacePhaseMassFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Map onto another patch.
        surfacePhaseMassFractionFvPatchScalarField
        (
            const surfacePhaseMassFractionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy with a new internal field.
        surfacePhaseMassFractionFvPatchScalarField
        (
            const surfacePhaseMassFractionFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Clone with a new internal field.
        virtual tmp<fvPatchField<scalar>>
        clone(const DimensionedField<scalar, volMesh>& iF) const
        {
            return tmp<fvPatchField<scalar>>
            (
                new surfacePhaseMassFractionFvPatchScalarField(*this, iF)
            );
        }

        //- Apply the prescribed flux using current transport coefficients.
        virtual void updateCoeffs();
        using mixedFvPatchScalarField::operator=;
};
}

#endif
