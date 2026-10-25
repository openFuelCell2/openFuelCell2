/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfaceReactionMassFractionFvPatchScalarField

Description
    Apply Faraday mass flux including mass-average advection and DGM flux.
    Surface reaction flux fields are supplied by surfaceElectroChemicalModel.
    No electrochemical state is advanced by boundary evaluation.

Usage
    Use type surfaceReactionMassFraction on a configured reaction patch.
    Only single-phase gas regions are supported.
    Provide an initial value; mixed coefficients are calculated by the model.

SourceFiles
    surfaceReactionMassFractionFvPatchScalarField.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceReactionMassFractionFvPatchScalarField_H
#define surfaceReactionMassFractionFvPatchScalarField_H

#include "mixedFvPatchFields.H"

namespace Foam
{
class surfaceReactionMassFractionFvPatchScalarField
:
    public mixedFvPatchScalarField
{
public:
    //- Runtime boundary-condition name.
    TypeName("surfaceReactionMassFraction");

        //- Construct on a patch.
        surfaceReactionMassFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from dictionary without evaluating reaction state.
        surfaceReactionMassFractionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Map onto another patch.
        surfaceReactionMassFractionFvPatchScalarField
        (
            const surfaceReactionMassFractionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy with a new internal field.
        surfaceReactionMassFractionFvPatchScalarField
        (
            const surfaceReactionMassFractionFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Clone with a new internal field.
        virtual tmp<fvPatchField<scalar>>
        clone(const DimensionedField<scalar, volMesh>& iF) const
        {
            return tmp<fvPatchField<scalar>>
            (
                new surfaceReactionMassFractionFvPatchScalarField(*this, iF)
            );
        }

        //- Apply the prescribed flux using current transport coefficients.
        virtual void updateCoeffs();
        using mixedFvPatchScalarField::operator=;
};
}

#endif
