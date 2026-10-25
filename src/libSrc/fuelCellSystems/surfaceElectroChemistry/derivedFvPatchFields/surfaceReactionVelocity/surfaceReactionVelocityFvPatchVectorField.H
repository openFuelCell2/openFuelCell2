/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfaceReactionVelocityFvPatchVectorField

Description
    Set normal gas velocity from the net Faraday mass flux.
    Surface reaction flux fields are supplied by surfaceElectroChemicalModel.
    No electrochemical state is advanced by boundary evaluation.

Usage
    Use type surfaceReactionVelocity on a configured reaction patch.
    Only single-phase gas regions are supported.
    Provide value uniform (0 0 0); for initial mesh preparation.

SourceFiles
    surfaceReactionVelocityFvPatchVectorField.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceReactionVelocityFvPatchVectorField_H
#define surfaceReactionVelocityFvPatchVectorField_H

#include "fixedValueFvPatchFields.H"

namespace Foam
{
class surfaceReactionVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{
public:
    //- Runtime boundary-condition name.
    TypeName("surfaceReactionVelocity");

        //- Construct on a patch.
        surfaceReactionVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Construct from dictionary without evaluating reaction state.
        surfaceReactionVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Map onto another patch.
        surfaceReactionVelocityFvPatchVectorField
        (
            const surfaceReactionVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy with a new internal field.
        surfaceReactionVelocityFvPatchVectorField
        (
            const surfaceReactionVelocityFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Clone with a new internal field.
        virtual tmp<fvPatchField<vector>>
        clone(const DimensionedField<vector, volMesh>& iF) const
        {
            return tmp<fvPatchField<vector>>
            (
                new surfaceReactionVelocityFvPatchVectorField(*this, iF)
            );
        }

        //- Apply the prescribed flux using current transport coefficients.
        virtual void updateCoeffs();
        using fixedValueFvPatchVectorField::operator=;
};
}

#endif
