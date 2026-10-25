/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::membraneWaterContentFvPatchScalarField

Description
    Balance membrane diffusion, drag and gas/liquid exchange at an interface.
    Coefficients are supplied by the owning surface/membrane model.
    Boundary evaluation never advances the coupled models.

SourceFiles
    membraneWaterContentFvPatchScalarField.C
\*---------------------------------------------------------------------------*/

#ifndef membraneWaterContentFvPatchScalarField_H
#define membraneWaterContentFvPatchScalarField_H

#include "mixedFvPatchFields.H"

namespace Foam
{
class membraneWaterContentFvPatchScalarField
:
    public mixedFvPatchScalarField
{
public:
    TypeName("membraneWaterContent");

        //- Construct on a patch.
        membraneWaterContentFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Read initial or restart values.
        membraneWaterContentFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Map a patch field.
        membraneWaterContentFvPatchScalarField
        (
            const membraneWaterContentFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy with a new internal field.
        membraneWaterContentFvPatchScalarField
        (
            const membraneWaterContentFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Clone with a new internal field.
        virtual tmp<fvPatchField<scalar>>
        clone(const DimensionedField<scalar, volMesh>& iF) const
        {
            return tmp<fvPatchField<scalar>>
            (
                new membraneWaterContentFvPatchScalarField(*this, iF)
            );
        }

        //- Apply current model coefficients.
        virtual void updateCoeffs();
        using mixedFvPatchScalarField::operator=;
};
}

#endif
