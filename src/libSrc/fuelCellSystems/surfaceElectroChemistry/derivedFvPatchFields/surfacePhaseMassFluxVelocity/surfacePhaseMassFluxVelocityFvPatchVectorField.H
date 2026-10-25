/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfacePhaseMassFluxVelocityFvPatchVectorField

Description
    Impose a phase mass flux without adding residual phase inventory.
    Coefficients are supplied by the owning surface/membrane model.
    Boundary evaluation never advances the coupled models.

SourceFiles
    surfacePhaseMassFluxVelocityFvPatchVectorField.C
\*---------------------------------------------------------------------------*/

#ifndef surfacePhaseMassFluxVelocityFvPatchVectorField_H
#define surfacePhaseMassFluxVelocityFvPatchVectorField_H

#include "fixedValueFvPatchFields.H"

namespace Foam
{
class surfacePhaseMassFluxVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{
public:
    TypeName("surfacePhaseMassFluxVelocity");

        //- Construct on a patch.
        surfacePhaseMassFluxVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );

        //- Read initial or restart values.
        surfacePhaseMassFluxVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );

        //- Map a patch field.
        surfacePhaseMassFluxVelocityFvPatchVectorField
        (
            const surfacePhaseMassFluxVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy with a new internal field.
        surfacePhaseMassFluxVelocityFvPatchVectorField
        (
            const surfacePhaseMassFluxVelocityFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Clone with a new internal field.
        virtual tmp<fvPatchField<vector>>
        clone(const DimensionedField<vector, volMesh>& iF) const
        {
            return tmp<fvPatchField<vector>>
            (
                new surfacePhaseMassFluxVelocityFvPatchVectorField(*this, iF)
            );
        }

        //- Apply current model coefficients.
        virtual void updateCoeffs();
        using fixedValueFvPatchVectorField::operator=;
};
}

#endif
