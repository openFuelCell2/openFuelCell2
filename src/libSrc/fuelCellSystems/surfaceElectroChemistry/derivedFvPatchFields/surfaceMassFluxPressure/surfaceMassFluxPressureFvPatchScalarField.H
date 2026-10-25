/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfaceMassFluxPressureFvPatchScalarField

Description
    Single-phase pressure gradient preserving prescribed mass flux directly.
    Native constrainPressure supplies the update point, but the target is the
    stored mass rate, not rho times a possibly lagged boundary velocity.
    Use native fixedFluxPressure for the two-phase pressure equation.

SourceFiles
    surfaceMassFluxPressureFvPatchScalarField.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceMassFluxPressureFvPatchScalarField_H
#define surfaceMassFluxPressureFvPatchScalarField_H

#include "fixedFluxPressureFvPatchScalarField.H"

namespace Foam
{
class surfaceMassFluxPressureFvPatchScalarField
:
    public fixedFluxPressureFvPatchScalarField
{
public:
    TypeName("surfaceMassFluxPressure");

        //- Construct on a patch.
        surfaceMassFluxPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Read initial or restart pressure values.
        surfaceMassFluxPressureFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Map a pressure patch.
        surfaceMassFluxPressureFvPatchScalarField
        (
            const surfaceMassFluxPressureFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Copy with a new internal field.
        surfaceMassFluxPressureFvPatchScalarField
        (
            const surfaceMassFluxPressureFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Clone with a new internal field.
        virtual tmp<fvPatchField<scalar>>
        clone(const DimensionedField<scalar, volMesh>& iF) const
        {
            return tmp<fvPatchField<scalar>>
            (
                new surfaceMassFluxPressureFvPatchScalarField(*this, iF)
            );
        }

        //- Set the native pressure gradient from the target mass rate [kg/s].
        virtual void updateSnGrad(const scalarField&);
        using fixedFluxPressureFvPatchScalarField::operator=;
};
}

#endif
