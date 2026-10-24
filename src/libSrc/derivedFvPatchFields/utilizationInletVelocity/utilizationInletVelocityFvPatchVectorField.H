/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::utilizationInletVelocityFvPatchVectorField

Description
    Fixed-value inlet velocity supplying a selected reactant at a prescribed
    electrochemical utilization. Global patch sums keep the total reactant
    feed consistent across MPI ranks.

Usage
    Configure an inlet in the velocity field and load
    libfuelCellEulerianFvPatchFields.so through controlDict libs.
    Supply one current Function1 or a galvanostatic electricRegion.

    \verbatim
    inlet
    {
        type            utilizationInletVelocity;
        species         H2;
        utilization     0.8;
        electronNumber  2;
        electricRegion  phiEC;
        value           uniform (0 0 0);
    }
    \endverbatim

SourceFiles
    utilizationInletVelocityFvPatchVectorField.C
\*---------------------------------------------------------------------------*/

#ifndef utilizationInletVelocityFvPatchVectorField_H
#define utilizationInletVelocityFvPatchVectorField_H

#include "fixedValueFvPatchFields.H"

namespace Foam
{
//- Uniform inward normal speed supplying a specified reactant utilization.
class utilizationInletVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{
        //- Inlet utilization/current settings retained for writing and mapping.
        dictionary settings_;

        //- Evaluate the prescribed current [A] from explicit or collector control.
        scalar referenceCurrent() const;

public:
    //- Declare runtime type information.
    TypeName("utilizationInletVelocity");

        //- Construct on a patch with an internal-field reference.
        utilizationInletVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&
        );
        //- Construct from inlet utilization and current settings.
        utilizationInletVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const dictionary&
        );
        //- Map an existing field onto the supplied patch and mesh.
        utilizationInletVelocityFvPatchVectorField
        (
            const utilizationInletVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, volMesh>&,
            const fvPatchFieldMapper&
        );
        //- Copy with a new internal-field reference.
        utilizationInletVelocityFvPatchVectorField
        (
            const utilizationInletVelocityFvPatchVectorField&,
            const DimensionedField<vector, volMesh>&
        );

        //- Copy the patch field with the supplied internal-field reference.
        virtual tmp<fvPatchField<vector>>
        clone(const DimensionedField<vector, volMesh>& iF) const
        {
            return tmp<fvPatchField<vector>>
            (
                new utilizationInletVelocityFvPatchVectorField(*this, iF)
            );
        }

        //- Update inlet or patch coefficients before field evaluation.
        virtual void updateCoeffs();
        //- Write the model or boundary-condition settings to the stream.
        virtual void write(Ostream&) const;
        using fixedValueFvPatchVectorField::operator=;
};
}
#endif
