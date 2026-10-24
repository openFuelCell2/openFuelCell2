/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModels::dustyGas

Description
    Porous molecular/Knudsen transport configured through diffusivityModel.
    Uses the general coupled dusty-gas closure by default. Wilke/Bosanquet
    is an explicitly selected scalar approximation of the same resistance
    system. Neither formulation replaces the mixture flow equations.

Usage
    Configure each porous zone in constant/<fluid>/diffusivityModel.
    The general formulation requires one perfect-gas phase and an inert
    species closure; use absolute thermodynamic p and T fields.

    \verbatim
    anode
    {
        type dustyGas;
        dustyGasCoeffs
        {
            formulation general;
            Tname       T;
            pName       p;
            porosity    0.7;
            tortuosity  1.15;
            dPore       dPore [0 1 0 0 0 0 0] 1.333333e-6;
        }
    }
    \endverbatim

SourceFiles
    dustyGas.C
\*---------------------------------------------------------------------------*/

#ifndef dustyGas_H
#define dustyGas_H

#include "diffusivityModel.H"

namespace Foam
{
namespace diffusivityModels
{
/*---------------------------------------------------------------------------*\
                           Class dustyGas Declaration
\*---------------------------------------------------------------------------*/

class dustyGas
:
    public diffusivityModel
{
    // Private Data

        //- General coupled transport or the scalar Wilke approximation.
        word formulation_;

        //- Registry name of the temperature field [K].
        word Tname_;

        //- Registry name of the absolute-pressure field [Pa].
        word pName_;

        //- Effective porosity divided by tortuosity.
        scalar epsTau_;

        //- Pore diameter [m] used by the Knudsen resistance.
        dimensionedScalar diameter_;


    // Private Member Functions

        //- Update all species, or only one for the compatibility interface.
        void updateMixture
        (
            const PtrList<volScalarField>& X,
            PtrList<volScalarField>& diffusivity,
            label speciesIndex
        );

public:
    //- Declare runtime type information.
    TypeName("dustyGas");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        dustyGas
        (
            const word&,
            const fvMesh&,
            scalarField&,
            const dictionary&
        );

    // Member Functions

        //- Report whether diffusivity is prescribed as a fixed value.
        bool isFixed() override
        {
            return false;
        }

        //- Report whether the model evaluates a selected species pair.
        bool isBinary() override
        {
            return false;
        }

        //- Report whether the model includes Knudsen resistance.
        bool isKnudsen() override
        {
            return true;
        }

        //- Report whether coupled species face-flux correction is needed.
        bool coupledFlux() const override
        {
            return formulation_ == "general";
        }

        //- Update all scalar splitting coefficients in a single zone traversal.
        bool correctMixture
        (
            const PtrList<volScalarField>&,
            PtrList<volScalarField>&
        ) override;

        //- Retain the one-species mixture interface for existing callers.
        bool correctMixture
        (
            const PtrList<volScalarField>&,
            PtrList<volScalarField>&,
            label
        ) override;

        //- Report the selected model and its transport parameters.
        void writeData() override;

        //- Evaluate diffusivity in the selected zone.
        void evaluate() override;

        //- No-op: mixture evaluation supplies the complete species list.
        void setSpecies(word, word) override
        {
        }
};

} // End namespace diffusivityModels
} // End namespace Foam

#endif

// ************************************************************************* //
