/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionTypes::binaryElectrolyte

Description
    Binary salt transport with independently supplied intrinsic D, kappa and
    transference number. The electrode-reference potential includes the
    electroactive-ion chemical contribution. Runtime alias electrolyte retains
    the existing regionProperties configuration.

SourceFiles
    binaryElectrolyte.C
\*---------------------------------------------------------------------------*/

#ifndef binaryElectrolyte_H
#define binaryElectrolyte_H

#include "electrolyte.H"

namespace Foam
{
namespace regionTypes
{

class binaryElectrolyte
:
    public electrolyte
{
    // Private data

        //- Salt concentration [mol/m3] and effective transport coefficients.
        volScalarField ce_;
        volScalarField D_;
        volScalarField kappa_;

        //- Constant cation transference number relative to the solvent.
        scalar tPlus_;

    // Private Member Functions

        //- Return diffusion-potential face current [A].
        tmp<surfaceScalarField> diffusionCurrent() const;

public:
    TypeName("binaryElectrolyte");

    // Constructors

        //- Construct the binary model from regional D, kappa and porous zones.
        binaryElectrolyte(const fvMesh& mesh, const word& name);

    // Member Functions

        //- Solve the transient salt equation from the fixed old-time state.
        virtual void solve();

        //- Solve the Newton-linearized ionic potential equation.
        virtual void solvePotential();

        //- Reconstruct the physical face current at the final current state.
        virtual void correctFluxes();

        //- Return salt/electroactive-ion concentration [mol/m3].
        virtual const volScalarField& ce() const
        {
            return ce_;
        }
};

} // End namespace regionTypes
} // End namespace Foam

#endif

// ************************************************************************* //
