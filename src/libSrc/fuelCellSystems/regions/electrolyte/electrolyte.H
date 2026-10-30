/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionTypes::electrolyte

Description
    Common electrolyte fields, porous geometry and charge-source interface.
    Binary salt and multi-ion Nernst-Planck regions implement their own
    transport equations while sharing battery reaction and mapping interfaces.

SourceFiles
    electrolyte.C
\*---------------------------------------------------------------------------*/

#ifndef electrolyte_H
#define electrolyte_H

#include "regionType.H"
#include "surfaceFields.H"

namespace Foam
{
namespace regionTypes
{

class electrolyte
:
    public regionType
{
protected:
    // Protected data

        //- Electrolyte potential [V], with one global gauge reference.
        volScalarField phi_;

        //- Temperature sampled from the main mesh [K].
        volScalarField T_;

        //- Pore volume fraction and porosity/tortuosity transport factor.
        volScalarField epsilon_;
        volScalarField transportFactor_;

        //- Oriented integrated ionic face current [A].
        surfaceScalarField currentPhi_;

        //- Faradaic charge source [A/m3] and positive Newton diagonal [A/(m3 V)].
        volScalarField j_;
        volScalarField jPrime_;
        volScalarField jSource_;

        //- Relative concentration change in the last transport correction.
        scalar transportError_;

        //- Local gauge cell; -1 on ranks that do not own the global reference.
        label referenceCell_;

public:
    TypeName("electrolyte");

    // Constructors

        //- Construct fields and porous transport from the regional dictionary.
        electrolyte(const fvMesh& mesh, const word& name);

    // Member Functions

        //- Constant intrinsic properties need no per-iteration correction.
        virtual void correct();

        //- Electrolyte transport uses the global physical time step.
        virtual void setRDeltaT();

        //- Solve concentration balances using the current Faradaic source.
        virtual void solve() = 0;

        //- Solve the Newton-linearized ionic charge balance.
        virtual void solvePotential() = 0;

        //- Refresh physical face currents at the current concentrations/potential.
        virtual void correctFluxes() = 0;

        //- Return the local ionic charge residual on an integrated current scale.
        scalar chargeError(scalar scale) const;

        //- Return the last normalized concentration correction.
        scalar transportError() const
        {
            return transportError_;
        }

        //- Return ionic face current [A].
        const surfaceScalarField& currentPhi() const
        {
            return currentPhi_;
        }

        //- Return electrolyte potential in the electrode OCP reference [V].
        virtual scalar reactionPotential(const label celli) const
        {
            return phi_[celli];
        }

        //- Isothermal model: no thermal contribution is assembled.
        virtual void mapToCell(fuelCellSystem&);

        //- Sample the main-mesh temperature.
        virtual void mapFromCell(fuelCellSystem&);

        //- Return the electroactive lithium concentration [mol/m3].
        virtual const volScalarField& ce() const = 0;

        //- Return ionic potential [V].
        const volScalarField& phi() const
        {
            return phi_;
        }

        //- Return temperature [K].
        const volScalarField& T() const
        {
            return T_;
        }

        //- Return pore volume fraction.
        const volScalarField& epsilon() const
        {
            return epsilon_;
        }

        //- Return writable reaction current and linearization fields.
        volScalarField& j()
        {
            return j_;
        }

        volScalarField& jPrime()
        {
            return jPrime_;
        }

        volScalarField& jSource()
        {
            return jSource_;
        }
};

} // End namespace regionTypes
} // End namespace Foam

#endif

// ************************************************************************* //
