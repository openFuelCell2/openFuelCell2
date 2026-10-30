/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionTypes::nernstPlanckElectrolyte

Description
    Stationary ideal dilute multi-ion Nernst-Planck transport with
    electroneutrality. Solves independent ion concentrations and derives one
    counter-ion concentration. The physical potential is determined by charge
    conservation using the same migration interpolation as the ion equations.
    Only the monovalent reacting ion exchanges with the lithium electrodes.

Usage
    Select region type nernstPlanckElectrolyte. Regional regionProperties contains
    reactingIon, dependentIon, cRef [mol/m3], ions/<name>/{z,D} and porous zones.
    Read c.<ion> [mol/m3] for every ion, including the dependent ion's boundary
    data, phi [V] and T [K]. Set div(ionMigration,c) in fvSchemes, normally
    Gauss upwind. Use global Euler for transient battery calculations.

SourceFiles
    nernstPlanckElectrolyte.C
\*---------------------------------------------------------------------------*/

#ifndef nernstPlanckElectrolyte_H
#define nernstPlanckElectrolyte_H

#include "electrolyte.H"
#include "convectionScheme.H"

namespace Foam
{
namespace regionTypes
{

class nernstPlanckElectrolyte
:
    public electrolyte
{
    // Private data

        //- Ion names, signed valences and intrinsic diffusivities [m2/s].
        wordList names_;
        scalarList z_;
        scalarList diffusion_;

        //- Reacting Li+ and electroneutrality-dependent counter-ion indices.
        label reacting_;
        label dependent_;

        //- Lithium activity reference and concentration residual scale [mol/m3].
        scalar cRef_;

        //- Ion concentrations [mol/m3] and integrated molar face fluxes [mol/s].
        PtrList<volScalarField> c_;
        PtrList<surfaceScalarField> nPhi_;

    // Private Member Functions

        //- Close the dependent concentration from sum(z*c) = 0.
        void closeCharge();

        //- Return oriented ion migration volume flux [m3/s].
        tmp<surfaceScalarField> migrationFlux(label i) const;

        //- Select the same native migration discretization for all equations.
        tmp<fv::convectionScheme<scalar>>
        convection(const surfaceScalarField& migration) const;

        //- Return the native diffusive equation face flux [mol/s].
        tmp<surfaceScalarField> diffusionFlux(label i);

public:
    TypeName("nernstPlanckElectrolyte");

    // Constructors

        //- Construct ion fields and Einstein mobilities from regional data.
        nernstPlanckElectrolyte(const fvMesh& mesh, const word& name);

    // Member Functions

        //- Solve N-1 implicit ion balances and close electroneutrality.
        virtual void solve();

        //- Solve physical potential from the sum of charged ion fluxes.
        virtual void solvePotential();

        //- Refresh each physical ion flux and their charge-weighted sum.
        virtual void correctFluxes();

        //- Return Li+ concentration for the existing battery interface.
        virtual const volScalarField& ce() const
        {
            return c_[reacting_];
        }

        //- Convert physical potential to the electrode OCP reference [V].
        virtual scalar reactionPotential(label celli) const;
};

} // End namespace regionTypes
} // End namespace Foam

#endif

// ************************************************************************* //
