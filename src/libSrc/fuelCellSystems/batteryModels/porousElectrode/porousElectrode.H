/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::porousElectrode

Description
    Single-material intercalation electrode coupled to an electronic sub-mesh
    and an overlapping electrolyte. Positive jF [A/m2] denotes oxidation.
    A single reaction supplies both charge sources and the particle flux.
    U is a Function1 of surface stoichiometry, not of time.

SourceFiles
    porousElectrode.C
\*---------------------------------------------------------------------------*/

#ifndef porousElectrode_H
#define porousElectrode_H

#include "electric.H"
#include "electrolyte.H"
#include "particleDiffusion.H"
#include "Function1.H"

namespace Foam
{

class porousElectrode
{
    // Private data

        //- Paired electronic and electrolyte regions.
        regionTypes::electric& electron_;
        regionTypes::electrolyte& ion_;

        //- Owned material data, and the local reacting electronic cells.
        dictionary dict_;
        labelList cells_;

        //- Active-material fraction, maximum concentration [mol/m3].
        scalar activeFraction_;
        scalar cMax_;

        //- Exchange current at ceRef and theta = 0.5 [A/m2].
        scalar jRef_;
        scalar ceRef_;

        //- Open-circuit electrode potential [V] as a function of theta.
        autoPtr<Function1<scalar>> U_;

        //- Radial storage state and signed interfacial current [A/m2].
        particleDiffusion particles_;
        volScalarField jF_;

public:
    // Constructors

        //- Construct an electrode and its native radial concentration fields.
        porousElectrode
        (
            const dictionary& dict,
            regionTypes::electric& electron,
            regionTypes::electrolyte& ion
        );

    // Member Functions

        //- Evaluate actual BV current and assemble paired Newton charge terms.
        void correct();

        //- Update conductivity and solve the controlled electronic region.
        void solvePotential();

        //- Solve particle diffusion from the previous physical time layer.
        void solveParticles();

        //- Return signed Faradaic current [A] integrated over this electrode.
        scalar reactionCurrent() const;

        //- Return exchange current integrated over the active area [A].
        scalar currentScale() const;

        //- Return outward collector current [A] from the discrete equation flux.
        scalar terminalCurrent();

        //- Return area-average collector potential [V].
        scalar terminalPotential() const;

        //- Return stored lithium in the active material [mol].
        scalar lithium() const;

        //- Return the signed interfacial current [A/m2].
        const volScalarField& jF() const
        {
            return jF_;
        }

        //- Return the physical exchange-current scale [A/m2].
        scalar jRef() const
        {
            return jRef_;
        }
};

} // End namespace Foam

#endif

// ************************************************************************* //
