/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::particleDiffusion

Description
    Conservative implicit Euler diffusion in equal-width spherical shells.
    Each electrode cell owns one particle. Native cs0 ... csN volume fields
    store radial concentrations [mol/m3] for standard parallel I/O and restart.
    Positive surface flux extracts lithium. Radius and diffusivity are constant.

SourceFiles
    particleDiffusion.C
\*---------------------------------------------------------------------------*/

#ifndef particleDiffusion_H
#define particleDiffusion_H

#include "volFields.H"
#include "dictionary.H"

namespace Foam
{

class particleDiffusion
{
    // Private data

        //- Electrode mesh and constant particle radius [m], diffusivity [m2/s].
        const fvMesh& mesh_;
        scalar radius_;
        scalar D_;

        //- Radial shell concentrations, surface value and volume average.
        PtrList<volScalarField> cs_;
        volScalarField surface_;
        volScalarField average_;

public:
    // Constructors

        //- Read radial fields and material parameters from an electrode.
        particleDiffusion(const fvMesh& mesh, const dictionary& dict);

    // Member Functions

        //- Advance one particle from the fixed previous physical time layer.
        //  flux is outward molar flux [mol/(m2 s)]; arrays have equal lengths.
        static void advance
        (
            scalarField& concentration,
            const scalarField& oldConcentration,
            scalar radius,
            scalar diffusion,
            scalar deltaT,
            scalar flux
        );

        //- Resolve radial diffusion using the current surface flux estimate.
        void solve(const scalarField& molarFlux);

        //- Update derived surface and volume-average concentrations.
        void correct(const scalarField& molarFlux);

        //- Return particle surface concentration [mol/m3].
        const volScalarField& surface() const
        {
            return surface_;
        }

        //- Return particle volume-average concentration [mol/m3].
        const volScalarField& average() const
        {
            return average_;
        }

        //- Return particle radius [m].
        scalar radius() const
        {
            return radius_;
        }
};

} // End namespace Foam

#endif

// ************************************************************************* //
