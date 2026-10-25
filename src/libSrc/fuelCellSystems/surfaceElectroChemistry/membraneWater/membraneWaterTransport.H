/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::membraneWaterTransport

Description
    Conservative membrane-water equation on an existing solid sub-mesh.
    Resolves lambda, diffusion and electro-osmotic drag without a potential
    equation. A native nearest-face wave labels straight, extruded current
    columns; mapDistribute transfers column data across processors.

    rhoOnEW is fixed-site concentration [mol/m3]. nd is the coefficient in
    nDrag = nd*lambda, matching the existing membrane material convention.
    This model does not change dissolvedModels::standardDWModel.

SourceFiles
    membraneWaterTransport.C
\*---------------------------------------------------------------------------*/

#ifndef membraneWaterTransport_H
#define membraneWaterTransport_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "mapDistribute.H"
#include "FixedList.H"

namespace Foam
{
class regionType;

class membraneWaterTransport
{
        //- Membrane sub-mesh and its material dictionary.
        const regionType& mesh_;
        const dictionary& dict_;

        //- Anode/cathode interface patches and through-plane direction.
        FixedList<label, 2> patches_;
        vector normal_;

        //- Compact source-face indices for cells, then faces.
        labelList columns_;
        autoPtr<mapDistribute> distribution_;

        //- Fixed-site concentration [mol/m3], drag coefficient and D multiplier.
        dimensionedScalar concentration_;
        scalar nd_;
        scalar diffusionScale_;

        //- Water content, diffusivity [m2/s] and conductivity [S/m].
        volScalarField lambda_;
        volScalarField diffusivity_;
        volScalarField conductivity_;

        //- Conserved ionic face current [A], not a solved potential flux.
        surfaceScalarField current_;

        //- Water convection coefficient [mol/s per lambda].
        surfaceScalarField drag_;

        //- Boundary diffusion coefficient times area [mol m/s].
        surfaceScalarField diffusion_;

        //- Boundary exchange coefficient/source [mol/s per lambda, mol/s].
        surfaceScalarField exchange_;
        surfaceScalarField equilibrium_;

        //- Assemble static current-column communication.
        void createColumns();

        //- Sum cell contributions back onto anode columns.
        scalarField sumColumns(const scalarField&) const;

public:
        //- Construct on the configured solid sub-mesh.
        membraneWaterTransport(const regionType&, const dictionary&);

        //- Update material coefficients using mapped temperature [K].
        void correct(const scalarField& temperature);

        //- Integrate 1/sigma through each column [ohm m2].
        scalarField resistance() const;

        //- Map anode current density into a divergence-free ionic face current.
        void setCurrent(const scalarField& currentDensity);

        //- Supply gas/liquid sorption coefficients [m/s] on one membrane side.
        void setExchange
        (
            label side,
            const scalarField& gasCoefficient,
            const scalarField& liquidCoefficient,
            const scalarField& gasEquilibrium,
            scalar liquidEquilibrium
        );

        //- Solve lambda once at the current time; do not advance time here.
        void solve();

        //- Return the latest lambda patch values.
        const fvPatchScalarField& boundary(label side) const;

        //- Return fixed-site concentration [mol/m3].
        scalar concentration() const
        {
            return concentration_.value();
        }

        //- Membrane interface patch index.
        label patch(label side) const
        {
            return patches_[side];
        }

        //- Return globally integrated membrane water [mol].
        scalar inventory() const;

        //- Integrated storage term using the selected ddt scheme [mol/s].
        scalar storageRate() const;

        //- Return outward equation flux at one membrane boundary [mol/s per face].
        scalarField waterFlux(label side) const;
};
}

#endif
