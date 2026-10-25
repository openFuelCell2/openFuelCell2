/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::membraneWaterTransfer

Description
    Finite-rate membrane sorption. Gas activity uses the native saturation
    model; liquid contact uses the adjacent liquid inventory, not numerical
    residualAlpha or the flux-allocated injection phase fraction.
    Rates are supplied per unit geometric membrane area.

SourceFiles
    membraneWaterTransfer.C
\*---------------------------------------------------------------------------*/

#ifndef membraneWaterTransfer_H
#define membraneWaterTransfer_H

#include "saturationModel.H"

namespace Foam
{
class phaseModel;

class membraneWaterTransfer
{
        //- Gas/liquid transfer velocities [m/s] and liquid-equilibrium lambda.
        scalar gasRate_;
        scalar liquidRate_;
        scalar liquidEquilibrium_;

        //- Native saturation-pressure model.
        autoPtr<saturationModel> saturation_;

public:
        //- Read the sorption material law and saturation settings.
        membraneWaterTransfer(const dictionary&, const objectRegistry&);

        //- Calculate effective gas/liquid coefficients and gas-equilibrium lambda.
        void coefficients
        (
            const phaseModel& gas,
            const phaseModel* liquid,
            label patchi,
            const scalarField& temperature,
            scalarField& gasCoefficient,
            scalarField& liquidCoefficient,
            scalarField& gasEquilibrium
        ) const;

        //- Liquid-contact equilibrium membrane water content.
        scalar liquidEquilibrium() const
        {
            return liquidEquilibrium_;
        }
};
}

#endif
