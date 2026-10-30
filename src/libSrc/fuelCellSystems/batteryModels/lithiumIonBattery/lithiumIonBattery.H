/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::lithiumIonBattery

Description
    Isothermal porous-electrode battery coupling an electroneutral binary
    electrolyte, two electronically conducting regions and spherical particles.
    Both collectors are galvanostatic; the ionic gauge fixes potential reference.
    Coupling iterations share one old-time state and stop at batteryTolerance.

Usage
    Configure battery in main constant/cellProperties. Select the electrolyte
    region and negative/positive electrode subdictionaries. Configure opposite
    collector currents in main constant/regionProperties/electricControls.
    Use global Euler time stepping and nCouplingIter in main fvSolution.
    This initial model supports one active material per electrode and constant
    temperature; it does not supply non-isothermal or degradation physics.

SourceFiles
    lithiumIonBattery.C
\*---------------------------------------------------------------------------*/

#ifndef lithiumIonBattery_H
#define lithiumIonBattery_H

#include "porousElectrode.H"

namespace Foam
{

class lithiumIonBattery
{
    // Private data

        //- Main mesh supplies physical time and coupling controls.
        const fvMesh& mesh_;

        //- Continuous electrolyte and its two intercalation electrodes.
        regionTypes::electrolyte& ion_;
        porousElectrode negative_;
        porousElectrode positive_;

        //- Tolerance for concentration/current corrections and charge residuals.
        scalar tolerance_;

    // Private Member Functions

        //- Rebuild both actual Faradaic sources and their charge linearization.
        void correct();

        //- Measure actual terminal/reaction closure on the exchange-current scale.
        scalar chargeError();

public:
    // Constructors

        //- Construct after all declared sub-meshes exist.
        lithiumIonBattery(const fvMesh& mesh, const dictionary& dict);

    // Member Functions

        //- Advance one physical time step and report actual current closure.
        void solve(label nCouplingIter);
};

} // End namespace Foam

#endif

// ************************************************************************* //
