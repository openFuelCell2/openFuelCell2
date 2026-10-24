/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "addToRunTimeSelectionTable.H"

#include "phaseSystem.H"
#include "driftFluxSystem.H"
#include "OneResistanceHeatTransferPhaseSystem.H"
#include "TwoResistanceHeatTransferPhaseSystem.H"
#include "PhaseTransferPhaseSystem.H"
#include "PopulationBalancePhaseSystem.H"
#include "InterfaceCompositionPhaseChangePhaseSystem.H"
#include "ThermalPhaseChangePhaseSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
typedef PhaseTransferPhaseSystem<
    OneResistanceHeatTransferPhaseSystem<driftFluxSystem>>
    basicDriftFluxSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    basicDriftFluxSystem,
    dictionary,
    basicDriftFluxSystem
);

typedef InterfaceCompositionPhaseChangePhaseSystem<PhaseTransferPhaseSystem<
    TwoResistanceHeatTransferPhaseSystem<driftFluxSystem>>>
    interfaceCompositionPhaseChangeDriftFluxSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    interfaceCompositionPhaseChangeDriftFluxSystem,
    dictionary,
    interfaceCompositionPhaseChangeDriftFluxSystem
);

typedef ThermalPhaseChangePhaseSystem<PhaseTransferPhaseSystem<
    TwoResistanceHeatTransferPhaseSystem<driftFluxSystem>>>
    thermalPhaseChangeDriftFluxSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    thermalPhaseChangeDriftFluxSystem,
    dictionary,
    thermalPhaseChangeDriftFluxSystem
);

typedef PopulationBalancePhaseSystem<PhaseTransferPhaseSystem<
    OneResistanceHeatTransferPhaseSystem<driftFluxSystem>>>
    populationBalanceDriftFluxSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    populationBalanceDriftFluxSystem,
    dictionary,
    populationBalanceDriftFluxSystem
);

typedef ThermalPhaseChangePhaseSystem<
    PopulationBalancePhaseSystem<PhaseTransferPhaseSystem<
        TwoResistanceHeatTransferPhaseSystem<driftFluxSystem>>>>
    thermalPhaseChangePopulationBalanceDriftFluxSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    thermalPhaseChangePopulationBalanceDriftFluxSystem,
    dictionary,
    thermalPhaseChangePopulationBalanceDriftFluxSystem
);
}

// ************************************************************************* //
