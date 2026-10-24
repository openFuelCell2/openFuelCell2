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
#include "twoPhaseSystem.H"
#include "MomentumTransferPhaseSystem.H"
#include "OneResistanceHeatTransferPhaseSystem.H"
#include "TwoResistanceHeatTransferPhaseSystem.H"
#include "PhaseTransferPhaseSystem.H"
#include "PopulationBalancePhaseSystem.H"
#include "InterfaceCompositionPhaseChangePhaseSystem.H"
#include "ThermalPhaseChangePhaseSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
typedef PhaseTransferPhaseSystem<OneResistanceHeatTransferPhaseSystem<
    MomentumTransferPhaseSystem<twoPhaseSystem>>>
    basicTwoPhaseSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    basicTwoPhaseSystem,
    dictionary,
    basicTwoPhaseSystem
);

typedef InterfaceCompositionPhaseChangePhaseSystem<
    PhaseTransferPhaseSystem<TwoResistanceHeatTransferPhaseSystem<
        MomentumTransferPhaseSystem<twoPhaseSystem>>>>
    interfaceCompositionPhaseChangeTwoPhaseSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    interfaceCompositionPhaseChangeTwoPhaseSystem,
    dictionary,
    interfaceCompositionPhaseChangeTwoPhaseSystem
);

typedef ThermalPhaseChangePhaseSystem<
    PhaseTransferPhaseSystem<TwoResistanceHeatTransferPhaseSystem<
        MomentumTransferPhaseSystem<twoPhaseSystem>>>>
    thermalPhaseChangeTwoPhaseSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    thermalPhaseChangeTwoPhaseSystem,
    dictionary,
    thermalPhaseChangeTwoPhaseSystem
);

typedef PopulationBalancePhaseSystem<
    PhaseTransferPhaseSystem<OneResistanceHeatTransferPhaseSystem<
        MomentumTransferPhaseSystem<twoPhaseSystem>>>>
    populationBalanceTwoPhaseSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    populationBalanceTwoPhaseSystem,
    dictionary,
    populationBalanceTwoPhaseSystem
);

typedef ThermalPhaseChangePhaseSystem<PopulationBalancePhaseSystem<
    PhaseTransferPhaseSystem<TwoResistanceHeatTransferPhaseSystem<
        MomentumTransferPhaseSystem<twoPhaseSystem>>>>>
    thermalPhaseChangePopulationBalanceTwoPhaseSystem;

addNamedToRunTimeSelectionTable
(
    phaseSystem,
    thermalPhaseChangePopulationBalanceTwoPhaseSystem,
    dictionary,
    thermalPhaseChangePopulationBalanceTwoPhaseSystem
);
}

// ************************************************************************* //
