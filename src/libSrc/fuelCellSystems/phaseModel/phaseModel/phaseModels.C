/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "addToRunTimeSelectionTable.H"

#include "rhoThermo.H"
#include "rhoReactionThermo.H"

#include "CombustionModel.H"

#include "phaseModel.H"
#include "ThermoPhaseModel.H"
#include "IsothermalPhaseModel.H"
#include "AnisothermalPhaseModel.H"
#include "PurePhaseModel.H"
#include "MultiComponentPhaseModel.H"
#include "InertPhaseModel.H"
#include "ReactingPhaseModel.H"
#include "MovingPhaseModel.H"
#include "StationaryPhaseModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
typedef AnisothermalPhaseModel<PurePhaseModel<
    InertPhaseModel<MovingPhaseModel<ThermoPhaseModel<phaseModel, rhoThermo>>>>>
    purePhaseModel;

addNamedToRunTimeSelectionTable
(
    phaseModel,
    purePhaseModel,
    dictionary,
    purePhaseModel
);

typedef AnisothermalPhaseModel<PurePhaseModel<InertPhaseModel<
    StationaryPhaseModel<ThermoPhaseModel<phaseModel, rhoThermo>>>>>
    pureStationaryPhaseModel;

addNamedToRunTimeSelectionTable
(
    phaseModel,
    pureStationaryPhaseModel,
    dictionary,
    pureStationaryPhaseModel
);

typedef IsothermalPhaseModel<PurePhaseModel<
    InertPhaseModel<MovingPhaseModel<ThermoPhaseModel<phaseModel, rhoThermo>>>>>
    pureIsothermalPhaseModel;

addNamedToRunTimeSelectionTable
(
    phaseModel,
    pureIsothermalPhaseModel,
    dictionary,
    pureIsothermalPhaseModel
);

typedef IsothermalPhaseModel<PurePhaseModel<InertPhaseModel<
    StationaryPhaseModel<ThermoPhaseModel<phaseModel, rhoThermo>>>>>
    pureStationaryIsothermalPhaseModel;

addNamedToRunTimeSelectionTable
(
    phaseModel,
    pureStationaryIsothermalPhaseModel,
    dictionary,
    pureStationaryIsothermalPhaseModel
);

typedef MultiComponentPhaseModel<AnisothermalPhaseModel<InertPhaseModel<
    MovingPhaseModel<ThermoPhaseModel<phaseModel, rhoReactionThermo>>>>>
    multiComponentPhaseModel;

addNamedToRunTimeSelectionTable
(
    phaseModel,
    multiComponentPhaseModel,
    dictionary,
    multiComponentPhaseModel
);

// Composition and thermodynamics must be current before reaction evaluation.
typedef ReactingPhaseModel<
    MultiComponentPhaseModel<AnisothermalPhaseModel<
        MovingPhaseModel<ThermoPhaseModel<phaseModel, rhoReactionThermo>>>>,
    CombustionModel<rhoReactionThermo>>
    reactingPhaseModel;

addNamedToRunTimeSelectionTable
(
    phaseModel,
    reactingPhaseModel,
    dictionary,
    reactingPhaseModel
);
}

// ************************************************************************* //
