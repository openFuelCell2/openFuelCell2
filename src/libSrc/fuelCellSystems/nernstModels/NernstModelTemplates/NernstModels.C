/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "nernstModel.H"
#include "NernstModelTemplate.H"
#include "standard.H"
#include "fixedValue.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "makeReactionThermo.H"

#include "thermoPhysicsTypes.H"

#include "rhoConst.H"
#include "perfectFluid.H"

#include "pureMixture.H"
#include "multiComponentMixture.H"
#include "reactingMixture.H"
#include "SpecieMixture.H"

#include "rhoThermo.H"
#include "rhoReactionThermo.H"
#include "heRhoThermo.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define makeSpecieNernstModel(Model, Thermo1, Thermo2)                         \
                                                                               \
    /* Composition at an interface with a multi-component mixture */           \
    makeSpecieNernstType(                                                      \
        Model,                                                                 \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        multiComponentMixture,                                                 \
        Thermo1,                                                               \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        multiComponentMixture,                                                 \
        Thermo2                                                                \
    );                                                                         \
    makeSpecieNernstType(                                                      \
        Model,                                                                 \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        reactingMixture,                                                       \
        Thermo1,                                                               \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        multiComponentMixture,                                                 \
        Thermo2                                                                \
    );                                                                         \
                                                                               \
    /* Composition at an interface with a reacting mixture */                  \
    makeSpecieNernstType(                                                      \
        Model,                                                                 \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        multiComponentMixture,                                                 \
        Thermo1,                                                               \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        reactingMixture,                                                       \
        Thermo2                                                                \
    );                                                                         \
    makeSpecieNernstType(                                                      \
        Model,                                                                 \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        reactingMixture,                                                       \
        Thermo1,                                                               \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        reactingMixture,                                                       \
        Thermo2                                                                \
    );

#define makeNernstModel(Model, Thermo1, Thermo2)                               \
                                                                               \
    /* Composition at an interface with a pure mixture */                      \
    makeNernstType(                                                            \
        Model,                                                                 \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        multiComponentMixture,                                                 \
        Thermo1,                                                               \
        heRhoThermo,                                                           \
        rhoThermo,                                                             \
        pureMixture,                                                           \
        Thermo2                                                                \
    );                                                                         \
    makeNernstType(                                                            \
        Model,                                                                 \
        heRhoThermo,                                                           \
        rhoReactionThermo,                                                     \
        reactingMixture,                                                       \
        Thermo1,                                                               \
        heRhoThermo,                                                           \
        rhoThermo,                                                             \
        pureMixture,                                                           \
        Thermo2                                                                \
    );                                                                         \
                                                                               \
    /* Composition at an interface with non-pure mixtures */                   \
    makeSpecieNernstModel(Model, Thermo1, Thermo2)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
using namespace nernstModels;

makeNernstModel(standard, gasEThermoPhysics, constFluidEThermoPhysics);
makeSpecieNernstModel(standard, gasEThermoPhysics, gasEThermoPhysics);
makeSpecieNernstModel
(
    standard,
    constGasEThermoPhysics,
    constFluidEThermoPhysics
);
makeSpecieNernstModel(standard, constGasEThermoPhysics, constGasEThermoPhysics);
makeNernstModel(standard, gasEThermoPhysics, icoPoly8EThermoPhysics);
makeSpecieNernstModel(standard, constGasEThermoPhysics, icoPoly8EThermoPhysics);

makeNernstModel(fixedValue, gasEThermoPhysics, constFluidEThermoPhysics);
makeSpecieNernstModel(fixedValue, gasEThermoPhysics, gasEThermoPhysics);
makeSpecieNernstModel
(
    fixedValue,
    constGasEThermoPhysics,
    constFluidEThermoPhysics
);
makeSpecieNernstModel
(
    fixedValue,
    constGasEThermoPhysics,
    constGasEThermoPhysics
);
makeNernstModel(fixedValue, gasEThermoPhysics, icoPoly8EThermoPhysics);
makeSpecieNernstModel
(
    fixedValue,
    constGasEThermoPhysics,
    icoPoly8EThermoPhysics
);
}

// ************************************************************************* //
