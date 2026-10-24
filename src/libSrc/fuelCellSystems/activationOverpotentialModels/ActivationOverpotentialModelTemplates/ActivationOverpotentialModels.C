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

#include "activationOverpotentialModel.H"
#include "ActivationOverpotentialModelTemplate.H"
#include "ButlerVolmer.H"
#include "Tafel.H"
#include "ChangJaffe.H"
#include "Constant.H"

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

#define makeActivationOverpotentialModel(Model, Thermo)                        \
                                                                               \
    /* Composition at an interface with a multi-component mixture */           \
    makeActivationOverpotentialType(                                           \
        Model, heRhoThermo, rhoReactionThermo, multiComponentMixture, Thermo   \
    );                                                                         \
    makeActivationOverpotentialType(                                           \
        Model, heRhoThermo, rhoReactionThermo, reactingMixture, Thermo         \
    );

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
using namespace activationOverpotentialModels;

makeActivationOverpotentialModel(ButlerVolmer, gasEThermoPhysics);
makeActivationOverpotentialModel(ButlerVolmer, constGasEThermoPhysics);

makeActivationOverpotentialModel(Tafel, gasEThermoPhysics);
makeActivationOverpotentialModel(Tafel, constGasEThermoPhysics);

makeActivationOverpotentialModel(ChangJaffe, gasEThermoPhysics);
makeActivationOverpotentialModel(ChangJaffe, constGasEThermoPhysics);

makeActivationOverpotentialModel(Constant, gasEThermoPhysics);
makeActivationOverpotentialModel(Constant, constGasEThermoPhysics);
}

// ************************************************************************* //
