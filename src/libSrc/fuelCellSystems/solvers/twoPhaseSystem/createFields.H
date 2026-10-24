/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Read gravity and the pressure lower limit, and bind the shared two-phase
    pressure and finite-volume options.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

const uniformDimensionedVectorField& g
    = runTime.lookupObject<uniformDimensionedVectorField>("g");

#include "readhRef.H"

dimensionedScalar pMin("pMin", dimPressure, *this);

#include "gh.H"

volScalarField& p = phase1_.thermoRef().p();

fv::options& fvOptions = this->fvOptions();
