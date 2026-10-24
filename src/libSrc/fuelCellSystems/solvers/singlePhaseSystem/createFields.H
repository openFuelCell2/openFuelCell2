/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Bind single-phase thermodynamic and transport fields and initialize
    gravity, pressure limits and local time stepping.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

#include "createRDeltaT.H"

const uniformDimensionedVectorField& g
    = runTime.lookupObject<uniformDimensionedVectorField>("g");

#include "readhRef.H"
#include "gh.H"

volVectorField& U = phase_.URef();
//surfaceScalarField& phi = phase_.phiRef();
// const surfaceScalarField& alphaPhi = phase_.alphaPhi();
surfaceScalarField& phi = phase_.alphaRhoPhiRef();

rhoThermo& thermo = phase_.thermoRef();

volScalarField& p = thermo.p();
volScalarField& rho = thermo.rho();
const volScalarField& psi = thermo.psi();
volScalarField dmdt = phase_.dmdt();

dimensionedScalar pMin("pMin", dimPressure, *this);

dimensionedScalar rhoMin("rhoMin", dimDensity, Zero, pimple_.dict());

dimensionedScalar rhoMax("rhoMax", dimDensity, GREAT, pimple_.dict());

p_rgh_ = p - rho*gh;

fv::options& fvOptions = this->fvOptions();

#include "createDpdt.H"
