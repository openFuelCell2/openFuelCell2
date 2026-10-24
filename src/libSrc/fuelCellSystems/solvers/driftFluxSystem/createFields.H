/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Bind phase velocities, fluxes, densities and compressibilities, and set
    the hydrostatic pressure reference.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

const uniformDimensionedVectorField& g
    = runTime.lookupObject<uniformDimensionedVectorField>("g");

#include "readhRef.H"
#include "gh.H"

const volScalarField& alpha1 = phase1_;
const volScalarField& alpha2 = phase2_;

volVectorField& U1 = phase1_.URef();
surfaceScalarField& phi1 = phase1_.phiRef();
const tmp<surfaceScalarField> tAlphaPhi1(phase1_.alphaPhi());
const surfaceScalarField& alphaPhi1 = tAlphaPhi1();

volVectorField& U2 = phase2_.URef();
surfaceScalarField& phi2 = phase2_.phiRef();
const tmp<surfaceScalarField> tAlphaPhi2(phase2_.alphaPhi());
const surfaceScalarField& alphaPhi2 = tAlphaPhi2();

rhoThermo& thermo1 = phase1_.thermoRef();
rhoThermo& thermo2 = phase2_.thermoRef();

volScalarField& rho1 = thermo1.rho();
const volScalarField& psi1 = thermo1.psi();

volScalarField& rho2 = thermo2.rho();
const volScalarField& psi2 = thermo2.psi();

volScalarField dmdt1 = phase1_.dmdt();
volScalarField dmdt2 = phase2_.dmdt();

fv::options& fvOptions = this->fvOptions();

volScalarField& p = phase1_.thermoRef().p();

dimensionedScalar pMin("pMin", dimPressure, *this);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, p_rgh_, pimple.dict(), pRefCell, pRefValue);

if (p_rgh_.needReference())
{
    p += dimensionedScalar
    (
        "p",
        p.dimensions(),
        pRefValue - getRefCellValue(p, pRefCell)
    );
    p_rgh_ = p - rho_*gh;
}

mesh.setFluxRequired(p_rgh_.name());
