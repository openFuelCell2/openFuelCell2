/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Construct the fuel-cell system and expose main-mesh thermal field
    references and the local-time-stepping switch.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

// Construct all sub-mesh models and their main-mesh thermal coupling.

Info<< "Creating fuel cell system\n" << endl;

// Read the gravity field
#include "readGravitationalAcceleration.H"

fuelCellSystem fuelCell(mesh);

// Regional models also provide the local-time-step configuration.
regionTypeList& regions = fuelCell.regions();

// Main-mesh temperature [K] and effective conductivity [W/(m K)].
volScalarField& TCell = fuelCell.T();
volScalarField& kCell = fuelCell.k();
// Volumetric heat capacity [J/(m3 K)] and face transport rate [W/K].
volScalarField& rhoCpCell = fuelCell.rhoCp();
surfaceScalarField& rhoCpPhiCell = fuelCell.rhoCpPhi();
// Assembled heat-source matrix and its temperature derivative [W/(m3 K)].
fvScalarMatrix& QdotCell = fuelCell.Qdot();
volScalarField& dQdotdTCell = fuelCell.dQdotdT();

// thermalSecant state: previous T [K], explicit heat source [W/m3] and
// derivative estimate [W/(m3 K)].
scalarField TSecant(mesh.nCells(), Zero);
scalarField qSecant(mesh.nCells(), Zero);
scalarField cSecant(mesh.nCells(), Zero);
bool secantPrimed = false;

// Enable local time stepping if any participating sub-mesh requests it.
bool LTS = false;

forAll(regions, regionI)
{
    LTS = LTS || fv::localEulerDdt::enabled(regions[regionI]);
}
