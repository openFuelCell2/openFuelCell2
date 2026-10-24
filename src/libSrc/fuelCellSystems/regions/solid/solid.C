/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "solid.H"
#include "zeroGradientFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace regionTypes
{
defineTypeNameAndDebug(solid, 0);

addToRunTimeSelectionTable(regionType, solid, dictionary);
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regionTypes::solid::solid(const fvMesh& mesh, const word& regionName)
:
    regionType(mesh, regionName),

    mesh_(mesh),
    Qdot_
    (
        IOobject("Qdot", this->time().timeName(), *this),
        *this,
        dimensionedScalar("Q", dimEnergy/dimTime/dimVolume, 0)
    )
{
    //- Solid thermo model
    thermo_ = solidThermo::New(*this);

    radiation_ = radiation::radiationModel::New(thermo_->T());
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::regionTypes::solid::~solid()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::regionTypes::solid::correct()
{
    thermo_->correct();
}


void Foam::regionTypes::solid::setRDeltaT()
{
    // do nothing, add something if necessary
}


void Foam::regionTypes::solid::solve()
{
    // do nothing, add something if necessary
}


void Foam::regionTypes::solid::mapToCell(fuelCellSystem& fuelCell)
{
    Info<< "Map " << name() << " to Cell" << nl << endl;

    volScalarField& T = thermo_->T();

    //- heat source
    volScalarField heatSource0
    (
        IOobject("heatSource", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar("zero", dimEnergy/dimVolume/dimTime, 0.0)
    );

    heatSource0.rmap(Qdot_ + (radiation_->ST(T) & T), cellMapIO_);

    fuelCell.Qdot() += heatSource0;

    const scalarField rho = thermo_->rho();
    const scalarField cp = thermo_->Cp();

    //- rhoCpCell
    volScalarField& rhoCpCell = fuelCell.rhoCp();

    const scalarField rhoCp = rho*cp;

    //- thermal conductivity
    volScalarField& kCell = fuelCell.k();
    const scalarField kappa = thermo_->kappa();

    rhoCpCell.rmap(rhoCp, cellMapIO_);
    rhoCpCell.correctBoundaryConditions();

    kCell.rmap(kappa, cellMapIO_);
    kCell.correctBoundaryConditions();
}


void Foam::regionTypes::solid::mapFromCell(fuelCellSystem& fuelCell)
{
    Info<< "Map " << name() << " from Cell" << nl << endl;

    volScalarField& he = thermo_->he();
    volScalarField& p = thermo_->p();

    volScalarField T = thermo_->T();

    forAll(T, cellI)
    {
        T[cellI] = fuelCell.T()[cellMapIO_[cellI]];
    }

    he = thermo_->he(p, T).ref();
}


// ************************************************************************* //
