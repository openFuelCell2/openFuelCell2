/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "fuelCellSystem.H"
#include "phaseSystem.H"
#include "HashPtrTable.H"
#include "patchToPatchInterpolation.H"
#include "regionTypeList.H"
#include "surfaceReactionModel.H"
#include "lithiumIonBattery.H"

// * * * * * * * * * * * * * * * Private functions * * * * * * * * * * * * * //

Foam::IOobject Foam::fuelCellSystem::createIOobject(const fvMesh& mesh) const
{
    IOobject io
    (
        "cellProperties",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    );

    if (io.typeHeaderOk<IOdictionary>(true))
    {
        Info<< "Get cell properties from " << io.name() << nl << endl;

        io.readOpt(IOobject::MUST_READ_IF_MODIFIED);
    }
    else
    {
        Info<< "No cell properties are provided... " << nl << endl;

        io.readOpt(IOobject::NO_READ);
    }

    return io;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fuelCellSystem::fuelCellSystem(const fvMesh& mesh)
:
    IOdictionary(createIOobject(mesh)),

    mesh_(mesh),

    T_
    (
        IOobject
        (
            "T",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),

    Qdot_(T_, dimEnergy/dimTime),

    dQdotdT_
    (
        IOobject
        (
            "dQdotdT",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            "zero",
            dimEnergy/dimVolume/dimTime/dimTemperature,
            0
        )
    ),

    k_
    (
        IOobject
        (
            "k",
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    ),

    contErrCp_
    (
        IOobject
        (
            "contErrCp",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            dimDensity/dimTime*dimSpecificHeatCapacity,
            Zero
        )
    ),

    Cp_
    (
        IOobject
        (
            "Cp",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimSpecificHeatCapacity, Zero)
    ),

    rhoCp_
    (
        IOobject
        (
            "rhoCp",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimDensity*dimSpecificHeatCapacity, Zero)
    ),

    rhoCpPhi_
    (
        IOobject
        (
            "rhoCpPhi",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar
        (
            dimVelocity*dimDensity*dimSpecificHeatCapacity*dimArea,
            Zero
        )
    ),

    phi_
    (
        IOobject
        (
            "phi",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimVelocity*dimArea, Zero)
    )
{
    Info<< nl << "Creating regions: " << endl;
    regions_.reset(new regionTypeList(mesh_));
    surfaceReaction_ = surfaceReactionModel::New(mesh_);
    if (found("battery"))
    {
        if (surfaceReaction_.valid())
        {
            FatalIOErrorInFunction(*this)
                << "Select either battery or surfaceElectroChemistry"
                << exit(FatalIOError);
        }
        battery_.reset(new lithiumIonBattery(mesh_, subDict("battery")));
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::fuelCellSystem::~fuelCellSystem()
{
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::fuelCellSystem::correct()
{
    regions_->correct();
    if (surfaceReaction_.valid())
    {
        surfaceReaction_->correct();
    }
}


void Foam::fuelCellSystem::setRDeltaT()
{
    regions_->setRDeltaT();
}


void Foam::fuelCellSystem::solve()
{
    regions_->solve();
    if (surfaceReaction_.valid())
    {
        surfaceReaction_->finalize();
    }
}


void Foam::fuelCellSystem::solve(const label nCouplingIter)
{
    if (battery_.valid())
    {
        battery_->solve(nCouplingIter);
        return;
    }

    if (surfaceReaction_.valid())
    {
        correct();
        solve();
        return;
    }

    for (label couplingIter = 0; couplingIter < nCouplingIter; ++couplingIter)
    {
        Info<< "\nElectrochemical coupling iteration " << couplingIter + 1
            << '/' << nCouplingIter << nl << endl;

        correct();

        // Solve flow/species once, then refresh only the electric fields.
        if (couplingIter == 0)
        {
            solve();
        }
        else
        {
            solveElectric();
        }
    }
    finalizeReactionCurrents();
}


void Foam::fuelCellSystem::solveElectric()
{
    regions_->solveElectric();
}


void Foam::fuelCellSystem::finalizeReactionCurrents()
{
    regions_->finalizeReactionCurrents();
}


void Foam::fuelCellSystem::mapToCell()
{
    //- T source, = 0

    Qdot_ *= 0.0;
    dQdotdT_ *= 0.0;

    Info<< "\nMap to cell \n" << endl;

    regions_->mapToCell(*this);
    if (surfaceReaction_.valid())
    {
        surfaceReaction_->addHeat(*this);
    }
}


void Foam::fuelCellSystem::mapFromCell()
{
    Info<< "\nMap from cell \n" << endl;

    regions_->mapFromCell(*this);
}


Foam::regionTypeList& Foam::fuelCellSystem::regions()
{
    return regions_();
}


// ************************************************************************* //
