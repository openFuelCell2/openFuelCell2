/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "regionType.H"
#include "fuelCellSystem.H"

namespace Foam
{
defineTypeNameAndDebug(regionType, 0);
defineRunTimeSelectionTable(regionType, dictionary);
}

// * * * * * * * * * * * * * * * * Static data  * * * * * * * * * * * * * * //

const Foam::word Foam::regionType::dictName("regionProperties");

// * * * * * * * * * * * * * * Private Functions * * * * * * * * * * * * * * //

Foam::IOobject Foam::regionType::createIOobject(const fvMesh& mesh) const
{
    IOobject io
    (
        dictName,
        mesh.time().constant(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE,
        false
    );

    if (io.typeHeaderOk<IOdictionary>(true))
    {
        Info<< "Get region properties from " << io.name() << nl << endl;

        io.readOpt(IOobject::MUST_READ_IF_MODIFIED);
    }
    else
    {
        Info<< "No regionProperties presented..." << nl << endl;

        io.readOpt(IOobject::NO_READ);
    }

    return io;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::regionType::regionType(const fvMesh& mesh, const word& regionName)
:
    fvMesh
    (
        IOobject
        (
            regionName,
            mesh.time().timeName(),
            mesh.time(),
            IOobject::MUST_READ
        )
    ),

    mesh_(mesh),

    dict_(createIOobject(*this)),

    faceRegionAddressingIO_
    (
        IOobject
        (
            "faceRegionAddressing",
            this->time().findInstance(this->meshDir(), "faces"),
            polyMesh::meshSubDir,
            *this,
            IOobject::MUST_READ
        )
    ),

    cellMapIO_
    (
        IOobject
        (
            "cellRegionAddressing",
            this->time().findInstance(this->meshDir(), "faces"),
            polyMesh::meshSubDir,
            *this,
            IOobject::MUST_READ
        )
    ),

    patchesMapIO_
    (
        IOobject
        (
            "boundaryRegionAddressing",
            this->time().findInstance(this->meshDir(), "faces"),
            polyMesh::meshSubDir,
            *this,
            IOobject::MUST_READ
        )
    ),

    faceMap_(faceRegionAddressingIO_.size(), 1),

    faceMask_(faceRegionAddressingIO_.size(), 1)
{

    forAll(faceRegionAddressingIO_, i)
    {
        faceRegionAddressing_.insert(faceRegionAddressingIO_[i], i);
    }

    forAll(cellMapIO_, i)
    {
        cellMap_.insert(cellMapIO_[i], i);
    }

    forAll(patchesMapIO_, i)
    {
        patchesMap_.insert(patchesMapIO_[i], i);
    }

    forAll(faceMap_, i)
    {
        faceMap_[i] = mag(faceRegionAddressingIO_[i]) - 1;
        faceMask_[i] = sign(faceRegionAddressingIO_[i]);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::regionType::~regionType()
{
}


// ************************************************************************* //
