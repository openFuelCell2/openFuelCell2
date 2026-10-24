/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "masterRegionToCell.H"
#include "fvMesh.H"
#include "polyMesh.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
defineTypeNameAndDebug(masterRegionToCell, 0);
addToRunTimeSelectionTable(topoSetSource, masterRegionToCell, word);
addToRunTimeSelectionTable(topoSetSource, masterRegionToCell, istream);
}

Foam::topoSetSource::addToUsageTable Foam::masterRegionToCell::usage_
(
    masterRegionToCell::typeName,
    "\n    Usage: masterRegionToCell zone\n\n"
    "    Select all cells in the cellZone."
    " Note:accepts wildcards for zone.\n\n"
);

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::masterRegionToCell::combine(topoSet& set, const bool add) const
{
    bool hasMatched = false;

    fvMesh mesh
    (
        Foam::IOobject
        (
            Foam::fvMesh::defaultRegion,
            mesh_.time().timeName(),
            mesh_.time(),
            Foam::IOobject::MUST_READ
        )
    );

    forAll(mesh.cellZones(), i)
    {
        const cellZone& zone = mesh.cellZones()[i];

        if (zoneName_.match(zone.name()))
        {
            const labelList& cellLabels = mesh.cellZones()[i];

            Info<< "    Found matching zone " << zone.name() << " with "
                << cellLabels.size() << " cells." << endl;

            hasMatched = true;

            forAll(cellLabels, i)
            {
                // Only do active cells
                if (cellLabels[i] < mesh.nCells())
                {
                    if (cellMap_.found(cellLabels[i]))
                    {
                        addOrDelete(set, cellMap_[cellLabels[i]], add);
                    }
                }
            }
        }
    }

    if (!hasMatched)
    {
        WarningInFunction << "Cannot find any cellZone named " << zoneName_
            << endl
            << "Valid names are " << mesh.cellZones().names()
            << endl;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::masterRegionToCell::masterRegionToCell
(
    const polyMesh& mesh,
    const word& zoneName
)
:
    topoSetSource(mesh),
    cellMapIO_
    (
        IOobject
        (
            "cellRegionAddressing",
            mesh.time().findInstance(mesh.meshDir(), "faces"),
            polyMesh::meshSubDir,
            mesh,
            IOobject::MUST_READ
        )
    ),
    zoneName_(zoneName)
{
    forAll(cellMapIO_, i)
    {
        cellMap_.insert(cellMapIO_[i], i);
    }
}


Foam::masterRegionToCell::masterRegionToCell
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    masterRegionToCell(mesh, dict.lookup("name"))
{
}


Foam::masterRegionToCell::masterRegionToCell(const polyMesh& mesh, Istream& is)
:
    masterRegionToCell(mesh, word(checkIs(is)))
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::masterRegionToCell::~masterRegionToCell()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::masterRegionToCell::applyToSet
(
    const topoSetSource::setAction action,
    topoSet& set
) const
{
    if ((action == topoSetSource::NEW) || (action == topoSetSource::ADD))
    {
        Info<< "    Adding all cells of cellZone " << zoneName_ << " ..."
            << endl;

        combine(set, true);
    }
    else if (action == topoSetSource::DELETE)
    {
        Info<< "    Removing all cells of cellZone " << zoneName_ << " ..."
            << endl;

        combine(set, false);
    }
}


// ************************************************************************* //
