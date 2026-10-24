/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Application
    decomposePar IDs

Description
    Generate the cellIDs for mesh decomposition (manual) in parallel simulations.

    With -allRegions -fromParent, read the native main-mesh cellDecomposition
    written by decomposePar -cellDist and map it to every region through
    cellRegionAddressing. Sub-meshes inherit processor assignments exactly.
    The legacy coordinate-based XY mode remains available without -fromParent.

       1     2          .....         nx-1    nx
    -----------------------------------------------
    '     '     '       .....       '       '     ' 1
    '---------------------------------------------'
    '     '     '       .....       '       '     ' 2
    '---------------------------------------------'
    '     '     '       .....       '       '     ' .
    '---------------------------------------------'
    '     '     '       .....       '       '     ' ny-1
    '---------------------------------------------'
    '     '     '       .....       '       '     ' ny
    '---------------------------------------------'

    Corresponding cells on overlapping meshes must remain on the same MPI
    rank. The coordinate-based mode divides the domain into nx*ny blocks;
    the inherited mode supports the main mesh's native partitioning method.

Usage
    First run decomposePar -cellDist on the main mesh. Then run
    decomposeParID -allRegions -fromParent to write consistent cellID lists.
    Each sub-mesh requires constant/<region>/polyMesh/cellRegionAddressing.

SourceFiles
    decomposeParID.C

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "fvMesh.H"
#include "volFields.H"
#include "regionProperties.H"
#include "mathematicalConstants.H"
#include "boundBox.H"

using namespace Foam;
using namespace Foam::constant::mathematical;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char* argv[])
{
    argList::addBoolOption
    (
        "allRegions",
        "Partition the parent mesh once and map IDs to all declared regions"
    );
    argList::addBoolOption
    (
        "fromParent",
        "With -allRegions, inherit cellDecomposition written by decomposePar -cellDist"
    );
    argList::addOption
    (
        "coordinate",
        "(pointA(min) pointB(max))",
        "Decompose the mesh(block, cube) between <pointA> and <pointB> "
        "- eg, '( (-1 -1 0) (1 1 0) )'"
    );

#include "addRegionOption.H"
#include "setRootCase.H"
#include "createTime.H"

    const bool fromParent = args.found("fromParent");
    if (fromParent && (!args.found("allRegions") || args.found("coordinate")))
    {
        FatalErrorInFunction
            << "-fromParent requires -allRegions and cannot use -coordinate"
            << exit(FatalError);
    }

    label nx = 1, ny = 1;
    if (!fromParent)
    {
        IOdictionary cellProperties
        (
            IOobject
            (
                "cellProperties",
                runTime.constant(),
                runTime,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );
        nx = cellProperties.get<label>("nx");
        ny = cellProperties.get<label>("ny");
    }

    if (nx < 1 || ny < 1)
    {
        FatalErrorInFunction << "nx and ny must be positive"
            << exit(FatalError);
    }

    // Processor assignments on the main mesh, reused without repartitioning.
    labelList parentIDs;

    // Visit the main mesh before its sub-meshes so its IDs are available.
    wordList regionNames;
    if (args.found("allRegions"))
    {
        const wordList children(regionProperties(runTime).names());
        regionNames.setSize(children.size() + 1);
        regionNames[0] = fvMesh::defaultRegion;
        forAll(children, i)
        {
            regionNames[i + 1] = children[i];
        }

        Info<< "Decomposing all regions in regionProperties" << nl << "    "
            << flatOutput(regionNames) << nl << endl;
    }
    else
    {
        regionNames.resize(1);
        regionNames.first()
            = args.getOrDefault<word>("region", fvMesh::defaultRegion);
    }

    forAll(regionNames, regioni)
    {

        Foam::word regionName = regionNames[regioni];

        Foam::fvMesh mesh
        (
            Foam::IOobject
            (
                regionName,
                runTime.timeName(),
                runTime,
                Foam::IOobject::MUST_READ
            )
        );

        labelIOList meshCellID
        (
            IOobject
            (
                "cellID",
                mesh.facesInstance(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            labelList(mesh.nCells(), 1)
        );

        const bool doDecomposeBlock = args.found("coordinate");

        if (args.found("allRegions") && regioni > 0)
        {
            // Direct sub-mesh-to-main cell indices, not processor addressing.
            const labelIOList addressing
            (
                IOobject
                (
                    "cellRegionAddressing",
                    mesh.facesInstance(),
                    polyMesh::meshSubDir,
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            if (addressing.size() != mesh.nCells())
            {
                FatalErrorInFunction << "Invalid addressing size for "
                    << regionName << exit(FatalError);
            }
            forAll(meshCellID, cellI)
            {
                const label parentCell = addressing[cellI];
                if (parentCell < 0 || parentCell >= parentIDs.size())
                {
                    FatalErrorInFunction << "Invalid parent cell " << parentCell
                        << " in " << regionName
                        << exit(FatalError);
                }
                meshCellID[cellI] = parentIDs[parentCell];
            }
            meshCellID.write();
            Info<< "Mapped parent processor IDs to " << regionName << nl;
            continue;
        }

        if (fromParent)
        {
            const labelIOList decomposition
            (
                IOobject
                (
                    "cellDecomposition",
                    mesh.facesInstance(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            const IOdictionary decompositionDict
            (
                IOobject
                (
                    "decomposeParDict",
                    runTime.system(),
                    runTime,
                    IOobject::MUST_READ,
                    IOobject::NO_WRITE
                )
            );
            const label nDomains
                = decompositionDict.get<label>("numberOfSubdomains");
            if (decomposition.size() != mesh.nCells())
            {
                FatalErrorInFunction
                    << "Parent decomposition size does not match mesh"
                    << exit(FatalError);
            }
            forAll(decomposition, cellI)
            {
                if
                (
                    decomposition[cellI] < 0
                 || decomposition[cellI] >= nDomains
                )
                {
                    FatalErrorInFunction
                        << "Invalid processor ID at parent cell " << cellI
                        << exit(FatalError);
                }
                meshCellID[cellI] = decomposition[cellI];
            }
            parentIDs = meshCellID;
            meshCellID.write();
            Info<< "Inherited native parent decomposition for " << nDomains
                << " processors" << nl;
            continue;
        }

        // Bounds for the optional coordinate-based XY partition.
        Pair<vector> c1c2(mesh.bounds().min(), mesh.bounds().max());
        if (doDecomposeBlock)
        {
            c1c2 = Pair<vector>(args.lookup("coordinate")());
        }

        // Zero-based processor-block indices in each partitioned direction.
        label NpX(0), NpY(0);

        scalar lengthX = mag(c1c2[0][0] - c1c2[1][0]);
        scalar lengthY = mag(c1c2[0][1] - c1c2[1][1]);

        scalar smallX = min(c1c2[0][0], c1c2[1][0]);
        scalar smallY = min(c1c2[0][1], c1c2[1][1]);

        if ((nx > 1 && lengthX <= SMALL) || (ny > 1 && lengthY <= SMALL))
        {
            FatalErrorInFunction << "Cannot partition a zero-width direction"
                << exit(FatalError);
        }

        forAll(meshCellID, cellI)
        {
            scalar cx = mesh.C()[cellI].component(0);
            scalar cy = mesh.C()[cellI].component(1);

            NpX = nx == 1 ? 0 : label((cx - smallX)/lengthX*nx);
            NpY = ny == 1 ? 0 : label((cy - smallY)/lengthY*ny);

            NpX = min(NpX, nx - 1);
            NpY = min(NpY, ny - 1);

            NpX = max(NpX, 0);
            NpY = max(NpY, 0);

            meshCellID[cellI] = nx*NpY + NpX;
        }

        // Set the precision of the points data to 10
        IOstream::defaultPrecision(max(10u, IOstream::defaultPrecision()));

        Info<< "Writing cellID into directory " << meshCellID.path() << nl
            << endl;
        meshCellID.write();
        if (args.found("allRegions") && regioni == 0)
        {
            parentIDs = meshCellID;
        }
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
