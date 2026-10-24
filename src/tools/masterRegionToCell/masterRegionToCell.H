/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::masterRegionToCell

Description
    Select sub-mesh cells belonging to matching cellZones on the main mesh.
    Uses cellRegionAddressing to translate main-mesh labels into local cells.

Usage
    Use the masterRegionToCell topoSet source on a prepared sub-mesh.
    Load libmasterRegionToCell and retain its cellRegionAddressing file.

SourceFiles
    masterRegionToCell.C

\*---------------------------------------------------------------------------*/

#ifndef masterRegionToCell_H
#define masterRegionToCell_H

#include "topoSetSource.H"
#include "wordRe.H"
#include "IOdictionary.H"
#include "labelIOList.H"
#include "Map.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class masterRegionToCell Declaration
\*---------------------------------------------------------------------------*/

class masterRegionToCell
:
    public topoSetSource
{

    // Private data

        //- Add usage string
        static addToUsageTable usage_;

        //- Stored sub-mesh-to-main cell labels.
        labelIOList cellMapIO_;

        //- Main-to-local sub-mesh cell lookup.
        Map<label> cellMap_;

        //- Name/regular expression of cellZone
        wordRe zoneName_;


    // Private Member Functions

        //- Combine the selected cells with the requested topoSet action.
        void combine(topoSet& set, const bool add) const;


public:
    //- Runtime type information
    TypeName("masterRegionToCell");

    // Constructors

        //- Construct from components
        masterRegionToCell(const polyMesh& mesh, const word& zoneName);

        //- Construct from dictionary
        masterRegionToCell(const polyMesh& mesh, const dictionary& dict);

        //- Construct from Istream
        masterRegionToCell(const polyMesh& mesh, Istream&);


    //- Destructor
    virtual ~masterRegionToCell();

    // Member Functions

        //- Return the supported topoSet category for this source.
        virtual sourceType setType() const
        {
            return CELLSETSOURCE;
        }

        //- Apply the selected cells to the target topoSet.
        virtual void
        applyToSet(const topoSetSource::setAction action, topoSet&) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
