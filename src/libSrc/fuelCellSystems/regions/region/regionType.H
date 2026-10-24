/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionType

Description
    Base named sub-mesh with local main/sub-mesh addressing and regional
    model settings.

SourceFiles
    regionType.C
\*---------------------------------------------------------------------------*/

#ifndef regionType_H
#define regionType_H

#include "IOdictionary.H"
#include "dimensionedScalar.H"
#include "volFields.H"
#include "fvMesh.H"
#include "Map.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fuelCellSystem;

/*---------------------------------------------------------------------------*\
                           Class regionType Declaration
\*---------------------------------------------------------------------------*/

class regionType
:
    public fvMesh
{
    // Private functions

        //- Locate this sub-mesh's model dictionary.
        IOobject createIOobject(const fvMesh&) const;

protected:
        //- Main thermal mesh used for local sub-mesh addressing.
        const fvMesh& mesh_;

        //- Regional or model configuration dictionary.
        const IOdictionary dict_;

        //- Stored one-based signed sub-mesh-to-main face addressing.
        labelIOList faceRegionAddressingIO_;

        //- Stored sub-mesh-to-main cell indices.
        labelIOList cellMapIO_;

        //- Stored sub-mesh-to-main boundary-patch indices.
        labelIOList patchesMapIO_;

        //- Zero-based sub-mesh-to-main face indices.
        labelList faceMap_;

        //- Signed orientation of each face relative to the main mesh.
        scalarField faceMask_;

        //- Main-to-local sub-mesh face lookup on this MPI rank.
        Map<label> faceRegionAddressing_;

        //- Main-to-local sub-mesh cell lookup on this MPI rank.
        Map<label> cellMap_;

        //- Main-to-local sub-mesh boundary-patch lookup.
        Map<label> patchesMap_;

public:
    //- Runtime type information
    TypeName("regionType");

    // Declare runtime construction

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        regionType,
        dictionary,
        (const fvMesh& mesh, const word& name),
        (mesh, name)
    );

    // Constructors
        //- Construct from the supplied model or field components.
        regionType(const fvMesh& mesh, const word& name);

    //- Destructor
    virtual ~regionType();

    // Selectors
        //- Select and construct the model from its configuration.
        static autoPtr<regionType>
        New
        (
            const fvMesh& mesh,
            const word& name,
            const word& modelType
        );

    // Member Functions

        //- Dictionary name
        static const word dictName;

        //- This dictionary
        const dictionary& dict() const
        {
            return dict_;
        }

        //- Return stored signed sub-mesh-to-main face addressing.
        const labelList& faceRegionAddressingIO() const
        {
            return faceRegionAddressingIO_;
        }

        //- Return the main-to-local face-addressing lookup.
        const Map<label>& faceRegionAddressing() const
        {
            return faceRegionAddressing_;
        }

        //- Return zero-based sub-mesh-to-main face indices.
        const labelList& faceMap() const
        {
            return faceMap_;
        }

        //- Return face-orientation signs relative to the main mesh.
        const scalarField& faceMask() const
        {
            return faceMask_;
        }

        //- Return stored sub-mesh-to-main cell addressing.
        const labelList& cellMapIO() const
        {
            return cellMapIO_;
        }

        //- Return the main-to-local cell lookup on this MPI rank.
        const Map<label>& cellMap() const
        {
            return cellMap_;
        }

        //- Return stored sub-mesh-to-main patch addressing.
        const labelList& patchesMapIO() const
        {
            return patchesMapIO_;
        }

        //- Return the main-to-local boundary-patch lookup.
        const Map<label>& patchesMap() const
        {
            return patchesMap_;
        }

        //- Report whether this sub-mesh participates in the current calculation.
        virtual bool active() const
        {
            return true;
        }

        //- Update the model using the current fields and coefficients.
        virtual void correct() = 0;

        //- Update the reciprocal local time-step field.
        virtual void setRDeltaT() = 0;

        using fvMesh::solve;

        //- Solve the equations owned by this model or sub-mesh.
        virtual void solve() = 0;

        //- Map sub-mesh contributions onto the main mesh.
        virtual void mapToCell(fuelCellSystem&) = 0;

        //- Map main-mesh temperature into the sub-mesh fields.
        virtual void mapFromCell(fuelCellSystem&) = 0;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
