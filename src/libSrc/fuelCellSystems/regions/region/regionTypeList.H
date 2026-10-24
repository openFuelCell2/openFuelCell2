/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionTypeList

Description
    Owns the fluid, solid and electric sub-meshes declared in
    constant/regionProperties and dispatches their ordered correction, solve
    and mapping operations.

Usage
    Declare region names in the main constant/regionProperties.
    Associated main/sub-mesh cells must occupy the same MPI rank;
    use the coupled case partition workflow rather than independent
    sub-mesh partitions.

SourceFiles
    regionTypeList.C
\*---------------------------------------------------------------------------*/

#ifndef regionTypeList_H
#define regionTypeList_H

#include "fvMesh.H"
#include "dictionary.H"
#include "regionProperties.H"
#include "regionType.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of friend functions and operators
class fuelCellSystem;

/*---------------------------------------------------------------------------*\
                      Class regionTypeList Declaration
\*---------------------------------------------------------------------------*/

class regionTypeList
:
    public PtrList<regionType>
{
private:
    // Private Member Functions

        //- Disallow default bitwise copy construct
        regionTypeList(const regionTypeList&);

        //- Disallow default bitwise assignment
        void operator=(const regionTypeList&);


protected:
    // Protected data

        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Declared sub-mesh names grouped by their regional model type.
        regionProperties region_;


public:
        //- Constructor
        regionTypeList(const fvMesh& mesh);

    //- Destructor
    ~regionTypeList();

    // Member Functions

        //- Return active status
        bool active(const bool active = false) const;

        //- Reset the source list
        void reset(const regionProperties& region);

        //- Update the model using the current fields and coefficients.
        void correct();

        //- Update the reciprocal local time-step field.
        void setRDeltaT();

        //- Solve the equations owned by this model or sub-mesh.
        void solve();

        //- Solve only electric regions
        void solveElectric();

        //- Refresh reaction sources at the final potentials, then resolve
        //  each pathway's conductive current where requested
        void finalizeReactionCurrents();

        //- Map sub-mesh contributions onto the main mesh.
        void mapToCell(fuelCellSystem&);

        //- Map main-mesh temperature into the sub-mesh fields.
        void mapFromCell(fuelCellSystem&);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
