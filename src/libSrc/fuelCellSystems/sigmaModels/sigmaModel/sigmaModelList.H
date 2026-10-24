/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::sigmaModelList

Description
    List container for sigma models

SourceFiles
    sigmaModelList.C
\*---------------------------------------------------------------------------*/

#ifndef sigmaModelList_H
#define sigmaModelList_H

#include "fvMesh.H"
#include "dictionary.H"
#include "sigmaModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// Forward declaration of friend functions and operators
class sigmaModelList;

/*---------------------------------------------------------------------------*\
                      Class sigmaModelList Declaration
\*---------------------------------------------------------------------------*/

class sigmaModelList
:
    public PtrList<sigmaModel>
{
private:
    // Private Member Functions

        //- Disallow default bitwise copy construct
        sigmaModelList(const sigmaModelList&);

        //- Disallow default bitwise assignment
        void operator=(const sigmaModelList&);


protected:
    // Protected data

        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Regional or model configuration dictionary.
        const dictionary dict_;


public:
        //- Constructor
        sigmaModelList(const fvMesh& mesh);

        //- Constructor
        sigmaModelList(const fvMesh& mesh, const dictionary& dict);

    //- Destructor
    ~sigmaModelList();

    // Member Functions

        //- Return active status
        bool active(const bool active = false) const;

        //- Reset the source list
        void reset(const dictionary& dict);

        //- Update the model using the current fields and coefficients.
        void correct(volScalarField& sigmaField);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
