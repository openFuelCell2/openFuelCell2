/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::sigmaModels::constantSigma

Description
    Prescribed electrical conductivity in the selected electric cellZone.

SourceFiles
    constantSigma.C
\*---------------------------------------------------------------------------*/

#ifndef constantSigma_H
#define constantSigma_H

#include "sigmaModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{

/*---------------------------------------------------------------------------*\
                           Class constantSigma Declaration
\*---------------------------------------------------------------------------*/

class constantSigma
:
    public sigmaModel
{
    // Private data

        //- The constant sigma of the region
        dimensionedScalar sigma_;


public:
    //- Runtime type information
    TypeName("constantSigma");


    // Constructors

        //- Construct from components
        constantSigma(const fvMesh& mesh, const dictionary& sigmaDictionary);


    //- Destructor
    virtual ~constantSigma();


    // Member Functions

        //- Return the sigma as a field
        virtual void correct(volScalarField& sigmaField) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace sigmaModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
