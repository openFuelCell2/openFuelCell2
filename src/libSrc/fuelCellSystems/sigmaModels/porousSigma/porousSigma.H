/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::sigmaModels::porousSigma

Description
    Effective porous electrical conductivity using the configured
    conductive-material fractions and porosity.

SourceFiles
    porousSigma.C
\*---------------------------------------------------------------------------*/

#ifndef porousSigma_H
#define porousSigma_H

#include "sigmaModel.H"
#include "List.H"
#include "hashedWordList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{

/*---------------------------------------------------------------------------*\
                           Class porousSigma Declaration
\*---------------------------------------------------------------------------*/

class porousSigma
:
    public sigmaModel
{
    // Private data

        //- porosity
        scalar porosity_;

        //- sigma
        scalar sigma_;

        //- catalyst
        bool catalyst_;

public:
    //- Runtime type information
    TypeName("porousSigma");


    // Constructors

        //- Construct from components
        porousSigma(const fvMesh& mesh, const dictionary& sigmaDictionary);


    //- Destructor
    virtual ~porousSigma();


    // Member Functions

        //- Return the sigma field
        virtual void correct(volScalarField& sigmaField) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace sigmaModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
