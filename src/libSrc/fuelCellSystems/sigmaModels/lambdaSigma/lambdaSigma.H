/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::sigmaModels::lambdaSigma

Description
    Membrane electrical conductivity evaluated from local water content and
    temperature.

SourceFiles
    lambdaSigma.C
\*---------------------------------------------------------------------------*/

#ifndef lambdaSigma_H
#define lambdaSigma_H

#include "sigmaModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{

/*---------------------------------------------------------------------------*\
                           Class lambdaSigma Declaration
\*---------------------------------------------------------------------------*/

class lambdaSigma
:
    public sigmaModel
{
    // Private data

        //- The field name
        word lambdaName_;

        //- temperature name
        word TName_;

        //- is catalyst
        Switch catalyst_;

        //- correct factor
        scalar corr_;


public:
    //- Runtime type information
    TypeName("lambdaSigma");


    // Constructors

        //- Construct from components
        lambdaSigma(const fvMesh& mesh, const dictionary& sigmaDictionary);


    //- Destructor
    virtual ~lambdaSigma();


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
