/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::sigmaModels::generalSigma

Description
    Temperature-dependent electrical conductivity with the configured
    material/percolation correction.

SourceFiles
    generalSigma.C
\*---------------------------------------------------------------------------*/

#ifndef generalSigma_H
#define generalSigma_H

#include "sigmaModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace sigmaModels
{

/*---------------------------------------------------------------------------*\
                           Class generalSigma Declaration
\*---------------------------------------------------------------------------*/

class generalSigma
:
    public sigmaModel
{
    // Private data

        //- a, b, c, d
        //- sigma = a + b*T + c*exp(-d/T)
        scalar a_;
        //- Coefficient b in the configured material law.
        scalar b_;
        //- Coefficient c in the configured material law.
        scalar c_;
        //- Coefficient d in the configured material law.
        scalar d_;

        //- temperature name
        word TName_;

        //- Porosity
        scalar por_;

        //- Volume fraction
        scalar phi_;

        //- Coordinate number
        scalar Zii_;

    // Private function

        //- P value
        scalar probablity() const;

        //- Conductivity (S/m)
        tmp<volScalarField> sigma() const;


public:
    //- Runtime type information
    TypeName("generalSigma");


    // Constructors

        //- Construct from components
        generalSigma(const fvMesh& mesh, const dictionary& sigmaDictionary);


    //- Destructor
    virtual ~generalSigma();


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
