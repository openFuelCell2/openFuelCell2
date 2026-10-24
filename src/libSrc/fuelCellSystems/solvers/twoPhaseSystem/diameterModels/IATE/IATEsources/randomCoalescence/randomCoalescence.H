/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by the original author
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::diameterModels::IATEsources::randomCoalescence

Description
    Interfacial-area sink from random bubble collisions and coalescence.

SourceFiles
    randomCoalescence.C
\*---------------------------------------------------------------------------*/

#ifndef randomCoalescence_H
#define randomCoalescence_H

#include "IATEsource.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diameterModels
{
namespace IATEsources
{

/*---------------------------------------------------------------------------*\
                           Class randomCoalescence Declaration
\*---------------------------------------------------------------------------*/

class randomCoalescence
:
    public IATEsource
{
    // Private data

        //- Random-coalescence model coefficient.
        dimensionedScalar Crc_;
        //- Source-model coefficient.
        dimensionedScalar C_;
        //- Maximum phase fraction used by the source model.
        dimensionedScalar alphaMax_;


public:
    //- Runtime type information
    TypeName("randomCoalescence");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        randomCoalescence(const IATE& iate, const dictionary& dict);

    //- Destructor
    virtual ~randomCoalescence()
    {
    }

    // Member Functions

        //- Return the source matrix for the transported field.
        virtual tmp<fvScalarMatrix>
        R(const volScalarField& alphai, volScalarField& kappai) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace IATEsources
} // End namespace diameterModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
