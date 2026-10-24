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
    Foam::diameterModels::IATEsources::turbulentBreakUp

Description
    Interfacial-area source from turbulence-induced bubble break-up.

SourceFiles
    turbulentBreakUp.C
\*---------------------------------------------------------------------------*/

#ifndef turbulentBreakUp_H
#define turbulentBreakUp_H

#include "IATEsource.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diameterModels
{
namespace IATEsources
{

/*---------------------------------------------------------------------------*\
                           Class turbulentBreakUp Declaration
\*---------------------------------------------------------------------------*/

class turbulentBreakUp
:
    public IATEsource
{
    // Private data

        //- Turbulent break-up source coefficient.
        dimensionedScalar Cti_;
        //- Critical Weber number for turbulent bubble break-up.
        dimensionedScalar WeCr_;


public:
    //- Runtime type information
    TypeName("turbulentBreakUp");

    // Constructors

        //- Construct the model from field data and dictionary settings.
        turbulentBreakUp(const IATE& iate, const dictionary& dict);

    //- Destructor
    virtual ~turbulentBreakUp()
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
