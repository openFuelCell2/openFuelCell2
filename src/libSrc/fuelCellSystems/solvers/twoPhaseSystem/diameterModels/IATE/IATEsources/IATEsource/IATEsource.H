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
    Foam::diameterModels::IATEsource

Description
    Runtime-selected source interface for the interfacial-area transport
    equation.

SourceFiles
    IATEsource.C
\*---------------------------------------------------------------------------*/

#ifndef IATEsource_H
#define IATEsource_H

#include "IATE.H"
#include "twoPhaseSystem.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diameterModels
{

/*---------------------------------------------------------------------------*\
                           Class IATEsource Declaration
\*---------------------------------------------------------------------------*/

class IATEsource
{

protected:
    // Protected data

        //- Reference to the IATE this source applies to
        const IATE& iate_;


public:
    //- Runtime type information
    TypeName("IATEsource");


    // Declare run-time constructor selection table

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        IATEsource,
        dictionary,
        (const IATE& iate, const dictionary& dict),
        (iate, dict)
    );

        //- Class used for the read-construction of
        //  PtrLists of IATE sources
        class iNew
        {
                //- Interfacial-area transport model owning this source.
                const IATE& iate_;

        public:
                //- Construct a stream factory bound to its owning model.
                iNew(const IATE& iate)
                :
                    iate_(iate)
                {
                }

                //- Construct the selected model from stream data.
                autoPtr<IATEsource> operator()(Istream& is) const
                {
                    word type(is);
                    dictionary dict(is);
                    return IATEsource::New(type, iate_, dict);
                }
        };

    // Constructors

        //- Construct from the supplied model or field components.
        IATEsource(const IATE& iate)
        :
            iate_(iate)
        {
        }

        //- Copy the patch field with the supplied internal-field reference.
        autoPtr<IATEsource> clone() const
        {
            NotImplemented;
            return autoPtr<IATEsource>(nullptr);
        }

    // Selectors

        //- Select and construct the model from its configuration.
        static autoPtr<IATEsource>
        New
        (
            const word& type,
            const IATE& iate,
            const dictionary& dict
        );

    //- Destructor
    virtual ~IATEsource()
    {
    }

    // Member Functions

        //- Return the phase associated with this source model.
        const phaseModel& phase() const
        {
            return iate_.phase();
        }

        //- Return the two-phase fluid system owning this IATE source.
        const twoPhaseSystem& fluid() const
        {
            return refCast<const twoPhaseSystem>(iate_.phase().fluid());
        }

        //- Return the other phase associated with this pair or system.
        const phaseModel& otherPhase() const
        {
            return fluid().otherPhase(phase());
        }

        //- Return the phase or main-mesh face-flux field.
        scalar phi() const
        {
            return 1.0/(36*constant::mathematical::pi);
        }

        //- Return the bubble relative velocity
        tmp<volScalarField> Ur() const;

        //- Return the bubble turbulent velocity
        tmp<volScalarField> Ut() const;

        //- Return the bubble Reynolds number
        tmp<volScalarField> Re() const;

        //- Return the bubble drag coefficient
        tmp<volScalarField> CD() const;

        //- Return the bubble Morton number
        tmp<volScalarField> Mo() const;

        //- Return the bubble Eotvos number
        tmp<volScalarField> Eo() const;

        //- Return the bubble Webber number
        tmp<volScalarField> We() const;

        //- Return the source matrix for the transported field.
        virtual tmp<fvScalarMatrix>
        R(const volScalarField& alphai, volScalarField& kappai) const = 0;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diameterModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
