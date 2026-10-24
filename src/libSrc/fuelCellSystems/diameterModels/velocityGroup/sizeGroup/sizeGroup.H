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
    Foam::diameterModels::sizeGroup

Description
    Representative particle size and volume fraction belonging to a
    dispersed-phase velocity group.

SourceFiles
    sizeGroup.C
\*---------------------------------------------------------------------------*/

#ifndef sizeGroup_H
#define sizeGroup_H

#include "dictionaryEntry.H"
#include "velocityGroup.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diameterModels
{

/*---------------------------------------------------------------------------*\
                          Class sizeGroup Declaration
\*---------------------------------------------------------------------------*/

class sizeGroup
:
    public volScalarField
{
    // Private data

        //- Phase this  sizeGroup belongs to
        const phaseModel& phase_;

        //- VelocityGroup this sizeGroup belongs to
        const velocityGroup& velocityGroup_;

        //- Representative diameter of the sizeGroup
        const dimensionedScalar d_;

        //- Representative volume of the sizeGroup
        const dimensionedScalar x_;

        //- Initial value and value at boundaries
        const scalar value_;


public:
    // Constructors

        //- Construct the model from field data and dictionary settings.
        sizeGroup
        (
            const word& name,
            const dictionary& dict,
            const phaseModel& phase,
            const velocityGroup& velocityGroup,
            const fvMesh& mesh
        );

        //- Return clone
        autoPtr<sizeGroup> clone() const;

        //- Return a pointer to a new sizeGroup created on freestore
        //  from Istream
        class iNew
        {
                //- Phase associated with this model.
                const phaseModel& phase_;
                //- Velocity group owning this representative particle size.
                const velocityGroup& velocityGroup_;

        public:
                //- Construct a stream factory bound to its owning model.
                iNew
                (
                    const phaseModel& phase,
                    const velocityGroup& velocityGroup
                )
                :
                    phase_(phase),
                    velocityGroup_(velocityGroup)
                {
                }

                //- Construct the selected model from stream data.
                autoPtr<sizeGroup> operator()(Istream& is) const
                {
                    dictionaryEntry ent(dictionary::null, is);
                    return autoPtr<sizeGroup>
                    (
                        new sizeGroup
                        (
                            ent.keyword(),
                            ent,
                            phase_,
                            velocityGroup_,
                            phase_.mesh()
                        )
                    );
                }
        };

    //- Destructor
    virtual ~sizeGroup();


    // Member Functions

        //- Return the group or model dictionary keyword.
        inline const word& keyword() const;

        //- Return const-reference to the phase
        inline const phaseModel& phase() const;

        //- Return const-reference to the velocityGroup
        inline const velocityGroup& VelocityGroup() const;

        //- Return representative diameter of the sizeGroup
        inline const dimensionedScalar& d() const;

        //- Return representative volume of the sizeGroup
        inline const dimensionedScalar& x() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diameterModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "sizeGroupI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
