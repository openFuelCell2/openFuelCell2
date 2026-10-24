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
    Foam::diameterModels::coalescenceModel

Description
    Base class for coalescence models.

SourceFiles
    coalescenceModel.C

\*---------------------------------------------------------------------------*/

#ifndef coalescenceModel_H
#define coalescenceModel_H

#include "populationBalanceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace diameterModels
{

/*---------------------------------------------------------------------------*\
                      Class coalescenceModel Declaration
\*---------------------------------------------------------------------------*/

class coalescenceModel
{
protected:
    // Protected data

        //- Reference to the populationBalanceModel
        const populationBalanceModel& popBal_;


public:
    //- Runtime type information
    TypeName("coalescenceModel");


    // Declare run-time constructor selection table

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        coalescenceModel,
        dictionary,
        (const populationBalanceModel& popBal, const dictionary& dict),
        (popBal, dict)
    );

        //- Class used for the read-construction of
        //  PtrLists of coalescence models
        class iNew
        {
                //- Population-balance model owning this sub-model or stream factory.
                const populationBalanceModel& popBal_;

        public:
                //- Construct a stream factory bound to its owning model.
                iNew(const populationBalanceModel& popBal)
                :
                    popBal_(popBal)
                {
                }

                //- Construct the selected model from stream data.
                autoPtr<coalescenceModel> operator()(Istream& is) const
                {
                    word type(is);
                    dictionary dict(is);
                    return coalescenceModel::New(type, popBal_, dict);
                }
        };

        // Constructor

        //- Construct the model from field data and dictionary settings.
        coalescenceModel
        (
            const populationBalanceModel& popBal,
            const dictionary& dict
        );

        //- Copy the patch field with the supplied internal-field reference.
        autoPtr<coalescenceModel> clone() const
        {
            NotImplemented;
            return autoPtr<coalescenceModel>(nullptr);
        }

        // Selector

        //- Select and construct the model from its configuration.
        static autoPtr<coalescenceModel>
        New
        (
            const word& type,
            const populationBalanceModel& popBal,
            const dictionary& dict
        );

    //- Destructor
    virtual ~coalescenceModel()
    {
    }

    // Member Functions

        //- Correct diameter independent expressions
        virtual void correct();

        //- Add to coalescenceRate
        virtual void addToCoalescenceRate
        (
            volScalarField& coalescenceRate,
            const label i,
            const label j
        ) = 0;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace diameterModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
