/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::nernstModel

Description
    Runtime-selected electrode equilibrium-potential interface. Stores
    reaction stoichiometry and enthalpy/entropy changes. The selected model
    owns the equilibrium-potential and pressure convention.

SourceFiles
    nernstModel.C
\*---------------------------------------------------------------------------*/

#ifndef nernstModel_H
#define nernstModel_H

#include "dictionary.H"
#include "dimensionedScalar.H"
#include "HashTable.H"
#include "volFields.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class phaseModel;

/*---------------------------------------------------------------------------*\
                           Class nernstModel Declaration
\*---------------------------------------------------------------------------*/
class nernstModel
{
        //- Local equilibrium electrode potential [V].
        volScalarField nernst_;

        //- Equilibrium-potential model settings.
        const dictionary& dict_;

        //- Signed reaction stoichiometry, including the electron coefficient.
        HashTable<scalar> rxnList_;

        //- Molar reaction enthalpy [J/mol].
        scalarField deltaH_;

        //- Molar reaction entropy [J/(mol K)].
        scalarField deltaS_;

        //- Minimum composition used in reaction-quotient evaluation.
        scalar residualY_;

public:
    //- Runtime type information
    ClassName("nernstModel");

    // Declare runtime construction

    //- Declare constructors available through runtime model selection.
    declareRunTimeSelectionTable
    (
        autoPtr,
        nernstModel,
        dictionary,
        (
            const phaseModel& phase1,
            const phaseModel& phase2,
            const dictionary& dict
        ),
        (
            phase1,
            phase2,
            dict
        )
    );

    // Constructors

        //- Construct the model from field data and dictionary settings.
        nernstModel
        (
            const phaseModel& phase1,
            const phaseModel& phase2,
            const dictionary& dict
        );

    //- Destructor
    virtual ~nernstModel();

    // Selectors

        //- Select and construct the model from its configuration.
        static autoPtr<nernstModel>
        New
        (
            const phaseModel& phase1,
            const phaseModel& phase2,
            const dictionary& dict
        );

    // Member Functions

        //- Field name
        static const word nernstName;

        //- Update the model using the current fields and coefficients.
        virtual void correct() = 0;

        //- Return the equilibrium-potential model settings.
        const dictionary& dictnernstModel() const
        {
            return dict_;
        }

        //- J/mol
        scalarField& deltaH()
        {
            return deltaH_;
        }

        //- Return the molar reaction enthalpy change [J/mol].
        const scalarField& deltaH() const
        {
            return deltaH_;
        }

        //- J/(mol K)
        scalarField& deltaS()
        {
            return deltaS_;
        }

        //- Return the molar reaction entropy change [J/(mol K)].
        const scalarField& deltaS() const
        {
            return deltaS_;
        }

        //- Reaction list
        HashTable<scalar>& rxnList()
        {
            return rxnList_;
        }

        //- Return species/electron stoichiometric coefficients.
        const HashTable<scalar>& rxnList() const
        {
            return rxnList_;
        }

        //- Residual Y
        scalar residualY() const
        {
            return residualY_;
        }

        //- Operators
        volScalarField& operator()()
        {
            return nernst_;
        }

        //- Return the electrode equilibrium-potential field [V].
        const volScalarField& operator()() const
        {
            return nernst_;
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
