/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::combustionModels::electroChemicalReaction

Description
    Combustion-model adapter assembling named electrochemical pathways and
    optional native chemical reactions. Aggregates species/heat sources
    while preserving each electrochemical pathway's charge contribution.

Usage
    Select combustionModel electroChemicalReaction in the fluid
    region's electroChemicalProperties[.<phase>]. Named pathways belong
    to electrochemicalReactions. Native chemical models use the separate
    combustionProperties[.<phase>] dictionary.

SourceFiles
    electroChemicalReaction.C
\*---------------------------------------------------------------------------*/

#ifndef electroChemicalReaction_H
#define electroChemicalReaction_H

#include "CombustionModel.H"
#include "saturationModel.H"
#include "IOdictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class activationOverpotentialModel;
class phaseModel;

namespace combustionModels
{

/*---------------------------------------------------------------------------*\
                     Class electroChemicalReaction Declaration
\*---------------------------------------------------------------------------*/

template<class ReactionThermo>
class electroChemicalReaction
:
    public CombustionModel<ReactionThermo>
{
    // Private Member Functions

        //- Disallow copy construct
        electroChemicalReaction(const electroChemicalReaction&);

        //- Disallow default bitwise assignment
        void operator=(const electroChemicalReaction&);

        //- Add non-water species sources from one electrochemical reaction.
        void
        correctSpecies(const phaseModel&, const activationOverpotentialModel&);

        //- Assemble water transfer once for a shared reaction zone.
        void
        correctWater(const phaseModel&, const activationOverpotentialModel&);

protected:
        //- Thermo model
        ReactionThermo& thermo_;

        //- Activation overpotential model
        PtrList<activationOverpotentialModel> reactions_;

        //- Optional native OpenFOAM model for chemical reactions
        autoPtr<CombustionModel<ReactionThermo>> chemicalReaction_;

        //- Saturation model
        autoPtr<saturationModel> saturation_;

        //- Dissolved on/off
        Switch dissolved_;

public:
    //- Runtime type information
    TypeName("electroChemicalReaction");

    // Constructors

        //- Construct from components
        electroChemicalReaction
        (
            const word& modelType,
            ReactionThermo& thermo,
            const compressibleTurbulenceModel& turb,
            const word& electroChemicalReactionProperties
        );


    //- Destructor
    virtual ~electroChemicalReaction();

    // Member Functions

        //- Return the native thermodynamic model for this phase.
        virtual ReactionThermo& thermo()
        {
            return thermo_;
        }

        //- Return the native thermodynamic model for this phase.
        virtual const ReactionThermo& thermo() const
        {
            return thermo_;
        }

        //- Correct electroChemicalReaction rate
        virtual void correct();

        //- Fuel consumption rate matrix, i.e. source term for fuel equation
        virtual tmp<fvScalarMatrix> R(volScalarField& Y) const;

        //- Heat release rate [kg/m/s3]
        virtual tmp<volScalarField> Qdot() const;

        //- Temperature derivative of the heat release rate
        virtual tmp<volScalarField> dQdotdT() const;

        //- Update properties from given dictionary
        virtual bool read();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace combustionModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "electroChemicalReaction.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
