/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::MultiComponentPhaseModel

Description
    Multispecies phase layer providing mass fractions, species equations and
    molecular/porous diffusion, including the optional dusty-gas correction.
    Closes composition before thermodynamics and preserves the imposed
    continuous-phase temperature when updating mixture enthalpy.

SourceFiles
    MultiComponentPhaseModel.C
\*---------------------------------------------------------------------------*/

#ifndef MultiComponentPhaseModel_H
#define MultiComponentPhaseModel_H

#include "phaseModel.H"
#include "diffusivityModelList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class MultiComponentPhaseModel Declaration
\*---------------------------------------------------------------------------*/

template<class BasePhaseModel>
class MultiComponentPhaseModel
:
    public BasePhaseModel
{
protected:
    // Protected data

        //- diffusion coefficient
        PtrList<volScalarField> diffSp_;

        //- diffusion models
        autoPtr<diffusivityModelList> diffModels_;


        //- Residual phase fraction
        dimensionedScalar residualAlpha_;

        //- Inert species index
        label inertIndex_;

        //- Pointer list to active species
        UPtrList<volScalarField> YActive_;

        //- mole fraction
        PtrList<volScalarField> X_;

        //- Mole fraction list
        //- Note: iDmdt is created here
        //- iDmdt is updated in electroChemicalReaction
        PtrList<volScalarField> iDmdt_;

        //- Pointer list to active species
        UPtrList<volScalarField> XActive_;


public:
    // Constructors

        //- Construct from the supplied model or field components.
        MultiComponentPhaseModel
        (
            const phaseSystem& phase,
            const word& phaseName,
            const label index
        );


    //- Destructor
    virtual ~MultiComponentPhaseModel();


    // Member Functions

        //- Correct the thermodynamics
        virtual void correctThermo();

        // Species

        //- Return whether the phase is pure (i.e., not multi-component)
        virtual bool pure() const;

        //- Return the species fraction equation
        virtual tmp<fvScalarMatrix> YiEqn(volScalarField& Yi);

        //- Return the source/sink term
        virtual const PtrList<volScalarField>& iDmdt() const;

        //- Return the source/sink term by name
        virtual const volScalarField& iDmdt(const word& name) const;

        //- Access the source/sink term
        virtual PtrList<volScalarField>& iDmdtRef();

        //- Return the species mass fractions
        virtual const PtrList<volScalarField>& Y() const;

        //- Return a species mass fraction by name
        virtual const volScalarField& Y(const word& name) const;

        //- Access the species mass fractions
        virtual PtrList<volScalarField>& YRef();

        //- Return the active species mass fractions
        virtual const UPtrList<volScalarField>& YActive() const;

        //- Access the active species mass fractions
        virtual UPtrList<volScalarField>& YActiveRef();

        //- Return the species mole fractions
        virtual const PtrList<volScalarField>& X() const;

        //- Return a species mole fraction by name
        virtual const volScalarField& X(const word& name) const;

        //- Access the species mole fractions
        virtual PtrList<volScalarField>& XRef();

        //- Return the active species mole fractions
        virtual const UPtrList<volScalarField>& XActive() const;

        //- Access the active species mole fractions
        virtual UPtrList<volScalarField>& XActiveRef();

        //- Return the total mass transfer
        virtual tmp<volScalarField> dmdt() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "MultiComponentPhaseModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
