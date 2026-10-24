/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::PurePhaseModel

Description
    Single-component phase layer without independent species-fraction
    equations.

SourceFiles
    PurePhaseModel.C
\*---------------------------------------------------------------------------*/

#ifndef PurePhaseModel_H
#define PurePhaseModel_H

#include "phaseModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class PurePhaseModel Declaration
\*---------------------------------------------------------------------------*/

template<class BasePhaseModel> class PurePhaseModel
:
    public BasePhaseModel
{
protected:
    // Protected data

        //- Empty mass fraction field list
        PtrList<volScalarField> Y_;

        //- Empty mass fraction field list
        PtrList<volScalarField> X_;

        //- iDmdt, mass source/sink term
        //- Only created here
        //- Update elsewhere
        PtrList<volScalarField> iDmdt_;


public:
    // Constructors

        //- Construct from the supplied model or field components.
        PurePhaseModel
        (
            const phaseSystem& fluid,
            const word& phaseName,
            const label index
        );


    //- Destructor
    virtual ~PurePhaseModel();


    // Member Functions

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
#include "PurePhaseModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
