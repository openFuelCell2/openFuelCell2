/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::twoPhaseSystem

Description
    Fluid system solving two-phase momentum, pressure and phase-fraction
    transport with the selected interfacial closures.

SourceFiles
    twoPhaseSystem.C
\*---------------------------------------------------------------------------*/

#ifndef twoPhaseSystem_H
#define twoPhaseSystem_H

#include "phaseSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class dragModel;
class virtualMassModel;

/*---------------------------------------------------------------------------*\
                         Class twoPhaseSystem Declaration
\*---------------------------------------------------------------------------*/

class twoPhaseSystem
:
    public phaseSystem
{

private:
    // Private member functions

        //- Return the drag coefficient for phase pair
        virtual tmp<volScalarField> Kd(const phasePairKey& key) const = 0;

        //- Return the face drag coefficient for phase pair
        virtual tmp<surfaceScalarField> Kdf(const phasePairKey& key) const = 0;

        //- Return the virtual mass coefficient for phase pair
        virtual tmp<volScalarField> Vm(const phasePairKey& key) const = 0;

        //- Solve the phase-fraction transport equations.
        void solveAlpha(phaseModel& phase1);

protected:
    // Protected data

        //- Flag to indicate that returned lists of fields are "complete"; i.e.,
        //  that an absence of force is returned as a constructed list of zeros,
        //  rather than a null pointer
        static const bool fillFields_ = true;

        //- Phase model 1
        phaseModel& phase1_;

        //- Phase model 2
        phaseModel& phase2_;

        //- Capillary pressure
        volTensorField pc_;

        //- Capillary pressure/ds
        volTensorField dpcds_;

public:
    //- Runtime type information
    TypeName("twoPhaseSystem");

    // Constructors

        //- Construct from fvMesh
        twoPhaseSystem(const fvMesh&);


    //- Destructor
    virtual ~twoPhaseSystem();


    // Member Functions

        using phaseSystem::sigma;
        using phaseSystem::dmdts;

        //- Return phase model 1
        const phaseModel& phase1() const;

        //- Access phase model 1
        phaseModel& phase1();

        //- Return phase model 2
        const phaseModel& phase2() const;

        //- Access phase model 2
        phaseModel& phase2();

        //- Return the phase not given as an argument
        const phaseModel& otherPhase(const phaseModel& phase) const;

        //- Return the surface tension coefficient
        tmp<volScalarField> sigma() const;

        //- Return the drag coefficient
        tmp<volScalarField> Kd() const;

        //- Return the face drag coefficient
        tmp<surfaceScalarField> Kdf() const;

        //- Return the virtual mass coefficient
        tmp<volScalarField> Vm() const;

        //- Solve for the phase fractions
        virtual void solve();

        //- is Single phase
        virtual bool isSinglePhase() const;


        // Transfers

        //- Return the momentum transfer matrices for the cell-based
        //  algorithm
        virtual autoPtr<momentumTransferTable> momentumTransfer() = 0;

        //- Return the momentum transfer matrices for the face-based
        //  algorithm
        virtual autoPtr<momentumTransferTable> momentumTransferf() = 0;

        //- Return the implicit force coefficients for the face-based
        //  algorithm
        virtual PtrList<surfaceScalarField> AFfs() const = 0;

        //- Return the force fluxes for the cell-based algorithm
        virtual PtrList<surfaceScalarField>
        phiFs(const PtrList<volScalarField>& rAUs) = 0;

        //- Return the force fluxes for the face-based algorithm
        virtual PtrList<surfaceScalarField>
        phiFfs(const PtrList<surfaceScalarField>& rAUfs) = 0;

        //- Return the force fluxes for the cell-based algorithm
        virtual PtrList<surfaceScalarField>
        phiKdPhis(const PtrList<volScalarField>& rAUs) const = 0;

        //- Return the force fluxes for the face-based algorithm
        virtual PtrList<surfaceScalarField>
        phiKdPhifs(const PtrList<surfaceScalarField>& rAUfs) const = 0;

        //- Return the explicit part of the drag force
        virtual PtrList<volVectorField>
        KdUByAs(const PtrList<volScalarField>& rAUs) const = 0;

        //- Solve the drag system for the new velocities and fluxes
        virtual void partialElimination(const PtrList<volScalarField>& rAUs)
            = 0;

        //- Solve the drag system for the new fluxes
        virtual void
        partialEliminationf(const PtrList<surfaceScalarField>& rAUfs)
            = 0;

        //- Return the flux corrections for the cell-based algorithm
        virtual PtrList<surfaceScalarField> ddtCorrByAs
        (
            const PtrList<volScalarField>& rAUs,
            const bool includeVirtualMass = false
        ) const
            = 0;

        //- Return the phase diffusivities divided by the momentum
        //  coefficients
        virtual const HashPtrTable<surfaceScalarField>& DByAfs() const = 0;

        //- Return the mass transfer matrices
        virtual autoPtr<massTransferTable> massTransfer() const = 0;

        //- Return max flux magnitude
        virtual tmp<surfaceScalarField> phiMagMax() const;

        //- Return relative magnitude flux
        virtual tmp<surfaceScalarField> phirMag() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "twoPhaseSystemI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
