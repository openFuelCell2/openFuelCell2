/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::driftFluxSystem

Description
    Two-phase mixture-flow system with relative-velocity transport and
    phase-system coupling. Phase bounds, interfacial closures and source
    conservation require independent validation for each selected composite
    model.

SourceFiles
    driftFluxSystem.C
\*---------------------------------------------------------------------------*/

#ifndef driftFluxSystem_H
#define driftFluxSystem_H

#include "dictionary.H"
#include "twoPhaseInteractingMixture.H"
#include "relativeVelocityModel.H"
#include "CompressibleTurbulenceModel.H"
#include "volFields.H"
#include "phaseSystem.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class driftFluxSystem Declaration
\*---------------------------------------------------------------------------*/

class driftFluxSystem
:
    public phaseSystem
{
    // Private data

        //- Phase models
        phaseModel& phase1_;
        //- Second phase-fraction field or model reference.
        phaseModel& phase2_;

        //- Mixture model
        autoPtr<twoPhaseInteractingMixture> mixture_;

        //- Mass averaged velocity
        volVectorField& U_;

        //- Mixture density
        volScalarField rho_;

        //- Mixture phi
        surfaceScalarField rhoPhi_;

        //- Capillary pressure
        volTensorField pc_;

        //- dpc/ds derivation of pc to liquid water saturation
        volTensorField dpcds_;

        //- RelativeVelocityModel
        autoPtr<relativeVelocityModel> UdmModel_;

        //- Turbulence model
        autoPtr<CompressibleTurbulenceModel<twoPhaseInteractingMixture>>
            turbulence_;

public:
    //- Declare runtime type information.
    TypeName("driftFluxSystem");

    // Constructors

        //- Construct from fvMesh
        driftFluxSystem(const fvMesh&);

    //- Destructor
    virtual ~driftFluxSystem();

    // Member Functions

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

        //- Solve for the phase fractions
        virtual void solve();

        //- is Single phase
        virtual bool isSinglePhase() const;


        // Transfers

        using phaseSystem::heatTransfer;

        //- Return the heat transfer matrices
        virtual autoPtr<heatTransferTable> heatTransfer() const = 0;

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

#include "driftFluxSystemI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#endif

// ************************************************************************* //
