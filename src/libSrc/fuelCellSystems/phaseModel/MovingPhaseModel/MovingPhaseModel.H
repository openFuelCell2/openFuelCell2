/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::MovingPhaseModel

Description
    Moving-phase transport layer owning velocity, volume/mass fluxes and
    turbulence coupling for the momentum equation.

SourceFiles
    MovingPhaseModel.C
\*---------------------------------------------------------------------------*/

#ifndef MovingPhaseModel_H
#define MovingPhaseModel_H

#include "phaseModel.H"
#include "phaseCompressibleTurbulenceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class MovingPhaseModel Declaration
\*---------------------------------------------------------------------------*/

template<class BasePhaseModel> class MovingPhaseModel
:
    public BasePhaseModel
{
protected:
    // Protected data

        //- Velocity field
        volVectorField U_;

        //- Flux
        surfaceScalarField phi_;

        //- Volumetric flux
        surfaceScalarField alphaPhi_;

        //- Mass flux
        surfaceScalarField alphaRhoPhi_;

        //- Lagrangian acceleration field (needed for virtual-mass)
        mutable tmp<volVectorField> DUDt_;

        //- Lagrangian acceleration field on the faces (needed for virtual-mass)
        mutable tmp<surfaceScalarField> DUDtf_;

        //- Dilatation rate
        tmp<volScalarField> divU_;

        //- Turbulence model
        autoPtr<phaseCompressibleTurbulenceModel> turbulence_;

        //- Continuity error due to the flow
        volScalarField continuityErrorFlow_;

        //- Continuity error due to any sources
        volScalarField continuityErrorSources_;

        //- Kinetic Energy
        mutable tmp<volScalarField> K_;


private:
    // Private static member functions

        //- Calculate and return the flux field
        tmp<surfaceScalarField> phi(const volVectorField& U) const;


public:
    // Constructors

        //- Construct from the supplied model or field components.
        MovingPhaseModel
        (
            const phaseSystem& fluid,
            const word& phaseName,
            const label index
        );


    //- Destructor
    virtual ~MovingPhaseModel();


    // Member Functions

        //- Correct the phase properties other than the thermo and turbulence
        virtual void correct();

        //- Correct the kinematics
        virtual void correctKinematics();

        //- Correct the turbulence
        virtual void correctTurbulence();

        //- Correct the energy transport e.g. alphat
        virtual void correctEnergyTransport();


        // Momentum

        //- Return whether the phase is stationary
        virtual bool stationary() const;

        //- Return the momentum equation
        virtual tmp<fvVectorMatrix> UEqn();

        //- Return the momentum equation for the face-based algorithm
        virtual tmp<fvVectorMatrix> UfEqn();

        //- Return the velocity
        virtual tmp<volVectorField> U() const;

        //- Access the velocity
        virtual volVectorField& URef();

        //- Return the volumetric flux
        virtual tmp<surfaceScalarField> phi() const;

        //- Access the volumetric flux
        virtual surfaceScalarField& phiRef();

        //- Return the volumetric flux of the phase
        virtual tmp<surfaceScalarField> alphaPhi() const;

        //- Access the volumetric flux of the phase
        virtual surfaceScalarField& alphaPhiRef();

        //- Return the mass flux of the phase
        virtual tmp<surfaceScalarField> alphaRhoPhi() const;

        //- Access the mass flux of the phase
        virtual surfaceScalarField& alphaRhoPhiRef();

        //- Return the substantive acceleration
        virtual tmp<volVectorField> DUDt() const;

        //- Return the substantive acceleration on the faces
        virtual tmp<surfaceScalarField> DUDtf() const;

        //- Return the continuity error
        virtual tmp<volScalarField> continuityError() const;

        //- Return the continuity error due to the flow field
        virtual tmp<volScalarField> continuityErrorFlow() const;

        //- Return the continuity error due to any sources
        virtual tmp<volScalarField> continuityErrorSources() const;

        //- Return the phase kinetic energy
        virtual tmp<volScalarField> K() const;


        // Compressibility (variable density)

        //- Return the phase dilatation rate (d(alpha)/dt + div(alpha*phi))
        virtual tmp<volScalarField> divU() const;

        //- Set the phase dilatation rate (d(alpha)/dt + div(alpha*phi))
        virtual void divU(tmp<volScalarField> divU);


        // Transport (prevents compiler warnings)

        //- Return the effective thermal conductivity
        using BasePhaseModel::kappaEff;

        //- Return the effective thermal conductivity for enthalpy
        using BasePhaseModel::alphaEff;


        // Turbulence

        //- Return the turbulent dynamic viscosity
        virtual tmp<volScalarField> mut() const;

        //- Return the effective dynamic viscosity
        virtual tmp<volScalarField> muEff() const;

        //- Return the turbulent kinematic viscosity
        virtual tmp<volScalarField> nut() const;

        //- Return the effective kinematic viscosity
        virtual tmp<volScalarField> nuEff() const;

        //- Return the effective thermal conductivity
        virtual tmp<volScalarField> kappaEff() const;

        //- Return the effective thermal conductivity on a patch
        virtual tmp<scalarField> kappaEff(const label patchi) const;

        //- Return the effective thermal diffusivity for enthalpy
        virtual tmp<volScalarField> alphaEff() const;

        //- Return the effective thermal conductivity for enthalpy on a
        //  patch
        virtual tmp<scalarField> alphaEff(const label patchi) const;

        //- Return the turbulent kinetic energy
        virtual tmp<volScalarField> k() const;

        //- Return the phase-pressure'
        //  (derivative of phase-pressure w.r.t. phase-fraction)
        virtual tmp<volScalarField> pPrime() const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "MovingPhaseModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
