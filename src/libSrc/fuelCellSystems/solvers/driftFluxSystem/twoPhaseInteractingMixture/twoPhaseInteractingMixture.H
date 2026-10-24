/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::twoPhaseInteractingMixture

Description
    A two-phase incompressible transportModel for interacting phases
    requiring the direct evaluation of the mixture viscosity, e.g. activated
    sludge or slurry.

SourceFiles
    twoPhaseInteractingMixture.C
\*---------------------------------------------------------------------------*/

#ifndef twoPhaseInteractingMixture_H
#define twoPhaseInteractingMixture_H

#include "mixtureViscosityModel.H"
#include "compressibleTransportModel.H"
#include "phaseSystem.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
         Class twoPhaseInteractingMixture Declaration
\*---------------------------------------------------------------------------*/

class twoPhaseInteractingMixture
:
    public compressibleTransportModel
{
private:
    // Private function

        //- Return the phase or main-mesh face-flux field.
        tmp<surfaceScalarField> phi(const volVectorField& U) const;

protected:
    // Protected data

        //- Phase system supplying the model transport/interfacial fields.
        const phaseSystem& fluid_;

        //- Name of the continuous phase.
        word phasecName_;
        //- Name of the dispersed phase.
        word phasedName_;

        //- First phase-fraction field or model reference.
        const phaseModel& phase1_;
        //- Second phase-fraction field or model reference.
        const phaseModel& phase2_;

        //- Velocity field used by the mixture transport model.
        volVectorField U_;
        //- Face-flux field used by the mixture transport model.
        surfaceScalarField phi_;

        //- Dynamic mixture-viscosity field.
        volScalarField mu_;

public:
    //- Declare runtime type information.
    TypeName("twoPhaseInteractingMixture");


    // Constructors

        //- Construct from components
        twoPhaseInteractingMixture(const phaseSystem& fluid);

    //- Destructor
    virtual ~twoPhaseInteractingMixture()
    {
    }

    // Member Functions

        //- Return continuous phase
        const phaseModel& phased() const
        {
            return fluid_.phases()[phasedName_];
        }

        //- Return mutable access to the dispersed-phase fraction.
        phaseModel& phasedRef()
        {
            return const_cast<phaseModel&>(fluid_.phases()[phasedName_]);
        }

        //- Return the continuous-phase fraction.
        const phaseModel& phasec() const
        {
            return fluid_.phases()[phasecName_];
        }

        //- Return mutable access to the continuous-phase fraction.
        phaseModel& phasecRef()
        {
            return const_cast<phaseModel&>(fluid_.phases()[phasecName_]);
        }

        //- Return the first phase fraction.
        const phaseModel& phase1() const
        {
            return phase1_;
        }

        //- Return mutable access to the first phase fraction.
        phaseModel& phase1Ref()
        {
            return const_cast<phaseModel&>(phase1_);
        }

        //- Return the second phase fraction.
        const phaseModel& phase2() const
        {
            return phase2_;
        }

        //- Return mutable access to the second phase fraction.
        phaseModel& phase2Ref()
        {
            return const_cast<phaseModel&>(phase2_);
        }

        //- Return const-access to the dispersed-phase density
        const volScalarField& rhod() const
        {
            return phased().thermo().rho();
        }

        //- Return const-access to continuous-phase density
        const volScalarField& rhoc() const
        {
            return phasec().thermo().rho();
        };

        //- Return the diameter of the dispersed-phase particles
        tmp<volScalarField> dd() const
        {
            return phased().d();
        }

        //- Optional maximum phase-fraction (e.g. packing limit)
        //  Defaults to 1
        scalar alphaMax() const
        {
            return phased().alphaMax();
        }

        //- Return const-access to the mixture velocity
        const volVectorField& U() const
        {
            return U_;
        }

        //- Return access to the mixture velocity
        volVectorField& URef()
        {
            return U_;
        }

        //- Return the dynamic mixture viscosity
        tmp<volScalarField> mu() const
        {
            return mu_;
        }

        //- Return the dynamic mixture viscosity for patch
        virtual tmp<scalarField> mu(const label patchi) const
        {
            return mu_.boundaryField()[patchi];
        }

        //- Return the mixture density
        virtual tmp<volScalarField> rho() const
        {
            return phasec()*rhoc() + phased()*rhod();
        }

        //- Return the mixture density for patch
        virtual tmp<scalarField> rho(const label patchi) const
        {
            return phased().boundaryField()[patchi]*rhod()
                + phasec().boundaryField()[patchi]*rhoc();
        }

        //- Return the mixture viscosity
        virtual tmp<volScalarField> nu() const
        {
            return mu_/rho();
        }

        //- Return the mixture viscosity for patch
        virtual tmp<scalarField> nu(const label patchi) const
        {
            return mu_.boundaryField()[patchi]/rho(patchi);
        }

        //- Correct the laminar viscosity
        virtual void correct()
        {
            mu_ = phasec()*phasec().thermo().mu()
                + phased()*phased().thermo().mu();
        }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
