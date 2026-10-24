/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::ThermoPhaseModel

Description
    Thermodynamic phase layer providing thermo fields and initializing
    supported missing mass-fraction inputs from mole-fraction files before
    native thermo construction.

Usage
    Existing native mass-fraction fields take precedence. Provide
    X.<species>[.<phase>] only for missing mass-fraction inputs and use
    a complete, consistent composition with supported boundary types.

SourceFiles
    ThermoPhaseModel.C
\*---------------------------------------------------------------------------*/

#ifndef ThermoPhaseModel_H
#define ThermoPhaseModel_H

#include "phaseModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class rhoThermo;

/*---------------------------------------------------------------------------*\
                      Class ThermoPhaseModel Declaration
\*---------------------------------------------------------------------------*/

template<class BasePhaseModel, class ThermoType>
class ThermoPhaseModel
:
    public BasePhaseModel
{
protected:
    // Protected data

        //- Thermophysical model
        autoPtr<ThermoType> thermo_;


public:
    // Constructors

        //- Construct from the supplied model or field components.
        ThermoPhaseModel
        (
            const phaseSystem& fluid,
            const word& phaseName,
            const label index
        );


    //- Destructor
    virtual ~ThermoPhaseModel();


    // Member Functions

        // Thermo

        //- Return whether the phase is compressible
        virtual bool compressible() const;

        //- Return the thermophysical model
        virtual const rhoThermo& thermo() const;

        //- Access the thermophysical model
        virtual rhoThermo& thermoRef();

        //- Return the density field
        virtual tmp<volScalarField> rho() const;


        // Transport

        //- Return the laminar dynamic viscosity
        virtual tmp<volScalarField> mu() const;

        //- Return the laminar dynamic viscosity on a patch
        virtual tmp<scalarField> mu(const label patchi) const;

        //- Return the laminar kinematic viscosity
        virtual tmp<volScalarField> nu() const;

        //- Return the laminar kinematic viscosity on a patch
        virtual tmp<scalarField> nu(const label patchi) const;

        //- Return the laminar thermal conductivity
        virtual tmp<volScalarField> kappa() const;

        //- Return the laminar thermal conductivity on a patch
        virtual tmp<scalarField> kappa(const label patchi) const;

        //- Thermal diffusivity for energy of mixture [kg/m/s]
        virtual tmp<volScalarField> alphahe() const;

        //- Thermal diffusivity for energy of mixture for patch [kg/m/s]
        virtual tmp<scalarField> alphahe(const label patchi) const;

        //- Return the laminar thermal conductivity, given the turbulent
        //  thermal diffusivity
        virtual tmp<volScalarField>
        kappaEff(const volScalarField& alphat) const;

        //- Return the laminar thermal conductivity on a patch, given the
        //  turbulent thermal diffusivity
        virtual tmp<scalarField>
        kappaEff(const scalarField& alphat, const label patchi) const;

        //- Return the thermal diffusivity for enthalpy
        virtual tmp<volScalarField> alpha() const;

        //- Return the thermal diffusivity for enthalpy on a patch
        virtual tmp<scalarField> alpha(const label patchi) const;

        //- Return the effective thermal diffusivity for enthalpy, given the
        //  turbulent thermal diffusivity
        virtual tmp<volScalarField>
        alphaEff(const volScalarField& alphat) const;

        //- Return the effective thermal diffusivity for enthalpy on a
        //  patch, given the turbulent thermal diffusivity
        virtual tmp<scalarField>
        alphaEff(const scalarField& alphat, const label patchi) const;


        // Turbulence (prevents compiler warnings)

        //- Return the effective thermal conductivity
        using BasePhaseModel::kappaEff;

        //- Return the effective thermal conductivity for enthalpy
        using BasePhaseModel::alphaEff;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "ThermoPhaseModel.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
