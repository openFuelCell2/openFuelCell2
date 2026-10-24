/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::porousZones::DarcyForchheimer

Description
    Anisotropic Darcy-Forchheimer momentum resistance with the porous-zone
    pressure/capillary coupling used by the fluid system.

SourceFiles
    DarcyForchheimer.C
\*---------------------------------------------------------------------------*/

#ifndef DarcyForchheimer_H
#define DarcyForchheimer_H

#include "porousZone.H"
#include "dimensionedTensor.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace porousZones
{

/*---------------------------------------------------------------------------*\
                      Class DarcyForchheimer Declaration
\*---------------------------------------------------------------------------*/

class DarcyForchheimer
:
    public porousZone
{
    // Private data

        //- Darcy coeffient XYZ components (user-supplied) [1/m2]
        dimensionedVector dXYZ_;

        //- Forchheimer coeffient XYZ components (user-supplied) [1/m]
        dimensionedVector fXYZ_;

        //- Darcy coefficient - converted from dXYZ [1/m2]
        List<tensorField> D_;
        //- Principal square roots used by the porous capillary correction.
        List<tensorField> sqrtD_;

        //- Forchheimer coefficient - converted from fXYZ [1/m]
        List<tensorField> F_;

        //- Name of density field
        word rhoName_;

        //- Name of dynamic viscosity field
        word muName_;

        //- Name of kinematic viscosity field
        word nuName_;

        //- Name of phase fraction
        word alphaName_;

        //- Contact angle
        scalar theta_;

        //- Surface tension
        scalar sigma_;

        //- Lower bound applied to the phase fraction that enters the Darcy
        //  resistance (mu/alpha). Without a bound the resistance is singular
        //  as the phase fraction goes to zero, which both destroys the
        //  conditioning of the momentum matrix and turns alpha == 0 into an
        //  absorbing state the phase can never leave.
        scalar alphaMin_;


    // Private Member Functions

        //- Apply
        template<class RhoFieldType>
        void apply
        (
            scalarField& Udiag,
            vectorField& Usource,
            const scalarField& V,
            const RhoFieldType& rho,
            const scalarField& mu,
            const vectorField& U
        ) const;

        //- Apply
        template<class RhoFieldType>
        void apply
        (
            tensorField& AU,
            const RhoFieldType& rho,
            const scalarField& mu,
            const vectorField& U
        ) const;

        //- Disallow default bitwise copy construct
        DarcyForchheimer(const DarcyForchheimer&);

        //- Disallow default bitwise assignment
        void operator=(const DarcyForchheimer&);


public:
    //- Runtime type information
    TypeName("DarcyForchheimer");

        //- Constructor
        DarcyForchheimer
        (
            const word& name,
            const word& modelType,
            const fvMesh& mesh,
            const dictionary& dict,
            const word& cellZoneName
        );

    //- Destructor
    virtual ~DarcyForchheimer();


    // Member Functions

        //- Transform the model data wrt mesh changes
        virtual void calcTranformModelData();

        //- Calculate the porosity force
        virtual void calcForce
        (
            const volVectorField& U,
            const volScalarField& rho,
            const volScalarField& mu,
            vectorField& force
        ) const;

        //- Add resistance
        virtual void correct(fvVectorMatrix& UEqn) const;

        //- Add resistance
        virtual void correct
        (
            fvVectorMatrix& UEqn,
            const volScalarField& rho,
            const volScalarField& mu
        ) const;

        //- Add resistance
        virtual void
        correct(const fvVectorMatrix& UEqn, volTensorField& AU) const;

        //- update dpcds
        virtual void dpcds(volTensorField& pc, volTensorField& dpcdc);

        //- update velocity
        virtual void correctU
        (
            volVectorField& U1,
            volVectorField& U2,
            const volVectorField& U,
            const volTensorField& dpcdc
        );

        // I-O

        //- Write
        bool writeData(Ostream& os) const;
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace porousZones
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "DarcyForchheimerTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
