/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::fuelCellSystem

Description
    Top-level main/sub-mesh coupling and thermal-field owner. Coordinates
    regional solves, maps material coefficients and reaction heat to the
    main mesh, and distributes the main temperature to sub-meshes.
    Owns optional surface-reaction or isothermal battery coupling.

SourceFiles
    fuelCellSystem.C
\*---------------------------------------------------------------------------*/

#ifndef fuelCellSystem_H
#define fuelCellSystem_H

#include "IOdictionary.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"

#include "fvMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class regionTypeList;
class surfaceReactionModel;
class lithiumIonBattery;

/*---------------------------------------------------------------------------*\
                      Class fuelCellSystem Declaration
\*---------------------------------------------------------------------------*/

class fuelCellSystem
:
    public IOdictionary
{
    // Private functions

        //- Create IO object if dictionary is present
        IOobject createIOobject(const fvMesh& mesh) const;

    // Private members

        //- Main thermal mesh overlapped by the physical and electric sub-meshes.
        const fvMesh& mesh_;

        //- Main-mesh temperature [K].
        volScalarField T_;

        //- Assembled main-mesh heat-source matrix.
        fvScalarMatrix Qdot_;

        //- Temperature derivative of volumetric heat release [W/(m3 K)].
        volScalarField dQdotdT_;

        //- Effective thermal conductivity mapped from sub-meshes [W/(m K)].
        volScalarField k_;

        //- contErr, fvm::Sp(contErr*Cp, T)
        volScalarField contErrCp_;

        //- Mapped specific heat capacity [J/(kg K)].
        volScalarField Cp_;

        //- Mapped volumetric heat capacity [J/(m3 K)].
        volScalarField rhoCp_;

        //- Face heat-capacity transport flux [W/K].
        surfaceScalarField rhoCpPhi_;

        //- Main-mesh volumetric face flux [m3/s].
        surfaceScalarField phi_;

        //- Owned sub-mesh models declared in regionProperties.
        autoPtr<regionTypeList> regions_;

        //- Optional surface model; destroyed before the sub-meshes it uses.
        autoPtr<surfaceReactionModel> surfaceReaction_;

        //- Optional isothermal battery; destroyed before its sub-meshes.
        autoPtr<lithiumIonBattery> battery_;

public:
    // Constructors

        //- Construct from fvMesh
        fuelCellSystem(const fvMesh&);


    //- Destructor
    virtual ~fuelCellSystem();


    // Member Functions

        //- Refresh regions and the optional surface-reaction state.
        void correct();

        //- Solve regions and finalize the optional surface boundary state.
        void solve();

        //- Advance surface, volume or battery electrochemistry and transport.
        void solve(const label nCouplingIter);

        //- Solve only the inexpensive electric-region equations
        void solveElectric();

        //- Refresh and separate requested reaction currents after coupling
        void finalizeReactionCurrents();

        //- Update the reciprocal local time-step field.
        void setRDeltaT();

        //- Map sub-mesh contributions and surface heat onto the main mesh.
        void mapToCell();

        //- Map main-mesh temperature into the sub-mesh fields.
        void mapFromCell();

    // Access

        //- The initial battery model prescribes temperature instead of heat.
        bool isothermal() const
        {
            return battery_.valid();
        }

        //- Return the thermodynamic temperature field [K].
        const volScalarField& T() const
        {
            return T_;
        }

        //- Return the thermodynamic temperature field [K].
        volScalarField& T()
        {
            return T_;
        }

        //- Return the main-mesh thermal-conductivity field [W/(m K)].
        volScalarField& k()
        {
            return k_;
        }

        //- Return the mapped specific heat-capacity field [J/(kg K)].
        volScalarField& Cp()
        {
            return Cp_;
        }

        //- Return the heat-capacity-weighted continuity correction.
        volScalarField& contErrCp()
        {
            return contErrCp_;
        }

        //- Return the main-mesh volumetric heat capacity [J/(m3 K)].
        volScalarField& rhoCp()
        {
            return rhoCp_;
        }

        //- Return the face heat-capacity transport flux.
        surfaceScalarField& rhoCpPhi()
        {
            return rhoCpPhi_;
        }

        //- Return the phase or main-mesh face-flux field.
        surfaceScalarField& phi()
        {
            return phi_;
        }

        //- Return the assembled main-mesh reaction/thermal source matrix.
        fvScalarMatrix& Qdot()
        {
            return Qdot_;
        }

        //- Return the temperature derivative used to linearize reaction heat.
        volScalarField& dQdotdT()
        {
            return dQdotdT_;
        }

        //- Return the owned list of fluid, solid and electric sub-meshes.
        regionTypeList& regions();
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
