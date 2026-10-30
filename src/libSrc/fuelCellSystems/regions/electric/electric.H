/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::regionTypes::electric

Description
    Electric sub-mesh solving Newton-linearized potential equations and
    conductive current. Supports main-dictionary current/voltage control,
    optional dissolved-water transport and reaction-resolved current
    diagnostics.

Usage
    Set sigma and dissolved-model data in the electric sub-mesh's
    constant/<region>/regionProperties. Set collector controls in the
    main constant/regionProperties, under electricControls/<region>.
    A small linearized ibar error is not proof of nonlinear charge balance.

SourceFiles
    electric.C
\*---------------------------------------------------------------------------*/

#ifndef electric_H
#define electric_H

#include "dictionary.H"
#include "regionType.H"
#include "dimensionedScalar.H"
#include "volFields.H"
#include "wordList.H"
#include "HashTable.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fuelCellSystem;
class sigmaModelList;
class dissolvedModel;

namespace regionTypes
{

/*---------------------------------------------------------------------------*\
                           Class electric Declaration
\*---------------------------------------------------------------------------*/

class electric
:
    public regionType
{
private:
        //- Main thermal mesh used by the sub-mesh mapping.
        const fvMesh& mesh_;

        //- Current density reconstructed from discrete face currents [A/m2].
        volVectorField i_;

        //- Potential (V)
        volScalarField phi_;

        //- Source term (A/m3)
        volScalarField j_;

        //- Positive reaction-current Jacobian (A/m3/V)
        volScalarField jPrime_;

        //- Newton-linearized source term (A/m3)
        volScalarField jSource_;

        //- Optional reaction-resolved contributions to conductive current
        Switch reactionResolvedCurrent_;
        //- Names of pathways included in conductive-current attribution.
        wordList reactionCurrentNames_;
        //- Per-pathway conductive current-density fields [A/m2].
        PtrList<volVectorField> reactionCurrents_;
        //- Conductive-current remainder not assigned to a named pathway.
        autoPtr<volVectorField> unassignedCurrent_;

        //- Effective electric conductivity [S/m].
        volScalarField sigmaField_;

        //- Temperature mapped from the main mesh [K].
        volScalarField T_;

        //- Sigma model (electric conductivity)
        autoPtr<sigmaModelList> sigma_;

        //- True when electricControls contains this region's collector settings.
        Switch control_;

        //- Enable dissolved-water transport coupled to membrane proton transfer.
        Switch dissolveOnOff_;
        //- Selected membrane dissolved-water transport model.
        autoPtr<dissolvedModel> dissolved_;

        //- Patch name
        //- The reference boundary for the prescribed current density or voltage
        word patchName_;

        //- Zone name
        //- A reference reacting zone to collect the amount of current flow
        //- By default, it is the whole domain.
        word zoneName_;

        //- Cell zone ids <-- zoneName
        labelList cellZoneIDs_;

        //- Use prescribed current rather than prescribed collector voltage.
        Switch galvanostatic_;

        //- Target mean current density in galvanostatic operation [A/m2].
        autoPtr<Function1<scalar>> ibar_;

        //- Target collector voltage in potentiostatic operation [V].
        autoPtr<Function1<scalar>> voltage_;

        //- Maximum galvanostatic boundary-potential change per solve (V)
        scalar maxPhiStep_;

        //- Solve the current Newton-linearized potential equation
        void solvePotential();


        //- Integrated reaction current over the controlled zone (A)
        scalar integratedCurrent() const;

public:
    //- Declare runtime type information.
    TypeName("electric");

    // Constructors

        //- Construct the electric sub-mesh from its main mesh and region name.
        electric(const fvMesh& mesh, const word& regionName);

    //- Destructor
    virtual ~electric();

    // Member Functions

        //- Return the collector patch selected by the main electric control.
        const word& controlPatch() const
        {
            return patchName_;
        }

        //- Report whether this region has a prescribed collector current.
        bool currentControlled() const
        {
            return control_ && galvanostatic_;
        }

        //- Report whether pathway current diagnostics are requested.
        bool reactionResolvedCurrent() const
        {
            return reactionResolvedCurrent_;
        }

        //- Resolve current vectors after reaction sources are refreshed
        void solveReactionCurrents();

        //- Correct fields
        virtual void correct();

        //- Update the reciprocal local time-step field.
        virtual void setRDeltaT();

        //- Solve PDEs
        virtual void solve();

        //- Map electric heating and thermal coefficients to the main mesh.
        virtual void mapToCell(fuelCellSystem&);

        //- Map temperature from the main mesh.
        virtual void mapFromCell(fuelCellSystem&);
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
} // End namespace regionTypes
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
