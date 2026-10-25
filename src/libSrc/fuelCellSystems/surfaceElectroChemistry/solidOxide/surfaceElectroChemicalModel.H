/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfaceElectroChemicalModel

Description
    Independent paired-electrode surface reaction following openFuelCell.
    Closes Nernst voltage, symmetric Butler-Volmer losses and area-specific
    resistance without electric sub-meshes or potential equations.

    The first implementation supports one reaction in two single-phase gas
    regions with translated conformal patches. Native mappedPatchBase handles
    interprocessor exchange. Heat is deposited in cells adjacent to the
    configured solid-side reaction patch and mapped to the main mesh.

Usage
    Configure surfaceElectroChemistry in constant/cellProperties and
    surfaceControls/<cell> in the main constant/regionProperties.
    Use surfaceReactionMassFraction and surfaceReactionVelocity on gas faces.
    Electrode species entries optionally set cRef [mol/m3] and order ksi.
    Convert volumetric j0 to A/m2 using the active catalyst thickness.
    See tests/surfaceReaction/README.md for dimensions and restrictions.

SourceFiles
    surfaceElectroChemicalModel.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceElectroChemicalModel_H
#define surfaceElectroChemicalModel_H

#include "IOdictionary.H"
#include "Function1.H"
#include "FixedList.H"
#include "PtrList.H"
#include "surfaceFields.H"
#include "volFields.H"
#include "mappedPatchBase.H"
#include "surfaceReactionModel.H"

namespace Foam
{
class regionType;
class phaseModel;
class fuelCellSystem;

class surfaceElectroChemicalModel
:
    public surfaceReactionModel
{
    // Private data

        //- Main thermal mesh.
        const fvMesh& mesh_;

        //- Independent current/voltage control dictionary.
        dictionary control_;

        //- Gas sub-meshes and their single phases, anode first.
        FixedList<const regionType*, 2> regions_;
        FixedList<phaseModel*, 2> phases_;

        //- Gas-side reaction patch indices.
        FixedList<label, 2> patches_;

        //- Species indices used for native composition closure.
        FixedList<label, 2> inert_;

        //- Signed molar stoichiometry on each electrode.
        FixedList<scalarField, 2> nu_;

        //- Exchange current densities [A/m2], as functions of temperature [K].
        PtrList<Function1<scalar>> j0_;

        //- Electrode electron numbers in the symmetric Butler-Volmer law.
        FixedList<scalar, 2> kineticElectrons_;

        //- Area-specific ohmic resistance [ohm m2] as a function of T [K].
        autoPtr<Function1<scalar>> asr_;

        //- Set current density [A/m2] or voltage [V], as a function of time.
        autoPtr<Function1<scalar>> target_;

        //- Anode-to-cathode state map and anode-to-solid heat map.
        autoPtr<mappedPatchBase> cathodeMap_;
        autoPtr<mappedPatchBase> heatMap_;

        //- Solid sub-mesh and local cells receiving the surface heat.
        const regionType* heatRegion_;
        label heatPatch_;

        //- Produced species and net mass rates [kg/s] on gas boundary faces.
        FixedList<PtrList<surfaceScalarField>, 2> massFlux_;
        PtrList<surfaceScalarField> totalMassFlux_;

        //- Anode face current [A/m2] and equilibrium voltage [V].
        surfaceScalarField currentDensity_;
        surfaceScalarField equilibriumVoltage_;

        //- Main-mesh heat source [W/m3].
        volScalarField heat_;

        //- Written scalar electrical and thermal diagnostics.
        IOdictionary state_;

        //- Reaction electron number, voltage tolerance and current tolerance.
        scalar electrons_;
        scalar voltageTolerance_;
        scalar currentTolerance_;

        //- Maximum local and global algebraic iterations.
        label maxIter_;

    // Private functions

        //- Add one electrode's molar reaction enthalpy and Gibbs energy.
        void thermodynamics
        (
            label side,
            const scalarField& temperature,
            scalarField& enthalpy,
            scalarField& gibbs
        ) const;

        //- Check translated conformal, one-to-one face mapping once.
        void checkMapping(const mappedPatchBase&) const;

        //- Apply Faraday mass rates and refresh the gas boundary fields.
        void setMassFlux(label side, const scalarField& current);

public:
    TypeName("solidOxide");

        //- Construct from cellProperties after all sub-meshes exist.
        surfaceElectroChemicalModel(const fvMesh&, const dictionary&);

        //- Update algebraic current, boundary fluxes and heat before the flow solve.
        void correct();

        //- Close species and refresh flux coefficients after the flow solve.
        void finalize();

        //- Add the frozen surface-reaction heat after ordinary regional mapping.
        void addHeat(fuelCellSystem&) const;
};
}

#endif
