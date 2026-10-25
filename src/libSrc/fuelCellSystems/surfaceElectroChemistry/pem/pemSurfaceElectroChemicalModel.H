/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::pemSurfaceElectroChemicalModel

Description
    PEM surface electrochemistry with humid anode gas, cathode gas/liquid
    flow and independently resolved membrane water. Reaction water enters
    the cathode liquid. No electronic or ionic potential equation is solved.

    The membrane is a straight conformal extrusion. Liquid thermodynamics
    use native hPolynomial/icoPolynomial data, shared with the liquid phase.
    Membrane diffusion and drag retain the existing material correlations;
    the independent conservative boundary-flux equation does not modify the
    legacy dissolved-water solver.

SourceFiles
    pemSurfaceElectroChemicalModel.C
\*---------------------------------------------------------------------------*/

#ifndef pemSurfaceElectroChemicalModel_H
#define pemSurfaceElectroChemicalModel_H

#include "surfaceReactionModel.H"
#include "IOdictionary.H"
#include "Function1.H"
#include "membraneWaterTransport.H"
#include "membraneWaterTransfer.H"
#include "mappedPatchBase.H"
#include "specie.H"
#include "icoPolynomial.H"
#include "hPolynomialThermo.H"

namespace Foam
{
class phaseModel;
class regionType;

class pemSurfaceElectroChemicalModel
:
    public surfaceReactionModel
{
        //- Main thermal mesh and independent electrical controls.
        const fvMesh& mesh_;
        dictionary control_;

        //- Gas regions/phases, with cathode liquid as a separate phase.
        FixedList<const regionType*, 2> regions_;
        FixedList<phaseModel*, 2> gas_;
        phaseModel* liquid_;
        FixedList<label, 2> gasPatches_;
        FixedList<label, 2> inert_;

        //- Membrane mesh, transport, and shared finite-rate sorption law.
        const regionType& membraneMesh_;
        membraneWaterTransport membrane_;
        membraneWaterTransfer transfer_;

        //- Each membrane face samples its own gas interface; pairMap links sides.
        PtrList<mappedPatchBase> gasMap_;
        autoPtr<mappedPatchBase> pairMap_;

        //- Native liquid molar thermodynamic properties.
        autoPtr<hPolynomialThermo<icoPolynomial<specie>>> liquidThermo_;

        //- Area kinetics and additional non-membrane resistance, Function1(T).
        PtrList<Function1<scalar>> j0_;
        autoPtr<Function1<scalar>> contactResistance_;
        autoPtr<Function1<scalar>> target_;

        //- Prescribed produced species and phase rates [kg/s per face].
        FixedList<PtrList<surfaceScalarField>, 2> speciesRates_;
        FixedList<PtrList<surfaceScalarField>, 2> phaseRates_;

        //- Reference membrane-face current density [A/m2].
        surfaceScalarField currentDensity_;

        //- Main thermal heat source [W/m3] and electrical/water diagnostics.
        volScalarField heat_;
        IOdictionary state_;

        //- Bound-water enthalpy offset below liquid water [J/mol].
        scalar sorptionHeat_;

        //- Close fractions/fluxes on an electrode after assigning all mass rates.
        void applyBoundary(label side);

        //- Add gas reactant molar H/G using native pressure-dependent thermo.
        void gasThermodynamics
        (
            label side,
            const word& species,
            const scalarField& temperature,
            scalarField& enthalpy,
            scalarField& gibbs
        ) const;

public:
    TypeName("pem");

        //- Construct the PEM model and membrane fields from cellProperties.
        pemSurfaceElectroChemicalModel(const fvMesh&, const dictionary&);

        //- Close voltage/current, solve membrane water and apply boundary rates.
        virtual void correct();

        //- Refresh phase closure/fluxes after native flow and species transport.
        virtual void finalize();

        //- Add reaction and sorption heat, without duplicating phase-change heat.
        virtual void addHeat(fuelCellSystem&) const;
};
}

#endif
