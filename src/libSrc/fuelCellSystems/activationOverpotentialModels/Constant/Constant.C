/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "Constant.H"
#include "phaseModel.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Thermo>
Foam::activationOverpotentialModels::Constant<Thermo>::Constant
(
    const phaseModel& phase,
    const dictionary& dict
)
:
    ActivationOverpotentialModel<Thermo>(phase, dict),
    jj_("jj", dimCurrent/dimVolume, dict)
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class Thermo>
Foam::activationOverpotentialModels::Constant<Thermo>::~Constant()
{
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //
template<class Thermo>
void Foam::activationOverpotentialModels::Constant<Thermo>::correct()
{
    //- Create Nernst model
    this->createNernst();

    //- Correct
    this->nernst_->correct();

    //- Get sub regions
    //- Refer to regionType
    //- Including: fluid, electron (BPP + GDL + CL), ion (CLs + membrane)
    const regionType& fluidPhase
        = this->region(word(this->regions_.subDict("fluid").lookup("name")));
    const regionType& electronPhase
        = this->region(word(this->regions_.subDict("electron").lookup("name")));
    const regionType& ionPhase
        = this->region(word(this->regions_.subDict("ion").lookup("name")));

    //- Source/sink terms for electron and ion fields
    scalarField& SE
        = electronPhase.template lookupObjectRef<volScalarField>("J");
    scalarField& SI = ionPhase.template lookupObjectRef<volScalarField>("J");
    scalarField& jSourceE
        = electronPhase.template lookupObjectRef<volScalarField>("jSource");
    scalarField& jSourceI
        = ionPhase.template lookupObjectRef<volScalarField>("jSource");

    //- Current density
    scalarField& j = this->j_;

    //- Only consider catalyst zone
    label znId = fluidPhase.cellZones().findZoneID(this->zoneName_);
    const labelList& cells = fluidPhase.cellZones()[znId];

    //- electron transfer
    //- cathode side, < 0
    //- anode side, >0
    scalar n = this->nernst_->rxnList()["e"];
    scalar sign = n/mag(n);

    forAll(cells, cellI)
    {
        //- get cell IDs
        label fluidId = cells[cellI];
        label electronId
            = electronPhase.cellMap()[fluidPhase.cellMapIO()[fluidId]];
        label ionId = ionPhase.cellMap()[fluidPhase.cellMapIO()[fluidId]];

        // Prescribed volumetric reaction current [A/m3].
        j[fluidId] = jj_.value();

        // Equal and opposite electron/ion charge sources.
        SE[electronId] = -sign*j[fluidId];
        SI[ionId] = -SE[electronId];
        jSourceE[electronId] = SE[electronId];
        jSourceI[ionId] = SI[ionId];
    }
}


// ************************************************************************* //
