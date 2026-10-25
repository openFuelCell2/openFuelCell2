/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::surfaceReactionModel

Description
    Runtime-selected surface-electrochemistry interface. Implementations own
    independent electrical, mass-transfer and thermal state; volume kinetics
    and electric-region equations do not participate in this interface.
    Model settings are copied from cellProperties/surfaceElectroChemistry.
    fuelCellSystem owns the model after constructing all participating regions.

Usage
    Configure surfaceElectroChemistry in constant/cellProperties with
    type solidOxide (default) or pem. Omit the subdictionary for volume mode.

SourceFiles
    surfaceReactionModel.C
\*---------------------------------------------------------------------------*/

#ifndef surfaceReactionModel_H
#define surfaceReactionModel_H

#include "autoPtr.H"
#include "dictionary.H"
#include "runTimeSelectionTables.H"
#include "fvMesh.H"

namespace Foam
{
class fuelCellSystem;

class surfaceReactionModel
:
    public dictionary
{
public:
    TypeName("surfaceReactionModel");

    declareRunTimeSelectionTable
    (
        autoPtr,
        surfaceReactionModel,
        mesh,
        (const fvMesh& mesh, const dictionary& dict),
        (mesh, dict)
    );

        //- Copy the surfaceElectroChemistry settings from cellProperties.
        explicit surfaceReactionModel(const dictionary& dict)
        :
            dictionary(dict)
        {
        }

        //- Construct the configured model, or return null when not configured.
        static autoPtr<surfaceReactionModel> New(const fvMesh& mesh);

    virtual ~surfaceReactionModel() = default;

        //- Update the electrical state and prescribed mass fluxes.
        virtual void correct() = 0;

        //- Synchronise transported fields without advancing physical time.
        virtual void finalize() = 0;

        //- Add independently assembled heat to the main thermal equation.
        virtual void addHeat(fuelCellSystem&) const = 0;
};
}

#endif
