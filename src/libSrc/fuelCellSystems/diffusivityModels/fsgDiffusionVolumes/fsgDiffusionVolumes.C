/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/

#include "fsgDiffusionVolumes.H"

namespace Foam
{
namespace diffusivityModels
{

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

// [cm^3]

const fsgDiffusionVolumeTable::fsgDiffusionVolume fsgDiffusionVolumeTable::
    fsgDiffusionVolumes[fsgDiffusionVolumeTable::nMolecules]
    = { { "E", 0 },      { "C", 15.9 },   { "H", 2.31 },   { "O", 6.11 },
        { "N", 4.54 },   { "S", 22.9 },   { "F", 14.7 },   { "Cl", 21.0 },
        { "Br", 21.9 },  { "I", 29.8 },   { "He", 2.67 },  { "Ne", 5.98 },
        { "Ar", 16.2 },  { "Kr", 24.4 },  { "Xe", 32.7 },  { "H2", 6.12 },
        { "D2", 6.84 },  { "N2", 18.5 },  { "O2", 16.3 },  { "Air", 19.7 },
        { "CO", 18.0 },  { "CO2", 26.7 }, { "N2O", 35.9 }, { "NH3", 20.7 },
        { "H2O", 13.1 }, { "SF4", 71.3 }, { "Cl2", 38.4 }, { "Br2", 69.0 },
        { "SO2", 41.8 } };

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

fsgDiffusionVolumeTable::fsgDiffusionVolumeTable()
{
    for (int i = 0; i < nMolecules; i++)
    {
        insert
        (
            word(fsgDiffusionVolumes[i].name),
            fsgDiffusionVolumes[i].volume
        );
    }
}


// * * * * * * * * * * * * * * * * Global data  * * * * * * * * * * * * * * //

fsgDiffusionVolumeTable fsgDiffusionVolumes;

} // End namespace diffusivityModels
} // End namespace Foam

// ************************************************************************* //
