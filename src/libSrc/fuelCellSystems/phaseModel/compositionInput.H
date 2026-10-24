/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Namespace
    Foam

Description
    Composition-input preparation before construction of the native thermo.
    Existing species mass-fraction files take precedence. Missing species
    fields are generated from X.<species>[.<phase>] mole-fraction files.

Usage
    Supply a complete, consistent composition through species Y files, X.*
    files or a mixture of the two. Conversion supports explicitly handled
    static boundary types; unsupported boundaries are rejected, not guessed.

SourceFiles
    compositionInput.C
\*---------------------------------------------------------------------------*/

#ifndef compositionInput_H
#define compositionInput_H

#include "word.H"

namespace Foam
{
class fvMesh;

//- Materialize missing mass-fraction inputs before native thermo construction.
//  Existing Y files always take precedence. Never overwrite them.
void prepareMoleFractionFields(const fvMesh& mesh, const word& phaseName);

//- Extract species from X.<species>[.<phase>], without mistaking phase for species.
inline word moleFractionSpecies(const word& fieldName)
{
    word species(fieldName.substr(2));
    const auto phase = species.find('.');
    if (phase != word::npos)
    {
        species.resize(phase);
    }
    return species;
}
}

#endif
