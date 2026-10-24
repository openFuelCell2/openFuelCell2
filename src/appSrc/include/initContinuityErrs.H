/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Initialize per-region cumulative continuity-error storage for the
    calling solver scope.

Usage
    Textual include fragment; use within the owning solver scope after
    declaring its required fields and controls.
\*---------------------------------------------------------------------------*/

HashTable<scalar> cumulativeContErr(fluidRegion.size(), 0.0);

forAllConstIter(wordList, fluid.toc(), iter)
{
    cumulativeContErr.insert(*iter, 0.0);
}
