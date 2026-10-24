/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Inline porous-zone accessors and tensor-field resistance contributions.
\*---------------------------------------------------------------------------*/

inline const Foam::word& Foam::porousZone::name() const
{
    return name_;
}


inline bool Foam::porousZone::active() const
{
    return active_;
}


inline const Foam::labelList& Foam::porousZone::zoneIds() const
{
    return cellZoneIDs_;
}


inline const Foam::wordRe& Foam::porousZone::zoneName() const
{
    return zoneName_;
}


inline const Foam::dictionary& Foam::porousZone::dict() const
{
    return dict_;
}


inline Foam::scalar Foam::porousZone::porosity() const
{
    return porosity_;
}


// ************************************************************************* //
