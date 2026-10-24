/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Inline dissolved-water model field and transport-property accessors.
\*---------------------------------------------------------------------------*/

inline const Foam::fvMesh& Foam::dissolvedModel::mesh() const
{
    return mesh_;
}


inline const Foam::volScalarField& Foam::dissolvedModel::lambda() const
{
    return lambda_;
}


inline Foam::volScalarField& Foam::dissolvedModel::lambda()
{
    return lambda_;
}


inline const Foam::volScalarField& Foam::dissolvedModel::dmdt() const
{
    return dmdt_;
}


inline Foam::volScalarField& Foam::dissolvedModel::dmdt()
{
    return dmdt_;
}


inline const Foam::volScalarField& Foam::dissolvedModel::act() const
{
    return act_;
}


inline Foam::volScalarField& Foam::dissolvedModel::act()
{
    return act_;
}


// ************************************************************************* //
