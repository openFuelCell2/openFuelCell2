/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Description
    Forward declarations for the thermal-diffusivity-enabled phase
    turbulence type.
\*---------------------------------------------------------------------------*/

#ifndef phaseCompressibleTurbulenceModelFwd_H
#define phaseCompressibleTurbulenceModelFwd_H

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
class phaseModel;

template<class TransportModel> class PhaseCompressibleTurbulenceModel;

template<class BasicTurbulenceModel> class ThermalDiffusivity;

typedef ThermalDiffusivity<PhaseCompressibleTurbulenceModel<phaseModel>>
    phaseCompressibleTurbulenceModel;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
