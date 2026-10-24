/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::dustyGasTransport

Description
    Deferred dusty-gas face-flux correction for a single perfect-gas
    mixture. Retains the implicit scalar diffusion operator and
    inert-species closure while projecting diffusion into the mass-average
    frame.

SourceFiles
    dustyGasTransport.C
\*---------------------------------------------------------------------------*/

#ifndef dustyGasTransport_H
#define dustyGasTransport_H

#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"

namespace Foam
{
class diffusivityModelList;

/*---------------------------------------------------------------------------*\
                       Class dustyGasTransport Declaration
\*---------------------------------------------------------------------------*/

class dustyGasTransport
{
    // Private Data

        //- Mesh owning the model and its registered fields.
        const fvMesh& mesh_;
        //- True when this model contributes to the current configuration.
        bool active_;
        //- Zone activity weight [dimensionless].
        volScalarField weight_;

        //- Effective porosity divided by tortuosity [dimensionless].
        volScalarField epsTau_;

        //- Weighted pore diameter [m].
        volScalarField diameter_;

        //- Per-species deferred face-flux corrections.
        PtrList<surfaceScalarField> correction_;

public:
    // Constructors

        //- Construct face-transport properties from the zone model list.
        dustyGasTransport(const fvMesh&, const diffusivityModelList&);

    // Member Functions

        //- Report whether this model contributes to the current calculation.
        bool active() const
        {
            return active_;
        }

        //- Compute deferred mass-average face fluxes for the current composition.
        void correct
        (
            const PtrList<volScalarField>& Y,
            const PtrList<volScalarField>& X,
            const scalarField& W,
            const volScalarField& alpha,
            const volScalarField& rho,
            const volScalarField& T,
            const volScalarField& p,
            const PtrList<volScalarField>& diffusivity,
            label inertIndex
        );

        //- Return the deferred face-flux correction for a species.
        const surfaceScalarField& correction(label i) const
        {
            return correction_[i];
        }
};
} // End namespace Foam

#endif

// ************************************************************************* //
