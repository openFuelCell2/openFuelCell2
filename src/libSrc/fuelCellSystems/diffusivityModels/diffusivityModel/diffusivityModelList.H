/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    Modified from OpenFOAM sources by Forschungszentrum Jülich GmbH.
    SPDX-License-Identifier: GPL-3.0-or-later

Class
    Foam::diffusivityModelList

Description
    Owns zone transport models and dispatches all-species DGM updates before
    falling back to the compatible per-species interfaces of legacy models.
    Owns the conservative coupled face-flux correction for general DGM.

SourceFiles
    diffusivityModelList.C
\*---------------------------------------------------------------------------*/

#ifndef diffusivityModelList_H
#define diffusivityModelList_H

#include "fvMesh.H"
#include "dictionary.H"
#include "diffusivityModel.H"
#include "dustyGasTransport.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class diffusivityModelList Declaration
\*---------------------------------------------------------------------------*/

class diffusivityModelList
:
    public PtrList<diffusivityModel>
{
        //- Reference to the mesh database
        const fvMesh& mesh_;

        //- Shared scratch diffusivity field for legacy zone models [m2/s].
        scalarField diff_;
        //- Optional coupled dusty-gas face-flux transport helper.
        autoPtr<dustyGasTransport> coupled_;

    // Private Member Functions

        //- Disallow default bitwise copy construct
        diffusivityModelList(const diffusivityModelList&);

        //- Disallow default bitwise assignment
        void operator=(const diffusivityModelList&);


public:
        //- Constructor
        diffusivityModelList(const fvMesh& mesh, word phaseName);

        //- Constructor
        diffusivityModelList
        (
            const fvMesh& mesh,
            const dictionary& dict,
            word phaseName
        );

    //- Destructor
    ~diffusivityModelList();


    // Member Functions

        //- Name of the configuration dictionary used for model I/O.
        static const word dictName;

        //- Access the general DGM face transport (inactive for scalar models).
        dustyGasTransport& coupled()
        {
            return coupled_();
        }

        //- Access the general DGM face transport (inactive for scalar models).
        const dustyGasTransport& coupled() const
        {
            return coupled_();
        }

        //- Report whether any zone selects dustyGas, including its Wilke form.
        bool usesDustyGas() const
        {
            forAll(*this, i)
            {
                if (this->operator[](i).type() == "dustyGas")
                {
                    return true;
                }
            }
            return false;
        }

        //- Return active status
        bool active() const;

        //- Reset the source list
        void reset(const dictionary& dict);

        //- Update zone coefficients, preferring one complete-mixture evaluation.
        void correct
        (
            const PtrList<volScalarField>& X,
            PtrList<volScalarField>& diffSp,
            label inertIndex
        );
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
